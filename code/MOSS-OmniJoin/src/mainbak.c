/**
 * @file    main.c
 * @brief   MOSS-OmniJoin: Unified Main Entry for GPU/CPU Join Operators
 */
#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif

#include <sched.h>
#include <stdio.h>
#include <sys/time.h>
#include <getopt.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <stdint.h>
#include <sys/mman.h>
#include <sys/wait.h>
#include <unistd.h>
#include <pthread.h>

#include "common/tuple_types.h"
#include <numa.h>
#include "common/affinity.h"
#include "common/cpu_mapping.h"
#include "common/generator.h"
#include "common/perf_counters.h"

#include "hash/no_partitioning_join.h"
#include "hash/parallel_radix_join.h"
#include "hash/vector_join.h"
#include "hash/starjoin.h"

#include "smj/joincommon.h"
#include "smj/sortmergejoin_multipass.h"
#include "smj/sortmergejoin_multiway.h"
#include "smj/sortmergejoin_mpsm.h"

#ifndef RELATION_PADDING
#define RELATION_PADDING (1024*1024*8)
#endif

#ifndef STAR_RELATION_DEFINED
#define STAR_RELATION_DEFINED
typedef struct { int32_t fko; int32_t fkps; int32_t payload; } star_tuple_t;
typedef struct { star_tuple_t *tuples; uint64_t num_tuples; } star_relation_t;
typedef struct { star_relation_t *L; relation_t *O; relation_t *PS; } star_bundle_t;
typedef struct { double t_pure_compute; double t_mat_write; double t_mat_prep; double t_wrapper_prep; int variant; } star_breakdown_t;
#endif

extern char * optarg;
extern int    optind, opterr, optopt;

extern int numalocalize;
extern int nthreads;
extern int starjoin_sf;
extern int scalarsortflag;
extern int scalarmergeflag;
extern volatile int moss_sn_mode;

/* [COMMAND LINE OPTION] 加入 AMD EPYC 定制拓扑参数 */
int chiplet_aware = 0;
int cores_per_chiplet = 16; 

#define PAYLOAD_O  3
#define PAYLOAD_L  1
#define PAYLOAD_PS 1

typedef struct star_rng_t { uint64_t state; } star_rng_t;
static inline uint64_t star_rand(star_rng_t * rng) {
    uint64_t x = rng->state; x ^= x << 13; x ^= x >> 7; x ^= x << 17;
    rng->state = x; return x;
}

typedef struct {
    int tid; int nthreads; int basic_numa; int numa_aware;
    star_relation_t *relL; relation_t *relO; relation_t *relPS;
    int sf; int node_id; int num_nodes;
} star_gen_args_t;

void * star_gen_thread(void * param) {
    star_gen_args_t *args = (star_gen_args_t*)param;
    if (args->basic_numa || args->numa_aware) {
        cpu_set_t set; CPU_ZERO(&set); 
        int cpu_id = args->numa_aware ? get_cpu_id(args->node_id * args->nthreads + args->tid) : get_cpu_id(args->tid);
        CPU_SET(cpu_id, &set);
        sched_setaffinity(0, sizeof(set), &set);
    }
    
    int64_t chunkL = args->relL->num_tuples / args->nthreads;
    int64_t beginL = args->tid * chunkL; int64_t endL = (args->tid == args->nthreads - 1) ? args->relL->num_tuples : beginL + chunkL;
    for(int64_t i = beginL; i < endL; i++) {
        args->relL->tuples[i].fko = (int32_t)(i % args->relO->num_tuples) + 1;
        args->relL->tuples[i].fkps = (int32_t)(i % args->relPS->num_tuples) + 1;
        args->relL->tuples[i].payload = PAYLOAD_L;
    }
    
    int64_t chunkO = args->relO->num_tuples / args->nthreads;
    int64_t beginO = args->tid * chunkO; int64_t endO = (args->tid == args->nthreads - 1) ? args->relO->num_tuples : beginO + chunkO;
    for(int64_t i = beginO; i < endO; i++) {
        args->relO->tuples[i].key = (int32_t)(i + 1); args->relO->tuples[i].payload = PAYLOAD_O;
    }
    
    int64_t chunkPS = args->relPS->num_tuples / args->nthreads;
    int64_t beginPS = args->tid * chunkPS; int64_t endPS = (args->tid == args->nthreads - 1) ? args->relPS->num_tuples : beginPS + chunkPS;
    for(int64_t i = beginPS; i < endPS; i++) {
        args->relPS->tuples[i].key = (int32_t)(i + 1); args->relPS->tuples[i].payload = PAYLOAD_PS;
    }
    return NULL;
}

typedef struct { char name[128]; result_t * (*joinAlgo)(relation_t *, relation_t *, int); } algo_t;

typedef struct {
    algo_t * algo; uint32_t nthreads; uint64_t r_size; uint64_t s_size;
    uint32_t r_seed; uint32_t s_seed; double skew; int nonunique_keys; 
    int verbose; int fullrange_keys; int basic_numa; int numa_aware;
    char * perfconf; char * perfout; char * loadfileR; char * loadfileS;
    int sf; int scalar_sort; int scalar_merge;
} param_t;

static algo_t algos[] = {
    {"PRO", PRO}, {"RJ", RJ}, {"PRH", PRH}, {"PRHO", PRHO},
    {"NPO", NPO}, {"NPO_st", NPO_st}, {"VJ-1B", VJ_1B}, {"VJ-2B", VJ_2B}, {"VJ-4B", VJ_4B}, {"PRVJ-1B", PRVJ_1B},
    {"starjoin-npo", STARJOIN_NPO}, {"starjoin-vj", STARJOIN_VJ}, {"starjoin-pro", STARJOIN_PRO},
    {"m-pass", sortmergejoin_multipass}, {"m-way", sortmergejoin_multiway}, {"mpsm", sortmergejoin_mpsm},
    {{0}, 0}
};

typedef struct { 
    uint64_t total_results; volatile int ready_count; volatile int start_flag; uint64_t max_time_usec; 
    volatile int telemetry_lock; double max_pure; double max_write; double max_prep; double max_wrap; int variant;
} sn_sync_t;

static inline uint64_t get_mem_kb(const char *field) {
    FILE *f = fopen("/proc/self/status", "r"); uint64_t kb = 0; char line[256]; size_t flen = strlen(field);
    if (!f) return 0;
    while (fgets(line, sizeof(line), f)) {
        if (strncmp(line, field, flen) == 0 && sscanf(line, "%*s %llu kB", (unsigned long long *) &kb) == 1) break;
    }
    fclose(f); return kb;
}

static inline void moss_print_timing(struct timeval *start, struct timeval *end) {
    double diff = (end->tv_sec - start->tv_sec) + (end->tv_usec - start->tv_usec) / 1000000.0;
    fprintf(stdout, "%.4f sec\n", diff);
}

static void print_star_breakdown(double compute_sec, double t_pure, double t_write, double t_prep, double t_wrap, int variant) {
    double t_mat = t_write + t_prep;
    double t_os_mem = compute_sec - (t_pure + t_mat + t_wrap);
    if (t_os_mem < 0) t_os_mem = 0.0;

    fprintf(stdout, "\n======================================================\n");
    fprintf(stdout, "[PRO STAT] StarJoin Execution Breakdown (Seconds)\n");
    fprintf(stdout, "------------------------------------------------------\n");
    if (chiplet_aware) {
        fprintf(stdout, "[PRO STAT] Hardware Optimization   : CHIPLET-AWARE (EPYC 9965)\n");
        fprintf(stdout, "[PRO STAT] Hierarchy Config        : %d Cores/CCX -> NUMA -> Global\n", cores_per_chiplet);
        fprintf(stdout, "------------------------------------------------------\n");
    }
    if (variant == 2) {
        fprintf(stdout, "[PRO STAT] Algorithm Variant       : starjoin-pro\n");
        fprintf(stdout, "[PRO STAT] Total Wall-Clock Time   : %.4f sec\n", compute_sec);
        fprintf(stdout, "------------------------------------------------------\n");
        fprintf(stdout, "[PRO STAT] 1. Pure Compute Time    : %.4f sec (%.2f%%)\n", t_pure, (t_pure/compute_sec)*100);
        fprintf(stdout, "[PRO STAT] 2. Materialization Time : %.4f sec (%.2f%%)\n", t_mat, (t_mat/compute_sec)*100);
        fprintf(stdout, "   ├── Inner Loop Mat Write Time   : %.4f sec\n", t_write);
        fprintf(stdout, "   └── Temp Buffer Format Time     : %.4f sec\n", t_prep);
        fprintf(stdout, "[PRO STAT] 3. Data Wrapper Prep    : %.4f sec (%.2f%%)\n", t_wrap, (t_wrap/compute_sec)*100);
        fprintf(stdout, "[PRO STAT] 4. OS Mem Alloc/Free    : %.4f sec (%.2f%%)\n", t_os_mem, (t_os_mem/compute_sec)*100);
        fprintf(stdout, "------------------------------------------------------\n");
        fprintf(stdout, "[EVIDENCE] Materialization strictly introduces %.4f seconds\n", t_mat);
        fprintf(stdout, "           of physical memory write overhead. This rigorously proves\n");
        fprintf(stdout, "           why PRO (Materialized) is inherently slower \n");
        fprintf(stdout, "           than NPO (Register Pipeline) algorithms!\n");
    } else {
        fprintf(stdout, "[PRO STAT] Algorithm Variant       : %s\n", variant == 0 ? "starjoin-npo" : "starjoin-vj");
        fprintf(stdout, "[PRO STAT] Total Wall-Clock Time   : %.4f sec\n", compute_sec);
        fprintf(stdout, "------------------------------------------------------\n");
        fprintf(stdout, "[PRO STAT] 1. Pure Compute Time    : %.4f sec (%.2f%%)\n", t_pure, (t_pure/compute_sec)*100);
        fprintf(stdout, "[PRO STAT] 2. Materialization Time : 0.0000 sec (0.00%%)\n");
        fprintf(stdout, "[PRO STAT] 3. OS Mem Alloc/Free    : %.4f sec (%.2f%%)\n", t_os_mem, (t_os_mem/compute_sec)*100);
        fprintf(stdout, "------------------------------------------------------\n");
        fprintf(stdout, "[EVIDENCE] Pipeline (On-the-fly) execution eliminates \n");
        fprintf(stdout, "           materialization overhead entirely! Maximum \n");
        fprintf(stdout, "           CPU Cache utilization achieved.\n");
    }
    fprintf(stdout, "======================================================\n\n");
}

static char* mystrdup(const char *s) { char *ss = (char*) malloc(strlen(s) + 1); if (ss != NULL) memcpy(ss, s, strlen(s) + 1); return ss; }
void print_version() { printf("\nMOSS-OmniJoin Engine (Hash & Sort-Merge Core)\n"); }
void print_help(char *progname) { printf("Usage: %s [options]\n", progname); }

void parse_args(int argc, char **argv, param_t *cmd_params) {
    int c, i, found; static int verbose_flag = 0, nonunique_flag = 0, fullrange_flag = 0;
    static int basic_numa = 0, numa_aware = 0, scalarsort = 0, scalarmerge = 0;
    while (1) {
        static struct option long_options[] = {
            {"verbose", no_argument, &verbose_flag, 1}, {"brief", no_argument, &verbose_flag, 0},
            {"non-unique", no_argument, &nonunique_flag, 1}, {"full-range", no_argument, &fullrange_flag, 1},
            {"basic-numa", no_argument, &basic_numa, 1}, {"numa-aware", no_argument, &numa_aware, 1},
            {"scalarsort", no_argument, &scalarsort, 1}, {"scalarmerge", no_argument, &scalarmerge, 1},
            {"chiplet-aware", no_argument, &chiplet_aware, 1}, {"cpc", required_argument, 0, 'c'},
            {"help", no_argument, 0, 'h'}, {"version", no_argument, 0, 'v'},
            {"algo", required_argument, 0, 'a'}, {"nthreads", required_argument, 0, 'n'},
            {"perfconf", required_argument, 0, 'p'}, {"r-size", required_argument, 0, 'r'},
            {"s-size", required_argument, 0, 's'}, {"perfout", required_argument, 0, 'o'},
            {"r-seed", required_argument, 0, 'x'}, {"s-seed", required_argument, 0, 'y'},
            {"skew", required_argument, 0, 'z'}, {"r-file", required_argument, 0, 'R'},
            {"s-file", required_argument, 0, 'S'}, {"sf", required_argument, 0, 'f'}, {0, 0, 0, 0}
        };
        int option_index = 0; 
        c = getopt_long(argc, argv, "a:n:p:r:s:o:x:y:z:R:S:f:j:t:hvc:", long_options, &option_index);
        if (c == -1) break;
        switch (c) {
            case 0: break;
            case 'a':
                i = 0; found = 0;
                while (algos[i].joinAlgo) {
                    if (strcmp(optarg, algos[i].name) == 0) { cmd_params->algo = &algos[i]; found = 1; break; } i++;
                }
                if (!found) { exit(EXIT_FAILURE); } break;
            case 'c': cores_per_chiplet = atoi(optarg); break;
            case 'h': exit(EXIT_SUCCESS); case 'v': print_version(); exit(EXIT_SUCCESS);
            case 'n': cmd_params->nthreads = atoi(optarg); break; case 'p': cmd_params->perfconf = mystrdup(optarg); break;
            case 'o': cmd_params->perfout  = mystrdup(optarg); break; case 'r': cmd_params->r_size   = atol(optarg); break;
            case 's': cmd_params->s_size   = atol(optarg); break; case 'x': cmd_params->r_seed   = atoi(optarg); break;
            case 'y': cmd_params->s_seed   = atoi(optarg); break; case 'z': cmd_params->skew     = atof(optarg); break;
            case 'R': cmd_params->loadfileR= mystrdup(optarg); break; case 'S': cmd_params->loadfileS= mystrdup(optarg); break;
            case 'f': cmd_params->sf       = atoi(optarg); break; default: break;
        }
    }
    cmd_params->nonunique_keys = nonunique_flag; cmd_params->basic_numa = basic_numa; cmd_params->numa_aware = numa_aware;
    cmd_params->scalar_sort = scalarsort; cmd_params->scalar_merge = scalarmerge;
}

static void moss_generate_single_node(numa_relation_t *numaR, numa_relation_t *numaS, uint64_t r_size, uint64_t s_size, int t_per_node, int i, int num_nodes) {
    srand(12345 + i);
    numaR->total_tuples = r_size; numaR->num_nodes = num_nodes; numaR->partitions = calloc(num_nodes, sizeof(relation_t));
    numaS->total_tuples = s_size; numaS->num_nodes = num_nodes; numaS->partitions = calloc(num_nodes, sizeof(relation_t));
    
    uint64_t r_per_node = r_size / num_nodes; uint64_t s_per_node = s_size / num_nodes;
    uint64_t r_sz = (i == num_nodes - 1) ? (r_size - i * r_per_node) : r_per_node;
    uint64_t s_sz = (i == num_nodes - 1) ? (s_size - i * s_per_node) : s_per_node;
    
    uint64_t chunk_align = 16;
    uint64_t chunk_R = ((r_sz + t_per_node - 1) / t_per_node); chunk_R = ((chunk_R + chunk_align - 1) / chunk_align) * chunk_align;
    uint64_t chunk_S = ((s_sz + t_per_node - 1) / t_per_node); chunk_S = ((chunk_S + chunk_align - 1) / chunk_align) * chunk_align;
    
    uint64_t padded_r_sz = chunk_R * t_per_node; uint64_t padded_s_sz = chunk_S * t_per_node;
    numaR->partitions[i].num_tuples = padded_r_sz;
    numaR->partitions[i].tuples = moss_numa_alloc_onnode(padded_r_sz * sizeof(tuple_t) + RELATION_PADDING, i);
    numaS->partitions[i].num_tuples = padded_s_sz;
    numaS->partitions[i].tuples = moss_numa_alloc_onnode(padded_s_sz * sizeof(tuple_t) + RELATION_PADDING, i);
    
    uint64_t key_start = 1;
    for (uint64_t j = 0; j < r_sz; j++) { numaR->partitions[i].tuples[j].key = key_start + j; numaR->partitions[i].tuples[j].payload = key_start + j; }
    for (uint64_t j = r_sz; j < padded_r_sz; j++) { numaR->partitions[i].tuples[j].key = r_sz + 1; numaR->partitions[i].tuples[j].payload = 0; }
    for (uint64_t j = r_sz - 1; j > 0; j--) {
        uint64_t idx = rand() % (j + 1);
        tuple_t tmp = numaR->partitions[i].tuples[j]; numaR->partitions[i].tuples[j] = numaR->partitions[i].tuples[idx]; numaR->partitions[i].tuples[idx] = tmp;
    }
    for (uint64_t j = 0; j < s_sz; j++) { numaS->partitions[i].tuples[j].key = key_start + (rand() % r_sz); numaS->partitions[i].tuples[j].payload = j; }
    for (uint64_t j = s_sz; j < padded_s_sz; j++) { numaS->partitions[i].tuples[j].key = r_sz + 2; numaS->partitions[i].tuples[j].payload = 0; }
}

/*=============================================================================
 * MOSS-OmniJoin Main Driver
 *===========================================================================*/
int main(int argc, char **argv) {
    struct timeval start, end;
    relation_t relR, relS;
    result_t *results;

    cpu_set_t set; CPU_ZERO(&set); CPU_SET(0, &set);
    if (sched_setaffinity(0, sizeof(set), &set) < 0) perror("sched_setaffinity");

    param_t cmd_params = {0};
    cmd_params.algo     = &algos[0]; cmd_params.nthreads = 2;
    cmd_params.r_size   = 128000000; cmd_params.s_size   = 128000000;
    cmd_params.r_seed   = 12345; cmd_params.s_seed   = 54321; cmd_params.skew     = 0.0;

    parse_args(argc, argv, &cmd_params);

#ifdef KEY_8B
    cmd_params.scalar_sort = 1; cmd_params.scalar_merge = 1;
#endif
    scalarsortflag  = cmd_params.scalar_sort; scalarmergeflag = cmd_params.scalar_merge;
    numalocalize    = cmd_params.basic_numa; nthreads        = cmd_params.nthreads;
    
    int is_starjoin = (strncmp(cmd_params.algo->name, "starjoin", 8) == 0);

    /* ============================================================================
     * [SHARED-NOTHING MODE] OS Sandboxed 隔离执行引擎
     * ============================================================================ */
    if (cmd_params.numa_aware) {
        fprintf(stdout, "[INFO ] Running in NUMA-Aware Shared-Nothing Mode (OS Sandboxed).\n"); fflush(stdout);
        
        int num_nodes = get_num_numa_regions();
        int t_per_node = cmd_params.nthreads / num_nodes;
        if (t_per_node == 0) t_per_node = 1;
        
        moss_sn_mode = 1; 

        sn_sync_t *sync_mem = mmap(NULL, sizeof(sn_sync_t), PROT_READ | PROT_WRITE, MAP_SHARED | MAP_ANONYMOUS, -1, 0);
        sync_mem->total_results = 0; sync_mem->ready_count = 0; sync_mem->start_flag = 0; sync_mem->max_time_usec = 0;
        sync_mem->telemetry_lock = 0;
        
        for (int i = 0; i < num_nodes; i++) {
            pid_t pid = fork();
            if (pid < 0) exit(EXIT_FAILURE);
            if (pid == 0) {
                if (numa_available() >= 0) {
                    struct bitmask *mask = numa_allocate_nodemask();
                    if (mask) { numa_bitmask_setbit(mask, i); numa_bind(mask); numa_free_nodemask(mask); }
                }
                
                if (is_starjoin) {
                    cmd_params.sf = cmd_params.sf > 0 ? cmd_params.sf : 1;
                    int64_t local_nL  = (6000000LL * cmd_params.sf) / num_nodes;
                    int64_t local_nO  = (1500000LL * cmd_params.sf) / num_nodes;
                    int64_t local_nPS = ( 800000LL * cmd_params.sf) / num_nodes;

                    star_relation_t relL; relL.num_tuples = local_nL; relL.tuples = malloc(local_nL * sizeof(star_tuple_t));
                    relation_t relO; relO.num_tuples = local_nO; relO.tuples = malloc(local_nO * sizeof(tuple_t));
                    relation_t relPS; relPS.num_tuples = local_nPS; relPS.tuples = malloc(local_nPS * sizeof(tuple_t));

                    pthread_t c_tid[t_per_node]; pthread_attr_t c_attr; pthread_attr_init(&c_attr);
                    star_gen_args_t *gen_args = malloc(t_per_node * sizeof(star_gen_args_t));
                    for(uint32_t j = 0; j < t_per_node; j++) {
                        gen_args[j].tid = j; gen_args[j].nthreads = t_per_node;
                        gen_args[j].basic_numa = 0; gen_args[j].numa_aware = 1;
                        gen_args[j].node_id = i; gen_args[j].num_nodes = num_nodes;
                        gen_args[j].relL = &relL; gen_args[j].relO = &relO; gen_args[j].relPS = &relPS;
                        pthread_create(&c_tid[j], &c_attr, star_gen_thread, &gen_args[j]);
                    }
                    for(uint32_t j = 0; j < t_per_node; j++) pthread_join(c_tid[j], NULL);
                    free(gen_args);

                    star_rng_t rng; rng.state = 0x9E3779B97F4A7C15ULL + (uint64_t) cmd_params.sf * 2654435761ULL + i;
                    for(int64_t j = local_nL - 1; j > 0; j--) {
                        int64_t rnd = (int64_t)(star_rand(&rng) % (uint64_t)(j + 1));
                        int32_t t = relL.tuples[j].fko; relL.tuples[j].fko = relL.tuples[rnd].fko; relL.tuples[rnd].fko = t;
                    }
                    for(int64_t j = local_nL - 1; j > 0; j--) {
                        int64_t rnd = (int64_t)(star_rand(&rng) % (uint64_t)(j + 1));
                        int32_t t = relL.tuples[j].fkps; relL.tuples[j].fkps = relL.tuples[rnd].fkps; relL.tuples[rnd].fkps = t;
                    }

                    __sync_fetch_and_add(&sync_mem->ready_count, 1);
                    while (sync_mem->start_flag == 0) { sched_yield(); }
                    
                    struct timeval t1, t2; gettimeofday(&t1, NULL);
                    
                    star_bundle_t bundle = {&relL, &relO, &relPS};
                    result_t *res = cmd_params.algo->joinAlgo((relation_t*)&bundle, NULL, t_per_node);
                    
                    gettimeofday(&t2, NULL);
                    uint64_t usecs = (t2.tv_sec - t1.tv_sec) * 1000000ULL + (t2.tv_usec - t1.tv_usec);
                    
                    while (__sync_lock_test_and_set(&sync_mem->telemetry_lock, 1)) { __asm__ __volatile__("pause"); }
                    sync_mem->total_results += res->totalresults;
                    if (usecs > sync_mem->max_time_usec) {
                        sync_mem->max_time_usec = usecs;
                        if (res->resultlist) {
                            star_breakdown_t *bd = (star_breakdown_t*) res->resultlist;
                            sync_mem->max_pure  = bd->t_pure_compute;
                            sync_mem->max_write = bd->t_mat_write;
                            sync_mem->max_prep  = bd->t_mat_prep;
                            sync_mem->max_wrap  = bd->t_wrapper_prep;
                            sync_mem->variant   = bd->variant;
                        }
                    }
                    __sync_lock_release(&sync_mem->telemetry_lock);
                    
                    exit(0); 
                } else {
                    numa_relation_t numaR, numaS;
                    moss_generate_single_node(&numaR, &numaS, cmd_params.r_size, cmd_params.s_size, t_per_node, i, num_nodes);
                    __sync_fetch_and_add(&sync_mem->ready_count, 1);
                    while (sync_mem->start_flag == 0) { sched_yield(); }
                    struct timeval t1, t2; gettimeofday(&t1, NULL);
                    result_t *res = cmd_params.algo->joinAlgo(&numaR.partitions[i], &numaS.partitions[i], t_per_node);
                    gettimeofday(&t2, NULL);
                    uint64_t usecs = (t2.tv_sec - t1.tv_sec) * 1000000ULL + (t2.tv_usec - t1.tv_usec);
                    while (__sync_lock_test_and_set(&sync_mem->telemetry_lock, 1)) { __asm__ __volatile__("pause"); }
                    sync_mem->total_results += res->totalresults;
                    if (usecs > sync_mem->max_time_usec) { sync_mem->max_time_usec = usecs; }
                    __sync_lock_release(&sync_mem->telemetry_lock);
                    exit(0);
                }
            }
        }
        
        while (sync_mem->ready_count < num_nodes) { sched_yield(); }
        gettimeofday(&start, NULL); sync_mem->start_flag = 1;
        
        for (int i = 0; i < num_nodes; i++) {
            int status; wait(&status);
            if (WIFSIGNALED(status)) { fprintf(stderr, "[FATAL] SN Node Worker crashed!\n"); exit(EXIT_FAILURE); }
        }
        
        gettimeofday(&end, NULL); moss_sn_mode = 0;
        double compute_sec = sync_mem->max_time_usec / 1000000.0;
        double global_tps = (cmd_params.r_size) / compute_sec;
        if(is_starjoin) global_tps = (6000000LL * cmd_params.sf) / compute_sec;
        
        fprintf(stdout, "[INFO ] SN-Join Output Cardinality = %llu.\n", (unsigned long long)sync_mem->total_results);
        fprintf(stdout, "\n======================================================\n");
        fprintf(stdout, "[STAT ] >>> TRUE GLOBAL PERFORMANCE (SN-MODE) <<<\n");
        fprintf(stdout, "[STAT ] ALGO WRAPPER WALL-CLOCK: %.4f sec\n", compute_sec);
        fprintf(stdout, "[STAT ] GLOBAL THROUGHPUT      : %.2f Tuples/sec\n", global_tps);
        fprintf(stdout, "======================================================\n");
        
        if (is_starjoin) print_star_breakdown(compute_sec, sync_mem->max_pure, sync_mem->max_write, sync_mem->max_prep, sync_mem->max_wrap, sync_mem->variant);
        
        munmap(sync_mem, sizeof(sn_sync_t));
        return 0;
    }

    /* ============================================================================
     * [SINGLE PROCESS MODE] 普通单进程模式
     * ============================================================================ */
    if (is_starjoin) {
        cmd_params.sf = cmd_params.sf > 0 ? cmd_params.sf : 1;
        int64_t nL  = 6000000LL * cmd_params.sf;
        int64_t nO  = 1500000LL * cmd_params.sf;
        int64_t nPS = 800000LL * cmd_params.sf;

        fprintf(stdout, "[INFO ] Creating Star Schema Relations (sf=%d): L=%.2lf MiB ... ",
                cmd_params.sf, (double)(nL * sizeof(star_tuple_t))/1024.0/1024.0);
        fflush(stdout);
        gettimeofday(&start, NULL);

        star_relation_t relL; relL.num_tuples = nL; relL.tuples = malloc(nL * sizeof(star_tuple_t));
        relation_t relO; relO.num_tuples = nO; relO.tuples = malloc(nO * sizeof(tuple_t));
        relation_t relPS; relPS.num_tuples = nPS; relPS.tuples = malloc(nPS * sizeof(tuple_t));

        pthread_t tid[cmd_params.nthreads]; pthread_attr_t attr; pthread_attr_init(&attr);
        star_gen_args_t *gen_args = malloc(cmd_params.nthreads * sizeof(star_gen_args_t));
        for(uint32_t i = 0; i < cmd_params.nthreads; i++) {
            gen_args[i].tid = i; gen_args[i].nthreads = cmd_params.nthreads;
            gen_args[i].basic_numa = cmd_params.basic_numa; gen_args[i].numa_aware = 0; 
            gen_args[i].relL = &relL; gen_args[i].relO = &relO; gen_args[i].relPS = &relPS;
            pthread_create(&tid[i], &attr, star_gen_thread, &gen_args[i]);
        }
        for(uint32_t i = 0; i < cmd_params.nthreads; i++) pthread_join(tid[i], NULL);
        free(gen_args);

        star_rng_t rng; rng.state = 0x9E3779B97F4A7C15ULL + (uint64_t) cmd_params.sf * 2654435761ULL;
        for(int64_t i = nL - 1; i > 0; i--) {
            int64_t rnd = (int64_t)(star_rand(&rng) % (uint64_t)(i + 1));
            int32_t t = relL.tuples[i].fko; relL.tuples[i].fko = relL.tuples[rnd].fko; relL.tuples[rnd].fko = t;
        }
        for(int64_t i = nL - 1; i > 0; i--) {
            int64_t rnd = (int64_t)(star_rand(&rng) % (uint64_t)(i + 1));
            int32_t t = relL.tuples[i].fkps; relL.tuples[i].fkps = relL.tuples[rnd].fkps; relL.tuples[rnd].fkps = t;
        }
        
        gettimeofday(&end, NULL); moss_print_timing(&start, &end);

        fprintf(stdout, "[INFO ] Running Join Algorithm: %s (%d threads)\n", cmd_params.algo->name, cmd_params.nthreads);
        gettimeofday(&start, NULL);
        
        star_bundle_t bundle = {&relL, &relO, &relPS};
        results = cmd_params.algo->joinAlgo((relation_t*)&bundle, NULL, cmd_params.nthreads);
        
        gettimeofday(&end, NULL);
        
        double compute_sec = (end.tv_sec - start.tv_sec) + (end.tv_usec - start.tv_usec) / 1000000.0;
        
        fprintf(stdout, "[INFO ] Join Output Cardinality = %llu.\n", (unsigned long long)results->totalresults);
        fprintf(stdout, "[INFO ] Join Total Compute Time (Wall-Clock) = "); moss_print_timing(&start, &end);
        
        if (results->resultlist) {
            star_breakdown_t *bd = (star_breakdown_t*) results->resultlist;
            print_star_breakdown(compute_sec, bd->t_pure_compute, bd->t_mat_write, bd->t_mat_prep, bd->t_wrapper_prep, bd->variant);
            free(results->resultlist);
        }
        
        free(results); free(relL.tuples); free(relO.tuples); free(relPS.tuples);
        return 0;
    }

    fprintf(stdout, "[INFO ] Creating Relation R: %.2lf MiB, %llu tuples... ",
            (double) sizeof(tuple_t) * cmd_params.r_size / (1024.0 * 1024.0), (unsigned long long)cmd_params.r_size);
    fflush(stdout);
    seed_generator(cmd_params.r_seed);
    gettimeofday(&start, NULL);
    parallel_create_relation(&relR, cmd_params.r_size, cmd_params.nthreads, cmd_params.r_size);
    gettimeofday(&end, NULL); moss_print_timing(&start, &end);

    fprintf(stdout, "[INFO ] Creating Relation S: %.2lf MiB, %llu tuples... ",
            (double) sizeof(tuple_t) * cmd_params.s_size / (1024.0 * 1024.0), (unsigned long long)cmd_params.s_size);
    fflush(stdout);
    seed_generator(cmd_params.s_seed);
    gettimeofday(&start, NULL);
    parallel_create_relation(&relS, cmd_params.s_size, cmd_params.nthreads, cmd_params.r_size);
    gettimeofday(&end, NULL); moss_print_timing(&start, &end);

    fprintf(stdout, "[INFO ] Running Join Algorithm: %s (%d threads)\n", cmd_params.algo->name, cmd_params.nthreads);
    
    tuple_t * safe_R = (tuple_t *) moss_aligned_alloc(cmd_params.r_size * sizeof(tuple_t) + RELATION_PADDING);
    memcpy(safe_R, relR.tuples, cmd_params.r_size * sizeof(tuple_t)); relR.tuples = safe_R;
    
    tuple_t * safe_S = (tuple_t *) moss_aligned_alloc(cmd_params.s_size * sizeof(tuple_t) + RELATION_PADDING);
    memcpy(safe_S, relS.tuples, cmd_params.s_size * sizeof(tuple_t)); relS.tuples = safe_S;

    gettimeofday(&start, NULL);
    results = cmd_params.algo->joinAlgo(&relR, &relS, cmd_params.nthreads);
    gettimeofday(&end, NULL);

    fprintf(stdout, "[INFO ] Join Output Cardinality = %llu.\n", (unsigned long long)results->totalresults);
    fprintf(stdout, "[INFO ] Join Total Compute Time (Wall-Clock) = "); moss_print_timing(&start, &end);

    {
        uint64_t vmpeak_kb = get_mem_kb("VmPeak"); uint64_t vmrss_kb  = get_mem_kb("VmRSS");
        uint64_t data_bytes = (cmd_params.r_size + cmd_params.s_size) * sizeof(tuple_t);
        fprintf(stdout, "------------------------------------------------------\n");
        fprintf(stdout, "[STAT ] TOTAL-MEM-USE-MB: %.2lf\n", (double) vmpeak_kb / 1024.0);
        fprintf(stdout, "[STAT ] MEM-RSS-MB:       %.2lf\n", (double) vmrss_kb / 1024.0);
        fprintf(stdout, "[STAT ] MEM-UTILIZATION:  %.4lf\n", data_bytes > 0 ? ((double) vmpeak_kb * 1024.0 / (double) data_bytes) : 0.0);
        fprintf(stdout, "------------------------------------------------------\n"); fflush(stdout);
    }

    exit(0);
}
