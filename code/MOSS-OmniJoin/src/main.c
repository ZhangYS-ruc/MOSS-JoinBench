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
#include <malloc.h>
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
#include "hash/prj_params.h"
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
typedef struct { 
    double t_pure_compute; double t_mat_write; double t_mat_prep; double t_wrapper_prep; int variant; 
    int64_t total_groups; int64_t top5_groups[5];
    double t_alloc; double t_create; double t_join; double t_free; double t_reduce;   /* [item11] OS 残差细项 */
} star_breakdown_t;
#endif

extern char * optarg;
extern int    optind, opterr, optopt;

extern int numalocalize;
extern int nthreads;
extern int starjoin_sf;
extern int scalarsortflag;
extern int scalarmergeflag;
extern volatile int moss_sn_mode;

/* 全局 StarJoin 参数暴露 */
int extern_star_sel_O = 100;
int extern_star_sel_PS = 100;
int extern_star_groups_O = 1;
int extern_star_groups_PS = 1;
int extern_star_vj_mode = 1; /* 1: 向量化处理, 0: 行式处理 */

/* 结果集路由阈值：与 starjoin.c 的 L2/L3_CACHE_THRESHOLD 同源，避免两处硬编码漂移 */
#ifndef L2_CACHE_THRESHOLD
#define L2_CACHE_THRESHOLD (1ULL * 1024 * 1024)    /* 1MB  单核 L2 */
#endif
#ifndef L3_CACHE_THRESHOLD
#define L3_CACHE_THRESHOLD (32ULL * 1024 * 1024)   /* 32MB 单块 CCD L3 切片 */
#endif

int chiplet_aware = 0;
int chiplet_partition = 0;
int g_pin_r_node = -1;   /* --pin-r: build side R fixed to this NUMA node */

/* [THP 优化选项] --thp / --no-thp
 *   -1 = 默认（沿用 moss_aligned_alloc 里既有的 madvise 行为）
 *    0 = 关闭（4KB 页基线：连原本无条件的 madvise 也跳过）
 *    1 = 全开（关系缓冲 alloc_aligned、向量、starjoin 临时数组等大分配统一 madvise(MADV_HUGEPAGE)）
 *   注意：生效还取决于 /sys/kernel/mm/transparent_hugepage/enabled（madvise 模式下本选项才有意义） */
int g_thp_madvise = -1;
unsigned long long g_thp_bytes = 0;
unsigned long long g_thp_allocs = 0;
int g_bypass_s = 0;      /* --bypass-s: stream S non-temporally (NTA) so it does not pollute L2/L3 */
int g_interleave_s = 0;  /* --interleave-s: S pages interleaved across NUMA nodes (old --bypass-s behaviour) */
int cores_per_chiplet = 16; 

/* S-table streaming (non-temporal) prefetch control */
int g_prefetch_s_nta = 0;
int g_prefetch_s_dist = 8;

#define PAYLOAD_O  3
#define PAYLOAD_L  1
#define PAYLOAD_PS 1

typedef struct star_rng_t { uint64_t state; } star_rng_t;
static inline uint64_t star_rand(star_rng_t * rng) {
    uint64_t x = rng->state; x ^= x << 13; x ^= x >> 7; x ^= x << 17;
    rng->state = x; return x;
}

typedef struct {
    int tid; int nthreads; int basic_numa; int numa_aware; int chiplet_partition;
    star_relation_t *relL; relation_t *relO; relation_t *relPS;
    int sf; int node_id; int num_nodes;
} star_gen_args_t;

/* [优化更新] 应用有效截断模拟选择率，天然匹配后续连接探针 */
void * star_gen_thread(void * param) {
    star_gen_args_t *args = (star_gen_args_t*)param;
    if (args->basic_numa || args->numa_aware || args->chiplet_partition) {
        cpu_set_t set; CPU_ZERO(&set);
        int cpu_id;
        if (args->chiplet_partition && g_hwloc_initialized) {
            cpu_id = g_l3_to_cpu[args->node_id][args->tid % g_threads_per_l3];
        } else if (args->numa_aware) {
            cpu_id = get_cpu_id(args->node_id * args->nthreads + args->tid);
        } else {
            cpu_id = get_cpu_id(args->tid);
        }
        CPU_SET(cpu_id, &set);
        sched_setaffinity(0, sizeof(set), &set);
    }
    
    int64_t chunkL = args->relL->num_tuples / args->nthreads;
    int64_t beginL = args->tid * chunkL; int64_t endL = (args->tid == args->nthreads - 1) ? args->relL->num_tuples : beginL + chunkL;
    for(int64_t i = beginL; i < endL; i++) {
        /* L 依然映射所有原域范围以验证自然Miss的真实开销 */
        args->relL->tuples[i].fko = (int32_t)(i % args->relO->num_tuples) + 1;
        args->relL->tuples[i].fkps = (int32_t)(i % args->relPS->num_tuples) + 1;
        args->relL->tuples[i].payload = PAYLOAD_L;
    }
    
    int64_t chunkO = args->relO->num_tuples / args->nthreads;
    int64_t beginO = args->tid * chunkO; int64_t endO = (args->tid == args->nthreads - 1) ? args->relO->num_tuples : beginO + chunkO;
    int64_t valid_O = (args->relO->num_tuples * extern_star_sel_O) / 100;
    for(int64_t i = beginO; i < endO; i++) {
        if (i < valid_O) args->relO->tuples[i].key = (int32_t)(i + 1);
        else args->relO->tuples[i].key = args->relO->num_tuples + 2 + i; /* Out of Bounds */
        args->relO->tuples[i].payload = PAYLOAD_O;
    }
    
    int64_t chunkPS = args->relPS->num_tuples / args->nthreads;
    int64_t beginPS = args->tid * chunkPS; int64_t endPS = (args->tid == args->nthreads - 1) ? args->relPS->num_tuples : beginPS + chunkPS;
    int64_t valid_PS = (args->relPS->num_tuples * extern_star_sel_PS) / 100;
    for(int64_t i = beginPS; i < endPS; i++) {
        if (i < valid_PS) args->relPS->tuples[i].key = (int32_t)(i + 1);
        else args->relPS->tuples[i].key = args->relPS->num_tuples + 2 + i;
        args->relPS->tuples[i].payload = PAYLOAD_PS;
    }
    return NULL;
}

typedef struct { char name[128]; result_t * (*joinAlgo)(relation_t *, relation_t *, int); } algo_t;

typedef struct {
    algo_t * algo; uint32_t nthreads; uint64_t r_size; uint64_t s_size;
    uint32_t r_seed; uint32_t s_seed; double skew; int nonunique_keys; 
    int verbose; int fullrange_keys; int basic_numa; int numa_aware; int chiplet_partition;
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

/* [CRITICAL BUG FIX]: 植入多进程内存遥测打通字段 (Cross-Process Telemetry Aggregation) */
typedef struct { 
    uint64_t total_results; volatile int ready_count; volatile int start_flag; uint64_t max_time_usec; 
    volatile int telemetry_lock; double max_pure; double max_write; double max_prep; double max_wrap; int variant;
    double max_alloc; double max_create; double max_join; double max_free; double max_reduce;   /* [item11] OS 残差细项 */
    uint64_t total_vmpeak; uint64_t total_vmrss; uint64_t total_anonhuge; 
    int64_t total_groups; int64_t top5_groups[5];
} sn_sync_t;

static inline uint64_t get_mem_kb(const char *field) {
    FILE *f = fopen("/proc/self/status", "r"); uint64_t kb = 0; char line[256]; size_t flen = strlen(field);
    if (!f) return 0;
    while (fgets(line, sizeof(line), f)) {
        if (strncmp(line, field, flen) == 0 && sscanf(line, "%*s %llu kB", (unsigned long long *) &kb) == 1) break;
    }
    fclose(f); return kb;
}

/* AnonHugePages 只存在于 /proc/self/smaps_rollup（/proc/self/status 里没有这个字段），
   用来确认这次测量到底有没有真的用到透明大页。 */
static inline uint64_t get_anonhuge_kb(void) {
    FILE *f = fopen("/proc/self/smaps_rollup", "r"); uint64_t kb = 0; char line[256];
    if (!f) return 0;
    while (fgets(line, sizeof(line), f)) {
        if (strncmp(line, "AnonHugePages:", 14) == 0 && sscanf(line, "%*s %llu kB", (unsigned long long *) &kb) == 1) break;
    }
    fclose(f); return kb;
}

static inline void moss_print_timing(struct timeval *start, struct timeval *end) {
    double diff = (end->tv_sec - start->tv_sec) + (end->tv_usec - start->tv_usec) / 1000000.0;
    fprintf(stdout, "%.4f sec\n", diff);
}

static void print_star_breakdown(double compute_sec, double t_pure, double t_write, double t_prep, double t_wrap, int variant, int64_t total_groups, int64_t *top5_groups, uint64_t total_results,
                                 double t_alloc, double t_create, double t_join, double t_free, double t_reduce) {
    double t_mat = t_write + t_prep;
    double t_os_mem = compute_sec - (t_pure + t_mat + t_wrap);
    if (t_os_mem < 0) t_os_mem = 0.0;
    double t_other = t_os_mem - (t_alloc + t_free + t_reduce);   /* barrier/尾部等未归类部分 */
    if (t_other < 0) t_other = 0.0;

    fprintf(stdout, "\n======================================================\n");
    fprintf(stdout, "[PRO STAT] StarJoin Execution Breakdown (Seconds)\n");
    fprintf(stdout, "------------------------------------------------------\n");
    if (chiplet_aware || chiplet_partition) {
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
    } else {
        fprintf(stdout, "[PRO STAT] Algorithm Variant       : %s [%s]\n", variant == 0 ? "starjoin-npo" : "starjoin-vj", extern_star_vj_mode ? "VECTORIZED" : "ROW-BASED");
        fprintf(stdout, "[PRO STAT] Total Wall-Clock Time   : %.4f sec\n", compute_sec);
        fprintf(stdout, "------------------------------------------------------\n");
        fprintf(stdout, "[PRO STAT] 1. Pure Compute Time    : %.4f sec (%.2f%%)\n", t_pure, (t_pure/compute_sec)*100);
        fprintf(stdout, "[PRO STAT] 2. Materialization Time : 0.0000 sec (0.00%%)\n");
        fprintf(stdout, "[PRO STAT] 3. OS Mem Alloc/Free    : %.4f sec (%.2f%%)\n", t_os_mem, (t_os_mem/compute_sec)*100);
        fprintf(stdout, "------------------------------------------------------\n");
    }

    /* [docx item11] OS 残差拆解：回答"OS Mem Alloc/Free 到底包含什么、为何这么长" */
    fprintf(stdout, "[PRO STAT] ---- OS/Setup Breakdown (t_os_mem=%.4f sec) ----\n", t_os_mem);
    fprintf(stdout, "   ├── Result/Table/Vector alloc+memset  : %.4f sec\n", t_alloc);
    fprintf(stdout, "   ├── free                              : %.4f sec\n", t_free);
    fprintf(stdout, "   ├── Final reduction (CCD/NUMA->Global) : %.4f sec\n", t_reduce);
    fprintf(stdout, "   └── Other (barrier/tail/unaccounted)   : %.4f sec\n", t_other);
    fprintf(stdout, "[PRO STAT] ---- Inside Pure Compute (t_pure=%.4f sec) ----\n", t_pure);
    fprintf(stdout, "   ├── pthread_create                    : %.4f sec\n", t_create);
    fprintf(stdout, "   └── pthread_join (含真正计算)          : %.4f sec\n", t_join);
    fprintf(stdout, "[GRP STAT] Total Number of Groups  : %lld\n", (long long)total_groups);
    fprintf(stdout, "[GRP STAT] Top 5 Groups Agg Value  : ");
    for(int k = 0; k < 5 && k < total_groups; k++) {
        fprintf(stdout, "[%d]=%lld ", k, (long long)top5_groups[k]);
    }
    fprintf(stdout, "\n");
    fprintf(stdout, "[GRP STAT] Total Sum of All Aggr   : %llu\n", (unsigned long long)total_results);
    fprintf(stdout, "======================================================\n\n");
}

static char* mystrdup(const char *s) { char *ss = (char*) malloc(strlen(s) + 1); if (ss != NULL) memcpy(ss, s, strlen(s) + 1); return ss; }
void print_version() { printf("\nMOSS-OmniJoin Engine (Hash & Sort-Merge Core)\n"); }
void print_help(char *progname) { printf("Usage: %s [options]\n", progname); }

void parse_args(int argc, char **argv, param_t *cmd_params) {
    int c, i, found; static int verbose_flag = 0, nonunique_flag = 0, fullrange_flag = 0;
    static int basic_numa = 0, numa_aware = 0, ch_partition = 0, scalarsort = 0, scalarmerge = 0;
    static int thp_flag = 0, nothp_flag = 0;
    while (1) {
        static struct option long_options[] = {
            {"verbose", no_argument, &verbose_flag, 1}, {"brief", no_argument, &verbose_flag, 0},
            {"non-unique", no_argument, &nonunique_flag, 1}, {"full-range", no_argument, &fullrange_flag, 1},
            {"basic-numa", no_argument, &basic_numa, 1}, {"numa-aware", no_argument, &numa_aware, 1},
            {"scalarsort", no_argument, &scalarsort, 1}, {"scalarmerge", no_argument, &scalarmerge, 1},
            {"chiplet-partition", no_argument, &ch_partition, 1},
            {"chiplet-aware", no_argument, &chiplet_aware, 1}, {"cpc", required_argument, 0, 'c'},
            {"help", no_argument, 0, 'h'}, {"version", no_argument, 0, 'v'},
            {"algo", required_argument, 0, 'a'}, {"nthreads", required_argument, 0, 'n'},
            {"perfconf", required_argument, 0, 'p'}, {"r-size", required_argument, 0, 'r'},
            {"s-size", required_argument, 0, 's'}, {"perfout", required_argument, 0, 'o'},
            {"r-seed", required_argument, 0, 'x'}, {"s-seed", required_argument, 0, 'y'},
            {"skew", required_argument, 0, 'z'}, {"r-file", required_argument, 0, 'R'},
            {"s-file", required_argument, 0, 'S'}, {"sf", required_argument, 0, 'f'},
            {"groups-O", required_argument, 0, 'W'}, {"groups-PS", required_argument, 0, 'X'},
            {"sel-O", required_argument, 0, 'U'}, {"sel-PS", required_argument, 0, 'V'},
            {"vj-mode", required_argument, 0, 'M'},
            {"pin-r", required_argument, 0, 'A'}, {"bypass-s", no_argument, 0, 'B'},
            {"interleave-s", no_argument, 0, 'I'},
            {"pf-s-nta", no_argument, 0, 'P'}, {"pf-s-dist", required_argument, 0, 'Q'},
            {"thp", no_argument, &thp_flag, 1}, {"no-thp", no_argument, &nothp_flag, 1},
            {0, 0, 0, 0}
        };
        int option_index = 0; 
        c = getopt_long(argc, argv, "a:n:p:r:s:o:x:y:z:R:S:f:j:t:hvc:W:X:U:V:M:PQ:A:BI", long_options, &option_index);
        if (c == -1) break;
        switch (c) {
            case 0: break;
            case 'a':
                i = 0; found = 0;
                while (algos[i].joinAlgo) {
                    if (strcmp(optarg, algos[i].name) == 0) { cmd_params->algo = &algos[i]; found = 1; break; } i++;
                }
                if (!found) { fprintf(stderr, "[ERROR] unknown algorithm '%s'\n", optarg); exit(EXIT_FAILURE); } break;
            case 'c': cores_per_chiplet = atoi(optarg); break;
            case 'h': print_help(argv[0]); exit(EXIT_SUCCESS); case 'v': print_version(); exit(EXIT_SUCCESS);
            case 'n': cmd_params->nthreads = atoi(optarg); break; case 'p': cmd_params->perfconf = mystrdup(optarg); break;
            case 'o': cmd_params->perfout  = mystrdup(optarg); break; case 'r': cmd_params->r_size   = atol(optarg); break;
            case 's': cmd_params->s_size   = atol(optarg); break; case 'x': cmd_params->r_seed   = atoi(optarg); break;
            case 'y': cmd_params->s_seed   = atoi(optarg); break; case 'z': cmd_params->skew     = atof(optarg); break;
            case 'R': cmd_params->loadfileR= mystrdup(optarg); break; case 'S': cmd_params->loadfileS= mystrdup(optarg); break;
            case 'f': cmd_params->sf       = atoi(optarg); break; 
            case 'W': extern_star_groups_O = atoi(optarg); if(extern_star_groups_O < 1) extern_star_groups_O = 1; break;
            case 'X': extern_star_groups_PS = atoi(optarg); if(extern_star_groups_PS < 1) extern_star_groups_PS = 1; break;
            case 'U': extern_star_sel_O = atoi(optarg); if(extern_star_sel_O < 10) extern_star_sel_O = 10; if(extern_star_sel_O > 100) extern_star_sel_O = 100; break;
            case 'V': extern_star_sel_PS = atoi(optarg); if(extern_star_sel_PS < 10) extern_star_sel_PS = 10; if(extern_star_sel_PS > 100) extern_star_sel_PS = 100; break;
            case 'M': extern_star_vj_mode = atoi(optarg); break;
            case 'P': g_prefetch_s_nta = 1; break;
            case 'Q': g_prefetch_s_dist = atoi(optarg); if(g_prefetch_s_dist < 1) g_prefetch_s_dist = 1; break;
            case 'A': g_pin_r_node = atoi(optarg); break;
            case 'B': g_bypass_s = 1; g_prefetch_s_nta = 1; break;   /* S streamed NTA = cache bypass */
            case 'I': g_interleave_s = 1; break;
            default: break;
        }
    }
    cmd_params->nonunique_keys = nonunique_flag; cmd_params->basic_numa = basic_numa; cmd_params->numa_aware = numa_aware;
    cmd_params->chiplet_partition = ch_partition;
    chiplet_partition = ch_partition;   /* [FIX] 同步到全局：starjoin.c 的结果集路由需要它（原先从未赋值） */
    cmd_params->scalar_sort = scalarsort; cmd_params->scalar_merge = scalarmerge;

    /* H4/M9: validate numeric options (0 threads / 0 tuples used to divide by zero) */
    if (cores_per_chiplet < 1) cores_per_chiplet = 16;
    if (cmd_params->nthreads < 1) { fprintf(stderr, "[ERROR] -n/--nthreads must be >= 1\n"); exit(EXIT_FAILURE); }
    if (strncmp(cmd_params->algo->name, "starjoin", 8) != 0) {
        if (cmd_params->r_size < 1) { fprintf(stderr, "[ERROR] -r/--r-size must be >= 1\n"); exit(EXIT_FAILURE); }
        if (cmd_params->s_size < 1) { fprintf(stderr, "[ERROR] -s/--s-size must be >= 1\n"); exit(EXIT_FAILURE); }
    }

    /* [THP] 选项落地：--thp -> 1（全开）/ --no-thp -> 0（4KB 基线）/ 都不给 -> 保持默认 -1 */
    if (thp_flag) g_thp_madvise = 1;
    else if (nothp_flag) g_thp_madvise = 0;

    /* [G12] 未实现选项必须显式失败/告警，不能静默生成与用户预期不同的数据 */
    if (cmd_params->skew > 0.0) {
        fprintf(stderr, "[ERROR] --skew/--zipf is not implemented in this build (would silently generate uniform data); refusing to run\n");
        exit(EXIT_FAILURE);
    }
    if (cmd_params->perfconf || cmd_params->perfout) {
        fprintf(stderr, "[WARN] hardware perf counters (PCM) are not compiled in this build; -p/-o ignored\n");
    }
}

static void moss_generate_single_node(numa_relation_t *numaR, numa_relation_t *numaS, uint64_t r_size, uint64_t s_size, int t_per_node, int i, int num_nodes, int alloc_node) {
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
    /* [G2] num_tuples 必须是真实元组数：padding 行只作对齐余量，不得参与 join。
       分配仍按 padded 大小 + RELATION_PADDING（PRJ pass-2 需要尾部空间），但建表/探测只看 r_sz/s_sz。 */
    numaR->partitions[i].num_tuples = r_sz;
    /* [F1] NUMA-aware: alloc_node=i；chiplet-partition: alloc_node=g_l3_to_numa[i]（0..3），
       不能把 CCD 下标 0..23 当 NUMA 节点号传给 numa_alloc_onnode。 */
    numaR->partitions[i].tuples = moss_numa_alloc_onnode(padded_r_sz * sizeof(tuple_t) + RELATION_PADDING, alloc_node);
    numaS->partitions[i].num_tuples = s_sz;
    numaS->partitions[i].tuples = moss_numa_alloc_onnode(padded_s_sz * sizeof(tuple_t) + RELATION_PADDING, alloc_node);
    
    uint64_t key_start = 1;
    for (uint64_t j = 0; j < r_sz; j++) { numaR->partitions[i].tuples[j].key = key_start + j; numaR->partitions[i].tuples[j].payload = key_start + j; }
    for (uint64_t j = r_sz - 1; j > 0; j--) {
        uint64_t idx = rand() % (j + 1);
        tuple_t tmp = numaR->partitions[i].tuples[j]; numaR->partitions[i].tuples[j] = numaR->partitions[i].tuples[idx]; numaR->partitions[i].tuples[idx] = tmp;
    }
    for (uint64_t j = 0; j < s_sz; j++) { numaS->partitions[i].tuples[j].key = key_start + (rand() % r_sz); numaS->partitions[i].tuples[j].payload = j; }
}

/*=============================================================================
 * MOSS-OmniJoin Main Driver
 *===========================================================================*/
int main(int argc, char **argv) {
    struct timeval start, end;
    relation_t relR, relS;
    result_t *results;

    /* Cap glibc per-thread malloc arenas: 768 threads otherwise reserve ~55 GB of VIRTUAL space. */
    mallopt(M_ARENA_MAX, 8);

    /* [P2] 记录启动时的真实允许掩码（numactl/cpuset），临时钉 CPU0 后必须恢复它，
       而不是恢复成全机 0..N-1 —— 后者会覆盖 numactl --cpunodebind，使 bind-* 列失真。 */
    cpu_set_t orig_affinity; CPU_ZERO(&orig_affinity);
    int orig_affinity_valid = (sched_getaffinity(0, sizeof(orig_affinity), &orig_affinity) == 0);
    cpu_set_t set; CPU_ZERO(&set); CPU_SET(0, &set);
    if (sched_setaffinity(0, sizeof(set), &set) < 0) perror("sched_setaffinity");

    param_t cmd_params = {0};
    cmd_params.algo     = &algos[0]; cmd_params.nthreads = 2;
    cmd_params.r_size   = 128000000; cmd_params.s_size   = 128000000;
    cmd_params.r_seed   = 12345; cmd_params.s_seed   = 54321; cmd_params.skew     = 0.0;

    parse_args(argc, argv, &cmd_params);

    /* [INIT & VALIDATE] HWLOC 硬件拓扑加载前移至极早期。
       [FIX] 改为**无条件**初始化：结果集路由需要真实的 L3 切片数（本机 24 x 32MB = 768MB）。
       原先只在 chiplet_* 模式下初始化，导致 baseline / numa-aware 路径只能按
       CPU 数 / cores_per_chiplet 推算，会把 L3 总量算成 1536MB。 */
    {
        int l3_count = init_hwloc_topology();
        if (chiplet_aware || cmd_params.chiplet_partition || cmd_params.numa_aware || l3_count <= 0) {
            fprintf(stdout, "[INFO ] L3(CCD)->NUMA map:");
            for (int _i = 0; _i < g_num_l3_caches; _i++) fprintf(stdout, " %d", g_l3_to_numa[_i]);
            fprintf(stdout, "\n"); fflush(stdout);
        }
        if (chiplet_aware || cmd_params.chiplet_partition || l3_count <= 0) {
            if (l3_count > 0) {
                fprintf(stdout, "[INFO ] HWLOC Topology Initialized Successfully. Detected %d L3 Caches (CCDs).\n", l3_count);
            } else {
                fprintf(stdout, "[WARN ] HWLOC Topology Initialization Failed or Fallback Mode. Using Virtual Chiplets.\n");
            }
            fflush(stdout);
        }
    }

#ifdef KEY_8B
    cmd_params.scalar_sort = 1; cmd_params.scalar_merge = 1;
#endif
    scalarsortflag  = cmd_params.scalar_sort; scalarmergeflag = cmd_params.scalar_merge;
    numalocalize    = cmd_params.basic_numa; nthreads        = cmd_params.nthreads;
    
    int is_starjoin = (strncmp(cmd_params.algo->name, "starjoin", 8) == 0);

    /* ============================================================================
     * [SHARED-NOTHING MODE] OS Sandboxed 隔离执行引擎
     * ============================================================================ */
    if (cmd_params.numa_aware || cmd_params.chiplet_partition) {
        /* [G3] SN 模式是“每节点重放 1/N 数据”模型，关系缓存完全不参与；明确告警，
           避免把“跨模式复用同一份数据”写进结论。 */
        if (cmd_params.loadfileR || cmd_params.loadfileS)
            fprintf(stdout, "[WARN] relation cache (-R/-S) is ignored in SN mode (numa-aware/chiplet-partition); per-node data is regenerated\n");
        int num_nodes;
        if (cmd_params.chiplet_partition) {
            if (g_threads_per_l3 <= 0) g_threads_per_l3 = cores_per_chiplet;
            num_nodes = (g_hwloc_initialized && g_num_l3_caches > 0) ? g_num_l3_caches : (cmd_params.nthreads / g_threads_per_l3);
            if (num_nodes <= 0) num_nodes = 1;
            fprintf(stdout, "[INFO ] Running in Chiplet-Aware Shared-Nothing Mode (CCD-level, %d Partitions).\n", num_nodes);
        } else {
            fprintf(stdout, "[INFO ] Running in NUMA-Aware Shared-Nothing Mode (OS Sandboxed).\n");
            num_nodes = get_num_numa_regions();
        }
        int t_per_node = cmd_params.nthreads / num_nodes;
        if (t_per_node == 0) t_per_node = 1;

        if (is_starjoin) {
            cmd_params.sf = cmd_params.sf > 0 ? cmd_params.sf : 1;
            int64_t local_nL  = (6000000LL * cmd_params.sf) / num_nodes;
            int64_t local_nO  = (1500000LL * cmd_params.sf) / num_nodes;
            int64_t local_nPS = ( 800000LL * cmd_params.sf) / num_nodes;

            int64_t groups_count = (int64_t)extern_star_groups_O * extern_star_groups_PS;
            uint64_t result_vec_size = groups_count * sizeof(int64_t);
            uint64_t inter_bytes = 0;
            
            if (strncmp(cmd_params.algo->name, "starjoin-npo", 12) == 0) {
                uint32_t nbucketsO = local_nO / 2; if(nbucketsO < 1) nbucketsO = 1;
                uint32_t nbucketsPS = local_nPS / 2; if(nbucketsPS < 1) nbucketsPS = 1;
                inter_bytes = (nbucketsO + nbucketsPS) * 16;
                fprintf(stdout, "[MEM STATE] Algorithm: starjoin-npo. Intermediate Hash Tables size: %.2lf MB\n", (double)inter_bytes / 1048576.0);
            } else if (strncmp(cmd_params.algo->name, "starjoin-vj", 11) == 0) {
                inter_bytes = (local_nO + local_nPS + 2) * sizeof(int32_t);
                fprintf(stdout, "[MEM STATE] Algorithm: starjoin-vj. Intermediate Vectors size: %.2lf MB\n", (double)inter_bytes / 1048576.0);
            } else if (strncmp(cmd_params.algo->name, "starjoin-pro", 12) == 0) {
                inter_bytes = local_nL * 8; 
                fprintf(stdout, "[MEM STATE] Algorithm: starjoin-pro. Intermediate Materialized Arrays size: %.2lf MB\n", (double)inter_bytes / 1048576.0);
            }

            uint64_t L2_THRESH = L2_CACHE_THRESHOLD;
            uint64_t L3_THRESH = L3_CACHE_THRESHOLD;
            
            if (chiplet_aware || chiplet_partition) {
                if (result_vec_size > L3_THRESH) {
                    fprintf(stdout, "[MEM STATE] Shared Result Vector (%.2lf MB) > L3 Cache (32MB). Fallback to Global Atomics.\n", (double)result_vec_size / 1048576.0);
                } else {
                    fprintf(stdout, "[MEM STATE] Shared Result Vector (%.2lf MB) fits in L3 Cache. Using Chiplet-Shared Vectors.\n", (double)result_vec_size / 1048576.0);
                }
            } else {
                uint64_t total_ccd_footprint = result_vec_size * cores_per_chiplet;
                if (result_vec_size > L2_THRESH || total_ccd_footprint > L3_THRESH) {
                    fprintf(stdout, "[MEM STATE] Private Result Vector (%.2lf MB/thread, %.2lf MB/CCD) exceeds Cache limit. Fallback to Global Atomics.\n", 
                            (double)result_vec_size / 1048576.0, (double)total_ccd_footprint / 1048576.0);
                } else {
                    fprintf(stdout, "[MEM STATE] Private Result Vector (%.2lf MB/thread) fits in L1/L2 Cache. Using Thread-Private Vectors.\n", 
                            (double)result_vec_size / 1048576.0);
                }
            }
        }
        fflush(stdout);
        
        moss_sn_mode = 1; 

        sn_sync_t *sync_mem = mmap(NULL, sizeof(sn_sync_t), PROT_READ | PROT_WRITE, MAP_SHARED | MAP_ANONYMOUS, -1, 0);
        sync_mem->total_results = 0; sync_mem->ready_count = 0; sync_mem->start_flag = 0; sync_mem->max_time_usec = 0;
        sync_mem->telemetry_lock = 0;
        sync_mem->total_vmpeak = 0; sync_mem->total_vmrss = 0; sync_mem->total_anonhuge = 0;
        
        for (int i = 0; i < num_nodes; i++) {
            pid_t pid = fork();
            if (pid < 0) exit(EXIT_FAILURE);
            if (pid == 0) {
                if (cmd_params.chiplet_partition) {
                    cpu_set_t cmask; CPU_ZERO(&cmask);
                    for (int c = 0; c < t_per_node; c++) {
                        int pc = (g_hwloc_initialized) ? g_l3_to_cpu[i][c % g_threads_per_l3] : get_cpu_id(i * g_threads_per_l3 + c);
                        CPU_SET(pc, &cmask);
                    }
                    sched_setaffinity(0, sizeof(cpu_set_t), &cmask);
                    if (numa_available() >= 0 && g_hwloc_initialized) {
                        /* [C1 FIX] 这里只能用“只绑内存”的 numa_set_membind：
                           numa_bind() 会把 CPU 亲和性重置为该 NUMA 节点的全部 CPU，
                           从而覆盖上面刚设好的 CCD(32 CPU) 掩码，导致所有子进程的
                           worker 线程堆到同一批 CPU 上（实测 768 线程挤在 CPU 0-31）。 */
                        struct bitmask *nmask = numa_allocate_nodemask();
                        if (nmask) { numa_bitmask_setbit(nmask, g_l3_to_numa[i]); numa_set_membind(nmask); numa_free_nodemask(nmask); }
                    }
                } else if (numa_available() >= 0) {
                    /* [F3] 不要用 numa_bind()：它会重置 CPU 亲和；显式绑 node i 的 CPU + membind。 */
                    struct bitmask *cpus = numa_allocate_cpumask();
                    if (cpus) {
                        if (numa_node_to_cpus(i, cpus) == 0) {
                            cpu_set_t cmask; CPU_ZERO(&cmask); int nc = 0;
                            for (int c = 0; c < cpus->size; c++)
                                if (numa_bitmask_isbitset(cpus, c)) { CPU_SET(c, &cmask); nc++; }
                            if (nc > 0 && sched_setaffinity(0, sizeof(cpu_set_t), &cmask) != 0)
                                fprintf(stderr, "[WARN] SN child %d sched_setaffinity(node %d) failed\n", i, i);
                        }
                        numa_free_cpumask(cpus);
                    }
                    struct bitmask *mask = numa_allocate_nodemask();
                    if (mask) {
                        numa_bitmask_setbit(mask, i);
                        numa_set_membind(mask);   /* libnuma: void；绑定后用 get_mempolicy/numa_maps 复核 */
                        numa_free_nodemask(mask);
                    }
                }
                
                if (is_starjoin) {
                    cmd_params.sf = cmd_params.sf > 0 ? cmd_params.sf : 1;
                    int64_t local_nL  = (6000000LL * cmd_params.sf) / num_nodes;
                    int64_t local_nO  = (1500000LL * cmd_params.sf) / num_nodes;
                    int64_t local_nPS = ( 800000LL * cmd_params.sf) / num_nodes;

                    star_relation_t relL; relL.num_tuples = local_nL; relL.tuples = malloc(local_nL * sizeof(star_tuple_t));
                    relation_t relO; relO.num_tuples = local_nO; relO.tuples = malloc(local_nO * sizeof(tuple_t));
                    relation_t relPS; relPS.num_tuples = local_nPS; relPS.tuples = malloc(local_nPS * sizeof(tuple_t));

                    pthread_t c_tid[t_per_node]; pthread_attr_t c_attr; pthread_attr_init(&c_attr); pthread_attr_setstacksize(&c_attr, (size_t)2 * 1024 * 1024);   /* [空间优化] */
                    star_gen_args_t *gen_args = malloc(t_per_node * sizeof(star_gen_args_t));
                    for(uint32_t j = 0; j < t_per_node; j++) {
                        gen_args[j].tid = j; gen_args[j].nthreads = t_per_node;
                        gen_args[j].basic_numa = 0; gen_args[j].numa_aware = 1;
                        gen_args[j].chiplet_partition = cmd_params.chiplet_partition;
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
                    
                    uint64_t my_vmpeak = get_mem_kb("VmPeak");
                    uint64_t my_vmrss = get_mem_kb("VmRSS");
                    uint64_t my_anonhuge = get_anonhuge_kb();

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
                            sync_mem->max_alloc = bd->t_alloc;   sync_mem->max_create = bd->t_create;
                            sync_mem->max_join  = bd->t_join;    sync_mem->max_free   = bd->t_free;
                            sync_mem->max_reduce= bd->t_reduce;
                            sync_mem->variant   = bd->variant;
                            sync_mem->total_groups = bd->total_groups;
                            for (int k = 0; k < 5; k++) sync_mem->top5_groups[k] = bd->top5_groups[k];
                        }
                    }
                    sync_mem->total_vmpeak += my_vmpeak;
                    sync_mem->total_vmrss += my_vmrss;
                    sync_mem->total_anonhuge += my_anonhuge;
                    __sync_lock_release(&sync_mem->telemetry_lock);
                    
                    exit(0); 
                } else {
                    numa_relation_t numaR, numaS;
                    moss_generate_single_node(&numaR, &numaS, cmd_params.r_size, cmd_params.s_size, t_per_node, i, num_nodes,
                                               cmd_params.chiplet_partition ? g_l3_to_numa[i] : i);
                    __sync_fetch_and_add(&sync_mem->ready_count, 1);
                    while (sync_mem->start_flag == 0) { sched_yield(); }
                    struct timeval t1, t2; gettimeofday(&t1, NULL);
                    result_t *res = cmd_params.algo->joinAlgo(&numaR.partitions[i], &numaS.partitions[i], t_per_node);
                    gettimeofday(&t2, NULL);
                    uint64_t usecs = (t2.tv_sec - t1.tv_sec) * 1000000ULL + (t2.tv_usec - t1.tv_usec);

                    uint64_t my_vmpeak = get_mem_kb("VmPeak");
                    uint64_t my_vmrss = get_mem_kb("VmRSS");
                    uint64_t my_anonhuge = get_anonhuge_kb();

                    while (__sync_lock_test_and_set(&sync_mem->telemetry_lock, 1)) { __asm__ __volatile__("pause"); }
                    sync_mem->total_results += res->totalresults;
                    if (usecs > sync_mem->max_time_usec) { sync_mem->max_time_usec = usecs; }
                    sync_mem->total_vmpeak += my_vmpeak;
                    sync_mem->total_vmrss += my_vmrss;
                    sync_mem->total_anonhuge += my_anonhuge;
                    __sync_lock_release(&sync_mem->telemetry_lock);
                    exit(0);
                }
            }
        }
        
        while (sync_mem->ready_count < num_nodes) { sched_yield(); }
        gettimeofday(&start, NULL); sync_mem->start_flag = 1;
        
        int ok_nodes = 0;
        for (int i = 0; i < num_nodes; i++) {
            int status; pid_t w = wait(&status);
            if (w < 0) { fprintf(stderr, "[FATAL] wait() failed for SN child\n"); exit(EXIT_FAILURE); }
            if (WIFSIGNALED(status)) { fprintf(stderr, "[FATAL] SN Node Worker crashed (signal %d)!\n", WTERMSIG(status)); exit(EXIT_FAILURE); }
            if (!WIFEXITED(status) || WEXITSTATUS(status) != 0) {
                fprintf(stderr, "[FATAL] SN child failed (exit=%d, signal=%d); refusing to report a partial result\n",
                        WIFEXITED(status) ? WEXITSTATUS(status) : -1, WIFSIGNALED(status) ? WTERMSIG(status) : 0);
                exit(EXIT_FAILURE);
            }
            ok_nodes++;
        }
        if (ok_nodes != num_nodes) { fprintf(stderr, "[FATAL] only %d/%d SN children completed\n", ok_nodes, num_nodes); exit(EXIT_FAILURE); }
        
        gettimeofday(&end, NULL); moss_sn_mode = 0;
        double compute_sec = sync_mem->max_time_usec / 1000000.0;
        double global_tps = (cmd_params.r_size) / compute_sec;
        uint64_t data_bytes = (cmd_params.r_size + cmd_params.s_size) * sizeof(tuple_t);

        if(is_starjoin) {
            global_tps = (6000000LL * cmd_params.sf) / compute_sec;
            data_bytes = (6000000LL * sizeof(star_tuple_t)) + ((1500000LL + 800000LL) * sizeof(tuple_t));
            data_bytes *= cmd_params.sf;
        }
        
        fprintf(stdout, "[INFO ] SN-Join Output Cardinality = %llu.\n", (unsigned long long)sync_mem->total_results);
        fprintf(stdout, "\n======================================================\n");
        fprintf(stdout, "[STAT ] >>> TRUE GLOBAL PERFORMANCE (SN-MODE) <<<\n");
        fprintf(stdout, "[STAT ] ALGO WRAPPER WALL-CLOCK: %.4f sec\n", compute_sec);
        fprintf(stdout, "[STAT ] GLOBAL THROUGHPUT      : %.2f Tuples/sec\n", global_tps);
        fprintf(stdout, "------------------------------------------------------\n");
        fprintf(stdout, "[STAT ] TOTAL-MEM-USE-MB: %.2lf\n", (double) sync_mem->total_vmpeak / 1024.0);
        fprintf(stdout, "[STAT ] MEM-RSS-MB:       %.2lf\n", (double) sync_mem->total_vmrss / 1024.0);
        fprintf(stdout, "[THP  ] thp_opt=%d madvised_allocs=%llu madvised_MB=%.1f\n",
                g_thp_madvise, g_thp_allocs, (double)g_thp_bytes / 1048576.0);
        fprintf(stdout, "[STAT ] ANON-HUGEPAGES-MB:%.2lf\n", (double) sync_mem->total_anonhuge / 1024.0);
        fprintf(stdout, "[STAT ] MEM-UTILIZATION:  %.4lf\n", data_bytes > 0 ? ((double) sync_mem->total_vmpeak * 1024.0 / (double) data_bytes) : 0.0);
        fprintf(stdout, "======================================================\n");
        
        if (is_starjoin) {
            print_star_breakdown(compute_sec, sync_mem->max_pure, sync_mem->max_write, sync_mem->max_prep, sync_mem->max_wrap, sync_mem->variant, sync_mem->total_groups, (int64_t*)sync_mem->top5_groups, sync_mem->total_results,
                                 sync_mem->max_alloc, sync_mem->max_create, sync_mem->max_join, sync_mem->max_free, sync_mem->max_reduce);
        }
        munmap(sync_mem, sizeof(sn_sync_t));
        return 0;
    }

    /* ============================================================================
     * [SINGLE PROCESS MODE] 普通单进程模式
     * ============================================================================ */
    /* The startup warm-up pinned the whole process to CPU 0 (sched_setaffinity above).
     * Ordinary joins set their own per-thread affinity and are unaffected, but
     * starjoin_run() derives its thread placement from the INHERITED process mask,
     * so leaving it at {CPU 0} collapsed all 768 starjoin threads onto one core.
     * Restore the full CPU set before the single-process join phase. */
    {
        if (orig_affinity_valid) {
            sched_setaffinity(0, sizeof(orig_affinity), &orig_affinity);   /* [P2] 恢复启动掩码 */
        } else {
            cpu_set_t all; CPU_ZERO(&all);
            long ncpu = sysconf(_SC_NPROCESSORS_ONLN);
            if (ncpu > 0) {
                for (long c = 0; c < ncpu; c++) CPU_SET(c, &all);
                sched_setaffinity(0, sizeof(all), &all);
            }
        }
    }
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

        pthread_t tid[cmd_params.nthreads]; pthread_attr_t attr; pthread_attr_init(&attr); pthread_attr_setstacksize(&attr, (size_t)2 * 1024 * 1024);   /* [空间优化] */
        star_gen_args_t *gen_args = malloc(cmd_params.nthreads * sizeof(star_gen_args_t));
        for(uint32_t i = 0; i < cmd_params.nthreads; i++) {
            gen_args[i].tid = i; gen_args[i].nthreads = cmd_params.nthreads;
            gen_args[i].basic_numa = cmd_params.basic_numa; gen_args[i].numa_aware = 0; 
            gen_args[i].chiplet_partition = cmd_params.chiplet_partition;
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
        
        int64_t groups_count = (int64_t)extern_star_groups_O * extern_star_groups_PS;
        uint64_t result_vec_size = groups_count * sizeof(int64_t);
        uint64_t inter_bytes = 0;
        
        if (strncmp(cmd_params.algo->name, "starjoin-npo", 12) == 0) {
            uint32_t nbucketsO = nO / 2; if(nbucketsO < 1) nbucketsO = 1;
            uint32_t nbucketsPS = nPS / 2; if(nbucketsPS < 1) nbucketsPS = 1;
            inter_bytes = (nbucketsO + nbucketsPS) * 16;
            fprintf(stdout, "[MEM STATE] Algorithm: starjoin-npo. Intermediate Hash Tables size: %.2lf MB\n", (double)inter_bytes / 1048576.0);
        } else if (strncmp(cmd_params.algo->name, "starjoin-vj", 11) == 0) {
            inter_bytes = (nO + nPS + 2) * sizeof(int32_t);
            fprintf(stdout, "[MEM STATE] Algorithm: starjoin-vj. Intermediate Vectors size: %.2lf MB\n", (double)inter_bytes / 1048576.0);
        } else if (strncmp(cmd_params.algo->name, "starjoin-pro", 12) == 0) {
            inter_bytes = nL * 8; 
            fprintf(stdout, "[MEM STATE] Algorithm: starjoin-pro. Intermediate Materialized Arrays size: %.2lf MB\n", (double)inter_bytes / 1048576.0);
        }

        uint64_t L2_THRESH = L2_CACHE_THRESHOLD;
        uint64_t L3_THRESH = L3_CACHE_THRESHOLD;
        
        if (chiplet_aware || chiplet_partition) {
            if (result_vec_size > L3_THRESH) {
                fprintf(stdout, "[MEM STATE] Shared Result Vector (%.2lf MB) > L3 Cache (32MB). Fallback to Global Atomics.\n", (double)result_vec_size / 1048576.0);
            } else {
                fprintf(stdout, "[MEM STATE] Shared Result Vector (%.2lf MB) fits in L3 Cache. Using Chiplet-Shared Vectors.\n", (double)result_vec_size / 1048576.0);
            }
        } else {
            uint64_t total_ccd_footprint = result_vec_size * cores_per_chiplet;
            if (result_vec_size > L2_THRESH || total_ccd_footprint > L3_THRESH) {
                fprintf(stdout, "[MEM STATE] Private Result Vector (%.2lf MB/thread, %.2lf MB/CCD) exceeds Cache limit. Fallback to Global Atomics.\n", 
                        (double)result_vec_size / 1048576.0, (double)total_ccd_footprint / 1048576.0);
            } else {
                fprintf(stdout, "[MEM STATE] Private Result Vector (%.2lf MB/thread) fits in L1/L2 Cache. Using Thread-Private Vectors.\n", 
                        (double)result_vec_size / 1048576.0);
            }
        }
        fflush(stdout);

        gettimeofday(&start, NULL);
        
        star_bundle_t bundle = {&relL, &relO, &relPS};
        results = cmd_params.algo->joinAlgo((relation_t*)&bundle, NULL, cmd_params.nthreads);
        
        gettimeofday(&end, NULL);
        
        double compute_sec = (end.tv_sec - start.tv_sec) + (end.tv_usec - start.tv_usec) / 1000000.0;
        
        fprintf(stdout, "[INFO ] Join Output Cardinality = %llu.\n", (unsigned long long)results->totalresults);
        fprintf(stdout, "[INFO ] Join Total Compute Time (Wall-Clock) = "); moss_print_timing(&start, &end);
        
        if (results->resultlist) {
            star_breakdown_t *bd = (star_breakdown_t*) results->resultlist;
            print_star_breakdown(compute_sec, bd->t_pure_compute, bd->t_mat_write, bd->t_mat_prep, bd->t_wrapper_prep, bd->variant, bd->total_groups, bd->top5_groups, results->totalresults,
                                 bd->t_alloc, bd->t_create, bd->t_join, bd->t_free, bd->t_reduce);
            free(results->resultlist);
        }
        
        free(results); free(relL.tuples); free(relO.tuples); free(relPS.tuples);
        return 0;
    }

    int gen_threads_R = (cmd_params.r_size < (uint64_t)cmd_params.nthreads) ? 1 : cmd_params.nthreads;
    int gen_threads_S = (cmd_params.s_size < (uint64_t)cmd_params.nthreads) ? 1 : cmd_params.nthreads;
    /* [G12/P4] 数据模式：0=唯一稠密键(默认)，1=R 随机重复键，2=S 全范围重复外键 */
    int r_gen_mode = cmd_params.nonunique_keys ? 1 : 0;
    int s_gen_mode = cmd_params.fullrange_keys ? 2 : 0;

    tuple_t * safe_R;
    if (g_pin_r_node >= 0 && numa_available() >= 0) {
        safe_R = (tuple_t *) numa_alloc_onnode(cmd_params.r_size * sizeof(tuple_t) + RELATION_PADDING, g_pin_r_node);
        if (!safe_R) safe_R = (tuple_t *) moss_aligned_alloc(cmd_params.r_size * sizeof(tuple_t) + RELATION_PADDING);
    } else {
        safe_R = (tuple_t *) moss_aligned_alloc(cmd_params.r_size * sizeof(tuple_t) + RELATION_PADDING);
    }
    tuple_t * safe_S;
    if (g_interleave_s && numa_available() >= 0) {
        safe_S = (tuple_t *) numa_alloc_interleaved(cmd_params.s_size * sizeof(tuple_t) + RELATION_PADDING);
        if (!safe_S) safe_S = (tuple_t *) moss_aligned_alloc(cmd_params.s_size * sizeof(tuple_t) + RELATION_PADDING);
    } else {
        safe_S = (tuple_t *) moss_aligned_alloc(cmd_params.s_size * sizeof(tuple_t) + RELATION_PADDING);
    }
    if (!safe_R || !safe_S) { perror("safe relation alloc"); exit(EXIT_FAILURE); }
    fprintf(stdout, "[INFO ] NUMA policy: pin-r=%d bypass-s=%d nta-s=%d interleave-s=%d s-nta-dist=%d\n",
            g_pin_r_node, g_bypass_s, g_prefetch_s_nta, g_interleave_s, g_prefetch_s_dist);

    fprintf(stdout, "[INFO ] Relation R: %.2lf MiB, %llu tuples... ",
            (double) sizeof(tuple_t) * cmd_params.r_size / (1024.0 * 1024.0), (unsigned long long)cmd_params.r_size);
    fflush(stdout);
    gettimeofday(&start, NULL);
    if (cmd_params.loadfileR && relation_cache_match(cmd_params.loadfileR, cmd_params.r_size, (int64_t)cmd_params.r_size, cmd_params.r_seed, r_gen_mode)) {
        relR.num_tuples = cmd_params.r_size;
        relR.tuples = safe_R;
        if (parallel_load_relation_into(&relR, cmd_params.r_size, gen_threads_R, cmd_params.r_size, cmd_params.r_seed, r_gen_mode, cmd_params.loadfileR) == 0) {
            printf("LOADED-CACHE ");
        } else {
            seed_generator(cmd_params.r_seed);
            relR.tuples = safe_R;
            parallel_create_relation_ex(&relR, cmd_params.r_size, gen_threads_R, cmd_params.r_size, r_gen_mode);
            if (parallel_save_relation(&relR, cmd_params.r_size, cmd_params.r_seed, r_gen_mode, cmd_params.loadfileR) != 0)
                fprintf(stderr, "[WARN] cache save failed: %s\n", cmd_params.loadfileR);
        }
    } else {
        seed_generator(cmd_params.r_seed);
        relR.tuples = safe_R;
        parallel_create_relation_ex(&relR, cmd_params.r_size, gen_threads_R, cmd_params.r_size, r_gen_mode);
        if (cmd_params.loadfileR && parallel_save_relation(&relR, cmd_params.r_size, cmd_params.r_seed, r_gen_mode, cmd_params.loadfileR) != 0)
            fprintf(stderr, "[WARN] cache save failed: %s\n", cmd_params.loadfileR);
    }
    gettimeofday(&end, NULL); moss_print_timing(&start, &end);

    fprintf(stdout, "[INFO ] Relation S: %.2lf MiB, %llu tuples... ",
            (double) sizeof(tuple_t) * cmd_params.s_size / (1024.0 * 1024.0), (unsigned long long)cmd_params.s_size);
    fflush(stdout);
    gettimeofday(&start, NULL);
    if (cmd_params.loadfileS && relation_cache_match(cmd_params.loadfileS, cmd_params.s_size, (int64_t)cmd_params.r_size, cmd_params.s_seed, s_gen_mode)) {
        relS.num_tuples = cmd_params.s_size;
        relS.tuples = safe_S;
        if (parallel_load_relation_into(&relS, cmd_params.s_size, gen_threads_S, cmd_params.r_size, cmd_params.s_seed, s_gen_mode, cmd_params.loadfileS) == 0) {
            printf("LOADED-CACHE ");
        } else {
            seed_generator(cmd_params.s_seed);
            relS.tuples = safe_S;
            parallel_create_relation_ex(&relS, cmd_params.s_size, gen_threads_S, cmd_params.r_size, s_gen_mode);
            if (parallel_save_relation(&relS, cmd_params.r_size, cmd_params.s_seed, s_gen_mode, cmd_params.loadfileS) != 0)
                fprintf(stderr, "[WARN] cache save failed: %s\n", cmd_params.loadfileS);
        }
    } else {
        seed_generator(cmd_params.s_seed);
        relS.tuples = safe_S;
        parallel_create_relation_ex(&relS, cmd_params.s_size, gen_threads_S, cmd_params.r_size, s_gen_mode);
        if (cmd_params.loadfileS && parallel_save_relation(&relS, cmd_params.r_size, cmd_params.s_seed, s_gen_mode, cmd_params.loadfileS) != 0)
            fprintf(stderr, "[WARN] cache save failed: %s\n", cmd_params.loadfileS);
    }
    gettimeofday(&end, NULL); moss_print_timing(&start, &end);

    fprintf(stdout, "[INFO ] Running Join Algorithm: %s (%d threads)\n", cmd_params.algo->name, cmd_params.nthreads);

    gettimeofday(&start, NULL);
    results = cmd_params.algo->joinAlgo(&relR, &relS, cmd_params.nthreads);
    gettimeofday(&end, NULL);

    fprintf(stdout, "[INFO ] Join Output Cardinality = %llu.\n", (unsigned long long)results->totalresults);
    fprintf(stdout, "[INFO ] Join Total Compute Time (Wall-Clock) = "); moss_print_timing(&start, &end);

    {
        uint64_t vmpeak_kb = get_mem_kb("VmPeak"); uint64_t vmrss_kb  = get_mem_kb("VmRSS");
        uint64_t anonhuge_kb = get_anonhuge_kb();   /* 真正被 THP 覆盖的匿名内存 */
        uint64_t data_bytes = (cmd_params.r_size + cmd_params.s_size) * sizeof(tuple_t);
        fprintf(stdout, "------------------------------------------------------\n");
        fprintf(stdout, "[STAT ] TOTAL-MEM-USE-MB: %.2lf\n", (double) vmpeak_kb / 1024.0);
        fprintf(stdout, "[STAT ] MEM-RSS-MB:       %.2lf\n", (double) vmrss_kb / 1024.0);
        fprintf(stdout, "[THP  ] thp_opt=%d madvised_allocs=%llu madvised_MB=%.1f\n",
                g_thp_madvise, g_thp_allocs, (double)g_thp_bytes / 1048576.0);
        fprintf(stdout, "[STAT ] ANON-HUGEPAGES-MB:%.2lf\n", (double) anonhuge_kb / 1024.0);
        fprintf(stdout, "[STAT ] MEM-UTILIZATION:  %.4lf\n", data_bytes > 0 ? ((double) vmpeak_kb * 1024.0 / (double) data_bytes) : 0.0);
        fprintf(stdout, "------------------------------------------------------\n"); fflush(stdout);
    }

    exit(0);
}
