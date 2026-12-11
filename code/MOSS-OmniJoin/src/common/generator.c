#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif

#include <stdlib.h>
/* @version $Id: generator.c 4546 2013-12-07 13:56:09Z bcagri $ */

#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif
#include <sched.h>              /* CPU_ZERO, CPU_SET */
#include <pthread.h>            /* pthread_attr_setaffinity_np */
#include <stdio.h>              /* perror */
#include <stdlib.h>             /* posix_memalign */
#include <math.h>               /* fmod, pow */
#include <time.h>               /* time() */
#include <unistd.h>             /* getpagesize() */
#include <sys/stat.h>           /* stat(): cache size validation */
#include <string.h>             /* memcpy() */

#include "cpu_mapping.h"        /* get_cpu_id() */
#include "generator.h"
#include <fcntl.h>
#include <unistd.h>          /* create_relation_*() */
#include "affinity.h"           /* pthread_attr_setaffinity_np */
#include "genzipf.h"            /* gen_zipf() */
#include "lock.h"
#include "prj_params.h"         /* RELATION_PADDING for Parallel Radix */

/* return a random number in range [0,N] */
#define RAND_RANGE(N) ((double)rand() / ((double)RAND_MAX + 1) * (N))
#define RAND_RANGE48(N,STATE) ((double)nrand48(STATE)/((double)RAND_MAX+1)*(N))
#define MALLOC(SZ) alloc_aligned(SZ+RELATION_PADDING) /*moss_aligned_alloc(SZ+RELATION_PADDING)*/ 

/* [空间优化] 关系生成/加载线程的栈大小。
 * 默认 8 MB x nthreads(768) = 6 GiB 虚拟空间，而 VmPeak 会把它算进去，
 * 小规模测量时 VmPeak 常常是 RSS 的 100+ 倍 —— 元凶就是这些线程栈。
 * 生成/加载线程没有大栈变量（只有 RNG 状态与标量），1 MB 足够。 */
#ifndef MOSS_GEN_STACK_KB
#define MOSS_GEN_STACK_KB 1024
#endif
#define FREE(X,SZ) free(X)

#ifndef BARRIER_ARRIVE
/** barrier wait macro */
#define BARRIER_ARRIVE(B,RV)                            \
    RV = pthread_barrier_wait(B);                       \
    if(RV !=0 && RV != PTHREAD_BARRIER_SERIAL_THREAD){  \
        printf("Couldn't wait on barrier\n");           \
        exit(EXIT_FAILURE);                             \
    }
#endif

/* Uncomment the following to persist input relations to disk. */
/* #define PERSIST_RELATIONS 1 */

/** An experimental feature to allocate input relations numa-local */
int numalocalize;
int nthreads;

static int seeded = 0;
static unsigned int seedValue;

void *
alloc_aligned(size_t size)
{
    void * ret;
    int rv;
    rv = posix_memalign((void**)&ret, CACHE_LINE_SIZE, size);

    if (rv) { 
        perror("[ERROR] alloc_aligned() failed: out of memory");
        return 0; 
    }

#ifdef MADV_HUGEPAGE
    /* [THP] --thp：关系表(R/S)是最大的一块分配，必须显式要 2MB 大页（页对齐后 madvise） */
    if (g_thp_madvise != 0) moss_madv_hugepage(ret, size);   /* [G9] 与 tuple_types.h 的 -1/-0 语义一致 */
#endif
    
    /** Not an elegant way of passing whether we will numa-localize, but this
        feature is experimental anyway. */
    if(numalocalize) {
        tuple_t * mem     = (tuple_t *) ret;
        uint64_t  ntuples = size / sizeof(tuple_t);
        numa_localize(mem, ntuples, nthreads);
    }

    return ret;
}

void 
seed_generator(unsigned int seed) 
{
    srand(seed);
    seedValue = seed;
    seeded = 1;
}

/** Check wheter seeded, if not seed the generator with current time */
static void
check_seed()
{
    if(!seeded) {
        seedValue = time(NULL);
        srand(seedValue);
        seeded = 1;
    }
}


/** 
 * Shuffle tuples of the relation using Knuth shuffle.
 * 
 * @param relation 
 */
void 
knuth_shuffle(relation_t * relation)
{
    int i;
    for (i = relation->num_tuples - 1; i > 0; i--) {
        int64_t  j              = RAND_RANGE(i);
        intkey_t tmp            = relation->tuples[i].key;
        relation->tuples[i].key = relation->tuples[j].key;
        relation->tuples[j].key = tmp;
    }
}

void 
knuth_shuffle48(relation_t * relation, unsigned short * state)
{
    int i;
    for (i = relation->num_tuples - 1; i > 0; i--) {
        int64_t  j              = RAND_RANGE48(i, state);
        intkey_t tmp            = relation->tuples[i].key;
        relation->tuples[i].key = relation->tuples[j].key;
        relation->tuples[j].key = tmp;
    }
}

/**
 * Generate unique tuple IDs with Knuth shuffling
 * relation must have been allocated
 */
void
random_unique_gen(relation_t *rel) 
{
    uint64_t i;

    for (i = 0; i < rel->num_tuples; i++) {
        rel->tuples[i].key = (i+1);
        rel->tuples[i].payload = i;
    }

    /* randomly shuffle elements */
    knuth_shuffle(rel);
}

struct create_arg_t {
    relation_t          rel;
    int64_t             firstkey;
    int64_t             maxid;
    uint64_t            ridstart;
    relation_t *        fullrel;
    volatile void *     locks;
    pthread_barrier_t * barrier;
    int                 gen_mode;   /* 0=唯一键(默认), 1=R 随机重复键, 2=S 全范围重复外键 */
};

typedef struct create_arg_t create_arg_t;

/* [G4] 确定性 per-thread RNG：同一 (seed, ridstart) 每次生成完全相同的排列，
   -x/-y 生效；不再使用 time(NULL)+pthread_self（不可复现）。 */
static void gen_state_init(unsigned short state[3], uint64_t ridstart) {
    uint64_t s = (uint64_t)seedValue * 0x9E3779B97F4A7C15ULL
               + ridstart * 0xBF58476D1CE4E5B9ULL;
    state[0] = (unsigned short)(s & 0xFFFF);
    state[1] = (unsigned short)((s >> 16) & 0xFFFF);
    state[2] = (unsigned short)((s >> 32) & 0xFFFF);
}

/**
 * Create keys in this thread's chunk. gen_mode 0 = unique dense (default),
 * 1 = R random duplicate keys, 2 = S full-range duplicate FK keys.
 */
void *
random_unique_gen_thread(void * args) 
{
    create_arg_t * arg      = (create_arg_t *) args;
    relation_t *   rel      = & arg->rel;
    int64_t        firstkey = arg->firstkey;
    int64_t        maxid    = arg->maxid;
    uint64_t       ridstart = arg->ridstart;
    uint64_t i;

    unsigned short state[3] = {0, 0, 0};
    gen_state_init(state, ridstart);

    if (arg->gen_mode != 0) {
        for (i = 0; i < rel->num_tuples; i++) {
            rel->tuples[i].key     = (int64_t)(nrand48(state) % (uint64_t)maxid) + 1;
            rel->tuples[i].payload = ridstart + i;
        }
    } else {
        for (i = 0; i < rel->num_tuples; i++) {
            rel->tuples[i].key     = firstkey;
            rel->tuples[i].payload = ridstart + i;
            if(firstkey == maxid) firstkey = 0;
            firstkey ++;
        }
    }

    BARRIER_ARRIVE(arg->barrier, i);

    /* [G5] 该线程可能分到 0 个元组：uint64 的 num_tuples-1 会下溢 */
    if (rel->num_tuples == 0) return 0;
    if (arg->gen_mode != 0) return 0;

    /* [G4/G7/G8] 只在本分片内做 Fisher-Yates：结果与线程调度无关、无需锁，
       线程直接写最终关系缓冲 → first-touch 分布与缓存加载路径一致。 */
    for (i = rel->num_tuples - 1; i > 0; i--) {
        int64_t  j = (int64_t)RAND_RANGE48(i, state);
        intkey_t tmp = rel->tuples[i].key;
        rel->tuples[i].key = rel->tuples[j].key;
        rel->tuples[j].key = tmp;
    }

    return 0;
}

/** 
 * Just initialize mem. to 0 for making sure it will be allocated numa-local 
 */
void *
numa_localize_thread(void * args) 
{
    create_arg_t * arg = (create_arg_t *) args;
    relation_t *   rel = & arg->rel;
    uint64_t i;
    
    for (i = 0; i < rel->num_tuples; i++) {
        rel->tuples[i].key = 0;
    }

    return 0;
}


/**
 * Read a 2-column relation from a file, rel is already allocated (preferably
 * NUMA-aware). 
 */
void
read_relation(relation_t * rel, char * filename);

/**
 * Write relation to a file.
 */
void
write_relation(relation_t * rel, char * filename)
{
    FILE * fp = fopen(filename, "w");
    uint64_t i;

    fprintf(fp, "#KEY, VAL\n");

    for (i = 0; i < rel->num_tuples; i++) {
        fprintf(fp, "%d %d\n", rel->tuples[i].key, rel->tuples[i].payload);
    }

    fclose(fp);
}

/**
 * Generate tuple IDs -> random distribution
 * relation must have been allocated
 */
void
random_gen(relation_t *rel, const int64_t maxid) 
{
    uint64_t i;

    for (i = 0; i < rel->num_tuples; i++) {
        rel->tuples[i].key     = RAND_RANGE(maxid);
        rel->tuples[i].payload = i;
    }
}

int 
create_relation_pk(relation_t *relation, int64_t num_tuples) 
{

    check_seed();

    relation->num_tuples = num_tuples;
    relation->tuples = (tuple_t*)MALLOC((relation->num_tuples * sizeof(tuple_t)));
    
    if (!relation->tuples) { 
        perror("out of memory");
        return -1; 
    }
  
    random_unique_gen(relation);

#ifdef PERSIST_RELATIONS
    write_relation(relation, "R.tbl");
#endif

    return 0;
}

int 
parallel_create_relation_ex(relation_t *relation, uint64_t num_tuples, 
                            uint32_t nthreads, uint64_t maxid, int gen_mode) 
{
    int rv;
    uint32_t i;
    uint64_t offset = 0;
    
    check_seed();
    if (nthreads < 1) nthreads = 1;   /* H4 */
    if (num_tuples < 1) num_tuples = 1;

    relation->num_tuples = num_tuples;

    /* [G7] 允许调用方传入已分配的最终缓冲（safe_R/safe_S）：生成线程直接写入，
       first-touch 分布与 -R 缓存加载路径一致，也省掉一次整表 memcpy（G8 峰值）。 */
    if (!relation->tuples) {
        relation->tuples = (tuple_t*) MALLOC((num_tuples * sizeof(tuple_t)));
        if (!relation->tuples) { 
            perror("out of memory");
            return -1; 
        }
    }

    create_arg_t args[nthreads];
    pthread_t tid[nthreads];
    cpu_set_t set;
    pthread_attr_t attr;
    pthread_barrier_t barrier;

    unsigned int pagesize;
    unsigned int npages;
    unsigned int npages_perthr;
    uint64_t ntuples_perthr;
    uint64_t ntuples_lastthr;

    pagesize        = getpagesize();
    npages          = ((num_tuples * sizeof(tuple_t))) / pagesize + 1;
    npages_perthr   = npages / nthreads;
    ntuples_perthr  =  npages_perthr * (pagesize/sizeof(tuple_t));

    if(npages_perthr == 0) 
       ntuples_perthr = num_tuples / nthreads;

    ntuples_lastthr = num_tuples - ntuples_perthr * (nthreads-1);

    pthread_attr_init(&attr);
    pthread_attr_setstacksize(&attr, (size_t)MOSS_GEN_STACK_KB * 1024);   /* [空间优化] */

    rv = pthread_barrier_init(&barrier, NULL, nthreads);
    if(rv != 0){
        printf("[ERROR] Couldn't create the barrier\n");
        exit(EXIT_FAILURE);
    }


    /* [G4/G8] 分片内 shuffle 不需要跨线程锁，也不再分配 num_tuples 字节的锁数组 */

    for( i = 0; i < nthreads; i++ ) {
        int cpu_idx = get_cpu_id(i);
        
        CPU_ZERO(&set);
        CPU_SET(cpu_idx, &set);
        pthread_attr_setaffinity_np(&attr, sizeof(cpu_set_t), &set);

        args[i].firstkey       = (int64_t)(offset % (uint64_t)maxid) + 1;   /* [G6] 避免 offset+1 为 maxid 倍数时写出键 0 */
        args[i].maxid          = maxid;
        args[i].ridstart       = offset;
        args[i].rel.tuples     = relation->tuples + offset;
        args[i].rel.num_tuples = (i == nthreads-1) ? ntuples_lastthr 
                                 : ntuples_perthr;

        args[i].fullrel = relation;
        args[i].locks   = NULL;
        args[i].barrier = &barrier;
        args[i].gen_mode = gen_mode;

        offset += ntuples_perthr;

        rv = pthread_create(&tid[i], &attr, random_unique_gen_thread, 
                            (void*)&args[i]);
        if (rv){
            fprintf(stderr, "[ERROR] pthread_create() return code is %d\n", rv);
            exit(-1);
        }
    }

    for(i = 0; i < nthreads; i++){
        pthread_join(tid[i], NULL);
    }

    /* randomly shuffle elements */
    /* knuth_shuffle(relation); */

    /* clean up */
    pthread_barrier_destroy(&barrier);

#ifdef PERSIST_RELATIONS
    char * const tables[] = {"R.tbl", "S.tbl"};
    static int rs = 0;
    write_relation(relation, tables[(rs++)%2]);
#endif

    return 0;
}

int
parallel_create_relation(relation_t *relation, uint64_t num_tuples,
                         uint32_t nthreads, uint64_t maxid)
{
    return parallel_create_relation_ex(relation, num_tuples, nthreads, maxid, 0);
}


/* ===================== relation disk cache (-R/-S) ===================== */
#define REL_CACHE_MAGIC 0x4D4F535352454C33ULL   /* v3: +gen_mode, deterministic generation */

typedef struct {
    uint64_t magic;
    uint64_t num_tuples;
    int64_t  maxid;
    uint32_t key_bytes;
    uint32_t tuple_bytes;
    uint32_t seed;
    uint32_t reserved;
    uint64_t total_bytes;   /* tuple 数据区字节数（校验截断） */
} rel_cache_hdr_t;

int
relation_cache_match(const char *filename, uint64_t num_tuples, int64_t maxid, uint32_t seed, int gen_mode)
{
    int fd; rel_cache_hdr_t h; ssize_t n; struct stat st;
    if (!filename) return 0;
    if (stat(filename, &st) != 0) return 0;
    fd = open(filename, O_RDONLY);
    if (fd < 0) return 0;
    n = read(fd, &h, sizeof(h));
    close(fd);
    if (n != (ssize_t)sizeof(h)) return 0;
    if (h.magic != REL_CACHE_MAGIC) return 0;
    if (h.num_tuples != num_tuples) return 0;
    if (h.maxid != maxid) return 0;
    if (h.tuple_bytes != (uint32_t)sizeof(tuple_t)) return 0;
    if (h.key_bytes != (uint32_t)sizeof(intkey_t)) return 0;
    if (h.seed != seed) return 0;   /* [G4] 不同 seed 不得复用缓存 */
    if (h.reserved != (uint32_t)gen_mode) return 0;   /* 数据模式不同不得复用缓存 */
    if (h.total_bytes != num_tuples * sizeof(tuple_t)) return 0;
    if ((uint64_t)st.st_size != sizeof(rel_cache_hdr_t) + h.total_bytes) return 0;   /* 截断/半写缓存直接拒绝 */
    return 1;
}

int
parallel_save_relation(relation_t *rel, uint64_t maxid, uint32_t seed, int gen_mode, const char *filename)
{
    int fd; rel_cache_hdr_t h; size_t left; const char *p; off_t off; ssize_t w;
    char tmp[4096];
    if (!filename) return -1;
    /* [G1] 先写临时文件 + fsync + rename：进程被杀/OOM/ENOSPC 时不会留下可被误用的半写缓存 */
    if (snprintf(tmp, sizeof(tmp), "%s.tmp.%ld", filename, (long)getpid()) >= (int)sizeof(tmp)) return -1;
    h.magic = REL_CACHE_MAGIC; h.num_tuples = rel->num_tuples; h.maxid = (int64_t)maxid;
    h.key_bytes = (uint32_t)sizeof(intkey_t); h.tuple_bytes = (uint32_t)sizeof(tuple_t);
    h.seed = seed; h.reserved = (uint32_t)gen_mode;
    h.total_bytes = rel->num_tuples * sizeof(tuple_t);
    fd = open(tmp, O_WRONLY|O_CREAT|O_TRUNC, 0644);
    if (fd < 0) { perror("[cache] open write"); return -1; }
    p = (const char*)&h; left = sizeof(h); off = 0;
    while (left > 0) { w = pwrite(fd, p, left, off); if (w <= 0) { close(fd); unlink(tmp); return -1; } p += w; off += w; left -= w; }
    p = (const char*)rel->tuples; left = (size_t)rel->num_tuples * sizeof(tuple_t); off = sizeof(h);
    while (left > 0) { w = pwrite(fd, p, left, off); if (w <= 0) { close(fd); unlink(tmp); return -1; } p += w; off += w; left -= w; }
    if (fsync(fd) != 0) { close(fd); unlink(tmp); return -1; }
    if (close(fd) != 0) { unlink(tmp); return -1; }
    if (rename(tmp, filename) != 0) { unlink(tmp); return -1; }
    return 0;
}

typedef struct { tuple_t *dst; uint64_t ntuples; off_t file_off; int fd; volatile int ok; } rel_cache_load_arg_t;

void *
rel_cache_load_thread(void *a)
{
    rel_cache_load_arg_t *arg = (rel_cache_load_arg_t*)a;
    size_t left = (size_t)arg->ntuples * sizeof(tuple_t);
    char *p = (char*)arg->dst; off_t off = arg->file_off;
    while (left > 0) {
        ssize_t r = pread(arg->fd, p, left, off);
        if (r <= 0) { arg->ok = 0; break; }   /* [G1] 短读必须失败，不得静默接受部分数据 */
        p += r; off += r; left -= r;
    }
    return 0;
}

int
parallel_load_relation_into(relation_t *rel, uint64_t num_tuples, uint32_t nthreads, uint64_t maxid, uint32_t seed, int gen_mode, const char *filename)
{
    int fd, rv; uint32_t i; uint64_t offset = 0; int load_ok = 1;
    unsigned int pagesize, npages, npages_perthr;
    uint64_t ntuples_perthr, ntuples_lastthr;
    rel_cache_load_arg_t args[4096];
    pthread_t tid[4096];
    cpu_set_t set; pthread_attr_t attr; rel_cache_hdr_t h;
    if (!filename || !rel || !rel->tuples) return -1;
    if (!relation_cache_match(filename, num_tuples, (int64_t)maxid, seed, gen_mode)) return -1;
    if (nthreads < 1) nthreads = 1;
    if (nthreads > 4096) nthreads = 4096;
    fd = open(filename, O_RDONLY);
    if (fd < 0) return -1;
    if (read(fd, &h, sizeof(h)) != (ssize_t)sizeof(h)) { close(fd); return -1; }
    pagesize = getpagesize();
    npages = (unsigned int)((num_tuples * sizeof(tuple_t)) / pagesize + 1);
    npages_perthr = npages / nthreads;
    ntuples_perthr = (uint64_t)npages_perthr * (pagesize / sizeof(tuple_t));
    if (npages_perthr == 0) ntuples_perthr = num_tuples / nthreads;
    ntuples_lastthr = num_tuples - ntuples_perthr * (nthreads - 1);
    pthread_attr_init(&attr);
    pthread_attr_setstacksize(&attr, (size_t)MOSS_GEN_STACK_KB * 1024);   /* [空间优化] */
    for (i = 0; i < nthreads; i++) {
        int cpu_idx = get_cpu_id(i);
        CPU_ZERO(&set); CPU_SET(cpu_idx, &set);
        pthread_attr_setaffinity_np(&attr, sizeof(cpu_set_t), &set);
        args[i].dst = rel->tuples + offset;
        args[i].ntuples = (i == nthreads-1) ? ntuples_lastthr : ntuples_perthr;
        args[i].file_off = (off_t)sizeof(rel_cache_hdr_t) + (off_t)(offset * sizeof(tuple_t));
        args[i].fd = fd;
        args[i].ok = 1;
        offset += ntuples_perthr;
        rv = pthread_create(&tid[i], &attr, rel_cache_load_thread, (void*)&args[i]);
        if (rv) { close(fd); return -1; }
    }
    for (i = 0; i < nthreads; i++) { pthread_join(tid[i], NULL); if (!args[i].ok) load_ok = 0; }
    close(fd);
    if (!load_ok) return -1;
    rel->num_tuples = num_tuples;
    return 0;
}

int 
load_relation(relation_t * relation, char * filename, uint64_t num_tuples)
{
    relation->num_tuples = num_tuples;

    /* we need aligned allocation of items */
    relation->tuples = (tuple_t*) MALLOC((num_tuples * sizeof(tuple_t)));

    if (!relation->tuples) { 
        perror("out of memory");
        return -1; 
    }

    /* load from the given input file */
    read_relation(relation, filename);

    return 0;    
}

int 
numa_localize(tuple_t * relation, int64_t num_tuples, uint32_t nthreads) 
{
    uint32_t i, rv;
    uint64_t offset = 0;

    /* we need aligned allocation of items */
    create_arg_t args[nthreads];
    pthread_t tid[nthreads];
    cpu_set_t set;
    pthread_attr_t attr;

    unsigned int pagesize;
    unsigned int npages;
    unsigned int npages_perthr;
    uint64_t ntuples_perthr;
    uint64_t ntuples_lastthr;

    if (nthreads < 1) nthreads = 1;   /* H4 */
    if (num_tuples < 1) num_tuples = 1;
    if (nthreads < 1) nthreads = 1;   /* H4 */
    if (num_tuples < 1) num_tuples = 1;
    pagesize        = getpagesize();
    npages          = ((num_tuples * sizeof(tuple_t))) / pagesize + 1;
    npages_perthr   = npages / nthreads;
    ntuples_perthr  = npages_perthr * (pagesize/sizeof(tuple_t));
    ntuples_lastthr = num_tuples - ntuples_perthr * (nthreads-1);

    pthread_attr_init(&attr);
    pthread_attr_setstacksize(&attr, (size_t)MOSS_GEN_STACK_KB * 1024);   /* [空间优化] */

    for( i = 0; i < nthreads; i++ ) {
        int cpu_idx = get_cpu_id(i);
        
        CPU_ZERO(&set);
        CPU_SET(cpu_idx, &set);
        pthread_attr_setaffinity_np(&attr, sizeof(cpu_set_t), &set);

        args[i].firstkey       = offset + 1;
        args[i].rel.tuples     = relation + offset;
        args[i].rel.num_tuples = (i == nthreads-1) ? ntuples_lastthr 
                                 : ntuples_perthr;
        offset += ntuples_perthr;

        rv = pthread_create(&tid[i], &attr, numa_localize_thread, 
                            (void*)&args[i]);
        if (rv){
            fprintf(stderr, "[ERROR] pthread_create() return code is %d\n", rv);
            exit(-1);
        }
    }

    for(i = 0; i < nthreads; i++){
        pthread_join(tid[i], NULL);
    }

    return 0;
}


int 
create_relation_fk(relation_t *relation, int64_t num_tuples, const int64_t maxid)
{
    int32_t i, iters;
    int64_t remainder;
    relation_t tmp;

    check_seed();

    relation->num_tuples = num_tuples;
    relation->tuples = (tuple_t*)MALLOC((relation->num_tuples * sizeof(tuple_t)));
      
    if (!relation->tuples) { 
        perror("out of memory");
        return -1; 
    }
  
    /* alternative generation method */
    iters = num_tuples / maxid;
    for(i = 0; i < iters; i++){
        tmp.num_tuples = maxid;
        tmp.tuples = relation->tuples + maxid * i;
        random_unique_gen(&tmp);
    }

    /* if num_tuples is not an exact multiple of maxid */
    remainder = num_tuples % maxid;
    if(remainder > 0) {
        tmp.num_tuples = remainder;
        tmp.tuples = relation->tuples + maxid * iters;
        random_unique_gen(&tmp);
    }

#ifdef PERSIST_RELATIONS
    write_relation(relation, "S.tbl");
#endif

    return 0;
}

/** 
 * Create a foreign-key relation using the given primary-key relation and
 * foreign-key relation size. Keys in pkrel is randomly distributed in the full
 * integer range.
 * 
 * @param fkrel [output] foreign-key relation
 * @param pkrel [input] primary-key relation
 * @param num_tuples 
 * 
 * @return 
 */
int 
create_relation_fk_from_pk(relation_t *fkrel, relation_t *pkrel,
                           int64_t num_tuples) 
{
    int rv, i, iters;
    int64_t remainder;

    rv = posix_memalign((void**)&fkrel->tuples, CACHE_LINE_SIZE, 
                        (num_tuples * sizeof(tuple_t)) + RELATION_PADDING);

    if (rv && !fkrel->tuples) { 
        perror("[ERROR] Out of memory");
        return -1; 
    }

    fkrel->num_tuples = num_tuples;

    /* alternative generation method */
    iters = num_tuples / pkrel->num_tuples;
    for(i = 0; i < iters; i++){
        memcpy(fkrel->tuples + i * pkrel->num_tuples, pkrel->tuples, 
               (pkrel->num_tuples * sizeof(tuple_t)));
    }

    /* if num_tuples is not an exact multiple of pkrel->num_tuples */
    remainder = num_tuples % pkrel->num_tuples;
    if(remainder > 0) {
        memcpy(fkrel->tuples + i * pkrel->num_tuples, pkrel->tuples, 
               (remainder * sizeof(tuple_t)));
    }

    knuth_shuffle(fkrel);

    return 0;
}

int create_relation_nonunique(relation_t *relation, int64_t num_tuples,
                              const int64_t maxid) 
{
    check_seed();

    relation->num_tuples = num_tuples;
    relation->tuples = (tuple_t*)MALLOC((relation->num_tuples * sizeof(tuple_t)));
    
    if (!relation->tuples) { 
        perror("out of memory");
        return -1; 
    }

    random_gen(relation, maxid);

    return 0;
}

double 
zipf_ggl(double * seed) 
{
    double t, d2=0.2147483647e10;
    t = *seed;
    t = fmod(0.16807e5*t, d2);
    *seed = t;
    return (t-1.0e0)/(d2-1.0e0);
}

int 
create_relation_zipf(relation_t * relation, int64_t num_tuples,
                     const int64_t maxid, const double zipf_param) 
{
    check_seed();

    relation->num_tuples = num_tuples;
    relation->tuples = (tuple_t*) MALLOC((relation->num_tuples * sizeof(tuple_t)));

    if (!relation->tuples) { 
        perror("out of memory");
        return -1; 
    }

    gen_zipf(num_tuples, maxid, zipf_param, &relation->tuples);

    return 0;
}

void 
delete_relation(relation_t * rel) 
{
    /* clean up */
    FREE(rel->tuples, (rel->num_tuples * sizeof(tuple_t)));
}

void
read_relation(relation_t * rel, char * filename){

    FILE * fp = fopen(filename, "r");

    /* skip the header line */
    char c;
    do{
        c = fgetc(fp);
    } while (c != '\n');

    /* search for a whitespace for "key payload" format */
    int fmtspace = 0;
    int fmtcomma = 0;
    do{
        c = fgetc(fp);
        if(c == ' '){
            fmtspace = 1;
            break;
        }
        if(c == ','){
            fmtcomma = 1;
            break;
        }
    } while (c != '\n');

    /* rewind back to the beginning and start parsing again */
    rewind(fp);
    /* skip the header line */
    do{
        c = fgetc(fp);
    } while (c != '\n');

    uint64_t ntuples = rel->num_tuples;
    intkey_t key;
    value_t payload = 0;
    int warn = 1;
    for(uint64_t i = 0; i < ntuples; i++){
        if(fmtspace){
            if (fscanf(fp, "%d %d", &key, &payload) != 2) { fprintf(stderr, "[FATAL] Corrupted data file (Space format).\n"); exit(EXIT_FAILURE); }
        }
        else if(fmtcomma){
            if (fscanf(fp, "%d,%d", &key, &payload) != 2) { fprintf(stderr, "[FATAL] Corrupted data file (Comma format).\n"); exit(EXIT_FAILURE); }
        }
        else {
            if (fscanf(fp, "%d", &key) != 1) { fprintf(stderr, "[FATAL] Corrupted data file (Single key).\n"); exit(EXIT_FAILURE); }
        }

        if(warn && key < 0){
            warn = 0;
            printf("[WARN ] key=%d, payload=%d\n", key, payload);
        }
        rel->tuples[i].key = key;
        rel->tuples[i].payload = payload;
    }

    fclose(fp);

}
