/**
 * @file    no_partitioning_join.c
 * @author  Cagri Balkesen <cagri.balkesen@inf.ethz.ch>
 * @date    Sun Feb  5 20:16:58 2012
 * @version $Id: no_partitioning_join.c 4419 2013-10-21 16:24:35Z bcagri $
 * 
 * @brief  The implementation of NPO, No Partitioning Optimized join algortihm.
 * 
 * (c) 2012, ETH Zurich, Systems Group
 * 
 */

#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif
#include <sched.h>              /* CPU_ZERO, CPU_SET */
#include <pthread.h>            /* pthread_* */
#include <string.h>             /* memset */
#include <stdio.h>              /* printf */
#include <stdlib.h>             /* memalign */
#include <sys/time.h>           /* gettimeofday */

#include "no_partitioning_join.h"
#include "npj_params.h"         /* constant parameters */
#include "common/tuple_types.h"          /* bucket_t, hashtable_t, bucket_buffer_t */
#include "rdtsc.h"              /* startTimer, stopTimer */
#include "lock.h"               /* lock, unlock */
#include "common/cpu_mapping.h"        /* get_cpu_id */
#ifdef PERF_COUNTERS
#include "perf_counters.h"      /* PCM_x */
#endif

#include "barrier.h"            /* pthread_barrier_* */
#include "affinity.h"           /* pthread_attr_setaffinity_np */
#include "common/generator.h"          /* numa_localize() */

#ifdef JOIN_RESULT_MATERIALIZE
#include "tuple_buffer.h"       /* for materialization */
#endif

#ifndef BARRIER_ARRIVE
/** barrier wait macro */
#define BARRIER_ARRIVE(B,RV)                            \
    RV = pthread_barrier_wait(B);                       \
    if(RV !=0 && RV != PTHREAD_BARRIER_SERIAL_THREAD){  \
        printf("Couldn't wait on barrier\n");           \
        exit(EXIT_FAILURE);                             \
    }
#endif

#ifndef NEXT_POW_2
/** 
 *  compute the next number, greater than or equal to 32-bit unsigned v.
 *  taken from "bit twiddling hacks":
 *  http://graphics.stanford.edu/~seander/bithacks.html
 */
#define NEXT_POW_2(V)                           \
    do {                                        \
        V--;                                    \
        V |= V >> 1;                            \
        V |= V >> 2;                            \
        V |= V >> 4;                            \
        V |= V >> 8;                            \
        V |= V >> 16;                           \
        V++;                                    \
    } while(0)
#endif

#ifndef HASH
#define HASH(X, MASK, SKIP) (((X) & MASK) >> SKIP)
#endif

/** Debug msg logging method */
#ifdef DEBUG
#define DEBUGMSG(COND, MSG, ...)                                    \
    if(COND) { fprintf(stdout, "[DEBUG] "MSG, ## __VA_ARGS__); }
#else
#define DEBUGMSG(COND, MSG, ...) 
#endif

/** An experimental feature to allocate input relations numa-local */
extern int numalocalize;  /* defined in generator.c */
extern int nthreads;      /* defined in generator.c */
extern int g_prefetch_s_nta;   /* S-side non-temporal prefetch (CLI -P) */
extern int g_prefetch_s_dist;

/**
 * \ingroup NPO arguments to the threads
 */
typedef struct arg_t arg_t;

struct arg_t {
    int32_t             tid;
    hashtable_t *       ht;
    relation_t          relR;
    relation_t          relS;
    pthread_barrier_t * barrier;
    int64_t             num_results;

    /* results of the thread */
    threadresult_t * threadresult;

    /* bytes used by this thread's overflow bucket buffers */
    uint64_t overflow_bytes;

#ifndef NO_TIMING
    /* stats about the thread */
    uint64_t timer1, timer2, timer3;
    struct timeval start, end;
#endif
} ;

/** Returns the total bytes used by a linked list of bucket buffers. */
static uint64_t
bucket_buffer_bytes(bucket_buffer_t * buf)
{
    uint64_t total = 0;
    while(buf) {
        total += (uint64_t) buf->count * sizeof(bucket_t);
        buf = buf->next;
    }
    return total;
}

/** 
 * @defgroup OverflowBuckets Buffer management for overflowing buckets.
 * Simple buffer management for overflow-buckets organized as a 
 * linked-list of bucket_buffer_t.
 * @{
 */

/** 
 * Initializes a new bucket_buffer_t for later use in allocating 
 * buckets when overflow occurs.
 * 
 * @param ppbuf [in,out] bucket buffer to be initialized
 */
void 
init_bucket_buffer(bucket_buffer_t ** ppbuf)
{
    bucket_buffer_t * overflowbuf;
    overflowbuf = (bucket_buffer_t*) moss_aligned_alloc(sizeof(bucket_buffer_t));
    overflowbuf->count = 0;
    overflowbuf->next  = NULL;

    *ppbuf = overflowbuf;
}

/** 
 * Returns a new bucket_t from the given bucket_buffer_t.
 * If the bucket_buffer_t does not have enough space, then allocates
 * a new bucket_buffer_t and adds to the list.
 *
 * @param result [out] the new bucket
 * @param buf [in,out] the pointer to the bucket_buffer_t pointer
 */
static inline void 
get_new_bucket(bucket_t ** result, bucket_buffer_t ** buf)
{
    if((*buf)->count < OVERFLOW_BUF_SIZE) {
        *result = (*buf)->buf + (*buf)->count;
        (*buf)->count ++;
    }
    else {
        /* need to allocate new buffer */
        bucket_buffer_t * new_buf = (bucket_buffer_t*) 
                                    moss_aligned_alloc(sizeof(bucket_buffer_t));
        new_buf->count = 1;
        new_buf->next  = *buf;
        *buf    = new_buf;
        *result = new_buf->buf;
    }
}

/** De-allocates all the bucket_buffer_t */
void
free_bucket_buffer(bucket_buffer_t * buf)
{
    do {
        bucket_buffer_t * tmp = buf->next;
        free(buf);
        buf = tmp;
    } while(buf);
}

/** @} */


/** 
 * @defgroup NPO The No Partitioning Optimized Join Implementation
 * @{
 */

/** 
 * Allocates a hashtable of NUM_BUCKETS and inits everything to 0. 
 * 
 * @param ht pointer to a hashtable_t pointer
 */
/* [P1] 并行清零：|R|=2^30 时哈希表 12 GiB，单线程 memset 0.4-1.3 s 且落在 Join Total 计时内。
   用至多 256 个绑核线程分块清零，同时把页面 first-touch 分散到各 NUMA 节点。 */
typedef struct { unsigned char *p; size_t n; } npo_zero_arg_t;

static void * npo_zero_thread(void *a) {
    npo_zero_arg_t * z = (npo_zero_arg_t *)a;
    memset(z->p, 0, z->n);
    return 0;
}

static void npo_zero_parallel(void *p, size_t bytes, int nthreads) {
    if (!p || bytes == 0) return;
    if (nthreads > 256) nthreads = 256;
    if (nthreads <= 1 || bytes < (size_t)(4 << 20)) { memset(p, 0, bytes); return; }
    npo_zero_arg_t args[256];
    pthread_t tid[256];
    pthread_attr_t attr; cpu_set_t set;
    size_t chunk = ((bytes / (size_t)nthreads) + 63) & ~(size_t)63;
    int created = 0;
    pthread_attr_init(&attr);
    for (int i = 0; i < nthreads; i++) {
        size_t off = (size_t)i * chunk;
        if (off >= bytes) break;
        args[created].p = (unsigned char *)p + off;
        args[created].n = (off + chunk <= bytes) ? chunk : (bytes - off);
        CPU_ZERO(&set); CPU_SET(get_cpu_id(i), &set);
        pthread_attr_setaffinity_np(&attr, sizeof(cpu_set_t), &set);
        if (pthread_create(&tid[created], &attr, npo_zero_thread, &args[created]) != 0) {
            memset(args[created].p, 0, args[created].n);
        } else created++;
    }
    for (int i = 0; i < created; i++) pthread_join(tid[i], NULL);
    pthread_attr_destroy(&attr);
}

void
allocate_hashtable(hashtable_t ** ppht, uint32_t nbuckets, int nthreads)
{
    hashtable_t * ht;

    ht              = (hashtable_t*)moss_aligned_alloc(sizeof(hashtable_t));
    ht->num_buckets = nbuckets;
    if (ht->num_buckets < 1) ht->num_buckets = 1;  /* guard NEXT_POW_2(0) */
    NEXT_POW_2((ht->num_buckets));

    /* allocate hashtable buckets cache line aligned */
    if (posix_memalign((void**)&ht->buckets, CACHE_LINE_SIZE,
                       ht->num_buckets * sizeof(bucket_t))){
        perror("Aligned allocation failed!\n");
        exit(EXIT_FAILURE);
    }
    /* [THP-COVERAGE] 12.9 GiB 桶数组此前未被 madvise，--thp 形同虚设 */
    moss_madv_hugepage(ht->buckets, (size_t)ht->num_buckets * sizeof(bucket_t));

    /* [P3/P6] 不再调用 numa_localize：并行清零本身已把首页分散到各节点，
       且旧实现在 SN 子进程里用全局 nthreads(768) 会在 192 CPU 上 4x 超订。
       这样 NPO 的 baseline 与 --basic-numa 在“哈希表放置”上语义一致，
       不再出现“basic-numa 凭空快 2x”的假象。 */
    npo_zero_parallel(ht->buckets, (size_t)ht->num_buckets * sizeof(bucket_t), nthreads);
    ht->skip_bits = 0; /* the default for modulo hash */
    ht->hash_mask = (ht->num_buckets - 1) << ht->skip_bits;
    *ppht = ht;
}

/** 
 * Releases memory allocated for the hashtable.
 * 
 * @param ht pointer to hashtable
 */
void 
destroy_hashtable(hashtable_t * ht)
{
    free(ht->buckets);
    free(ht);
}

/* Single-threaded build allocates overflow buckets with calloc(); free the chains. */
void
destroy_hashtable_st(hashtable_t * ht)
{
    int32_t i;
    for(i = 0; i < ht->num_buckets; i++) {
        bucket_t * b = ht->buckets[i].next;
        while(b) { bucket_t * nxt = b->next; free(b); b = nxt; }
    }
    free(ht->buckets);
    free(ht);
}

/** 
 * Single-thread hashtable build method, ht is pre-allocated.
 * 
 * @param ht hastable to be built
 * @param rel the build relation
 */
void 
build_hashtable_st(hashtable_t *ht, relation_t *rel)
{
    uint32_t i;
    const uint32_t hashmask = ht->hash_mask;
    const uint32_t skipbits = ht->skip_bits;

    for(i=0; i < rel->num_tuples; i++){
        tuple_t * dest;
        bucket_t * curr, * nxt;
        int32_t idx = HASH(rel->tuples[i].key, hashmask, skipbits);

        /* copy the tuple to appropriate hash bucket */
        /* if full, follow nxt pointer to find correct place */
        curr = ht->buckets + idx;
        nxt  = curr->next;

        if(curr->count == BUCKET_SIZE) {
            if(!nxt || nxt->count == BUCKET_SIZE) {
                bucket_t * b;
                b = (bucket_t*) calloc(1, sizeof(bucket_t));
                curr->next = b;
                b->next = nxt;
                b->count = 1;
                dest = b->tuples;
            }
            else {
                dest = nxt->tuples + nxt->count;
                nxt->count ++;
            }
        }
        else {
            dest = curr->tuples + curr->count;
            curr->count ++;
        }
        *dest = rel->tuples[i];
    }
}

/** 
 * Probes the hashtable for the given outer relation, returns num results. 
 * This probing method is used for both single and multi-threaded version.
 * 
 * @param ht hashtable to be probed
 * @param rel the probing outer relation
 * @param output chained tuple buffer to write join results, i.e. rid pairs.
 * 
 * @return number of matching tuples
 */
int64_t 
probe_hashtable(hashtable_t *ht, relation_t *rel, void * output)
{
    uint32_t i, j;
    int64_t matches;

    const uint32_t hashmask = ht->hash_mask;
    const uint32_t skipbits = ht->skip_bits;
#ifdef PREFETCH_NPJ    
    size_t prefetch_index = PREFETCH_DISTANCE;
#endif
    
    matches = 0;

#ifdef JOIN_RESULT_MATERIALIZE
    chainedtuplebuffer_t * chainedbuf = (chainedtuplebuffer_t *) output;
#endif

    for (i = 0; i < rel->num_tuples; i++)
    {
#ifdef PREFETCH_NPJ        
        if (prefetch_index < rel->num_tuples) {
			intkey_t idx_prefetch = HASH(rel->tuples[prefetch_index++].key,
                                         hashmask, skipbits);
			__builtin_prefetch(ht->buckets + idx_prefetch, 0, 1);
			/* [PF-D1] 48B bucket 只覆盖了首行；next/tuples[3] 可能落在第二行 */
			__builtin_prefetch((const char *)(ht->buckets + idx_prefetch) + 32, 0, 1);
        }
#endif
        
        if (g_prefetch_s_nta && i + g_prefetch_s_dist < rel->num_tuples)
            __builtin_prefetch(&rel->tuples[i + g_prefetch_s_dist], 0, 0);  /* locality 0 = NTA streaming S */

        intkey_t idx = HASH(rel->tuples[i].key, hashmask, skipbits);
        bucket_t * b = ht->buckets+idx;

        do {
            for(j = 0; j < b->count; j++) {
                if(rel->tuples[i].key == b->tuples[j].key){
                    matches ++;

 #ifdef JOIN_RESULT_MATERIALIZE
                    /* copy to the result buffer */
                    tuple_t * joinres = cb_next_writepos(chainedbuf);
                    joinres->key      = b->tuples[j].payload;   /* R-rid */
                    joinres->payload  = rel->tuples[i].payload; /* S-rid */
#endif
                   
                }
            }

            b = b->next;/* follow overflow pointer */
        } while(b);
    }

    return matches;
}

/** print out the execution time statistics of the join */
static void 
print_timing(uint64_t total, uint64_t build, uint64_t part,
            uint64_t numtuples, int64_t result,
            struct timeval * start, struct timeval * end)
{
    double diff_usec = (((*end).tv_sec*1000000L + (*end).tv_usec)
                        - ((*start).tv_sec*1000000L+(*start).tv_usec));
    double cyclestuple = total;
    cyclestuple /= numtuples;
    fprintf(stdout, "RUNTIME TOTAL, BUILD, PART (cycles): \n");
    fprintf(stdout, "%llu \t %llu \t %llu ", 
            total, build, part);
    fprintf(stdout, "\n");
    fprintf(stdout, "MY-TOTAL-TIME-USECS: %.4lf \n", diff_usec);
    fprintf(stdout, "TOTAL-TIME-USECS, TOTAL-TUPLES, CYCLES-PER-TUPLE: \n");
    fprintf(stdout, "%.4lf \t %llu \t ", diff_usec, result);
    fflush(stdout);
    fprintf(stdout, "%.4lf ", cyclestuple);
    fflush(stderr);
    fprintf(stdout, "\n");

}

/** \copydoc NPO_st */
result_t *
NPO_st(relation_t *relR, relation_t *relS, int nthreads)
{
    hashtable_t * ht;
    int64_t result = 0;
    result_t * joinresult;

#ifndef NO_TIMING
    struct timeval start, end;
    uint64_t timer1, timer2, timer3;
    gettimeofday(&start, NULL);   /* [P1] 函数入口计时：含建表分配+清零，与 main Join Total 同口径 */
    startTimer(&timer1);
#endif
    uint32_t nbuckets = (uint32_t)(relR->num_tuples / BUCKET_SIZE);
    if (nbuckets < 1) nbuckets = 1;   /* H2: |R| < BUCKET_SIZE would give 0 buckets */
    allocate_hashtable(&ht, nbuckets, 1);   /* NPO_st 是单线程算法：串行清零保持页面本地，避免跨节点 */

    joinresult = (result_t *) moss_aligned_alloc(sizeof(result_t));
    joinresult->resultlist = NULL;   /* L3: avoid UB pointer arithmetic */
#ifdef JOIN_RESULT_MATERIALIZE
    joinresult->resultlist = (threadresult_t *) moss_aligned_alloc(sizeof(threadresult_t));
#endif

#ifndef NO_TIMING
    startTimer(&timer2); 
    timer3 = 0; /* no partitioning */
#endif

    build_hashtable_st(ht, relR);

#ifndef NO_TIMING
    stopTimer(&timer2); /* for build */
#endif

#ifdef JOIN_RESULT_MATERIALIZE
    chainedtuplebuffer_t * chainedbuf = chainedtuplebuffer_init();
#else
    void * chainedbuf = NULL;
#endif

    result = probe_hashtable(ht, relS, chainedbuf);

#ifdef JOIN_RESULT_MATERIALIZE
    threadresult_t * thrres = &(joinresult->resultlist[0]);/* single-thread */
    thrres->nresults = result;
    thrres->threadid = 0;
    thrres->results  = (void *) chainedbuf;
#endif

#ifndef NO_TIMING
    stopTimer(&timer1); /* over all */
#endif
    uint64_t st_ht_bytes = (unsigned long long) ht->num_buckets * sizeof(bucket_t);
    destroy_hashtable_st(ht);   /* [P1] free/munmap 也计入内部总时间，与 main Join Total 同口径 */
#ifndef NO_TIMING
    gettimeofday(&end, NULL);
    print_timing(timer1, timer2, timer3, relS->num_tuples, result, &start, &end);
#endif

    /* report the R-side hash table size (main bucket array only;
       single-threaded build allocates overflow buckets individually) */
    fprintf(stdout, "NPO-HASH-TABLE-BYTES: %llu \n", (unsigned long long) st_ht_bytes);
    fflush(stdout);

    joinresult->totalresults = result;
    joinresult->nthreads     = 1;

    return joinresult;
}

/** 
 * Multi-thread hashtable build method, ht is pre-allocated.
 * Writes to buckets are synchronized via latches.
 *
 * @param ht hastable to be built
 * @param rel the build relation
 * @param overflowbuf pre-allocated chunk of buckets for overflow use.
 */
void 
build_hashtable_mt(hashtable_t *ht, relation_t *rel, 
                   bucket_buffer_t ** overflowbuf)
{
    uint32_t i;
    const uint32_t hashmask = ht->hash_mask;
    const uint32_t skipbits = ht->skip_bits;

#ifdef PREFETCH_NPJ
    size_t prefetch_index = PREFETCH_DISTANCE;
#endif
    
    for(i=0; i < rel->num_tuples; i++){
        tuple_t * dest;
        bucket_t * curr, * nxt;

#ifdef PREFETCH_NPJ
        if (prefetch_index < rel->num_tuples) {
            intkey_t idx_prefetch = HASH(rel->tuples[prefetch_index++].key,
                                         hashmask, skipbits);
			__builtin_prefetch(ht->buckets + idx_prefetch, 1, 1);
			__builtin_prefetch((char *)(ht->buckets + idx_prefetch) + 32, 1, 1);   /* [PF-D1] 第二行 */
        }
#endif
        
        int32_t idx = HASH(rel->tuples[i].key, hashmask, skipbits);
        /* copy the tuple to appropriate hash bucket */
        /* if full, follow nxt pointer to find correct place */
        curr = ht->buckets+idx;
        lock(&curr->latch);
        nxt = curr->next;

        if(curr->count == BUCKET_SIZE) {
            if(!nxt || nxt->count == BUCKET_SIZE) {
                bucket_t * b;
                /* b = (bucket_t*) calloc(1, sizeof(bucket_t)); */
                /* instead of calloc() everytime, we pre-allocate */
                get_new_bucket(&b, overflowbuf);
                curr->next = b;
                b->next    = nxt;
                b->count   = 1;
                dest       = b->tuples;
            }
            else {
                dest = nxt->tuples + nxt->count;
                nxt->count ++;
            }
        }
        else {
            dest = curr->tuples + curr->count;
            curr->count ++;
        }

        *dest = rel->tuples[i];
        unlock(&curr->latch);
    }

}

/** 
 * Just a wrapper to call the build and probe for each thread.
 * 
 * @param param the parameters of the thread, i.e. tid, ht, reln, ...
 * 
 * @return 
 */
void * 
npo_thread(void * param)
{
    int rv;
    arg_t * args = (arg_t*) param;

    /* allocate overflow buffer for each thread */
    bucket_buffer_t * overflowbuf;
    init_bucket_buffer(&overflowbuf);

#ifdef PERF_COUNTERS
    if(args->tid == 0){
        PCM_initPerformanceMonitor(NULL, NULL);
        PCM_start();
    }
#endif
    
    /* wait at a barrier until each thread starts and start timer */
    BARRIER_ARRIVE(args->barrier, rv);

#ifndef NO_TIMING
    /* the first thread checkpoints the start time */
    if(args->tid == 0){
        gettimeofday(&args->start, NULL);
        startTimer(&args->timer1);
        startTimer(&args->timer2); 
        args->timer3 = 0; /* no partitionig phase */
    }
#endif

    /* insert tuples from the assigned part of relR to the ht */
    build_hashtable_mt(args->ht, &args->relR, &overflowbuf);

    /* wait at a barrier until each thread completes build phase */
    BARRIER_ARRIVE(args->barrier, rv);

#ifdef PERF_COUNTERS
    if(args->tid == 0){
      PCM_stop();
      PCM_log("========== Build phase profiling results ==========\n");
      PCM_printResults();
      PCM_start();
    }
    /* Just to make sure we get consistent performance numbers */
    BARRIER_ARRIVE(args->barrier, rv);
#endif


#ifndef NO_TIMING
    /* build phase finished, thread-0 checkpoints the time */
    if(args->tid == 0){
        stopTimer(&args->timer2); 
    }
#endif

#ifdef JOIN_RESULT_MATERIALIZE
    chainedtuplebuffer_t * chainedbuf = chainedtuplebuffer_init();
#else
    void * chainedbuf = NULL;
#endif

    /* probe for matching tuples from the assigned part of relS */
    args->num_results = probe_hashtable(args->ht, &args->relS, chainedbuf);

#ifdef JOIN_RESULT_MATERIALIZE
    args->threadresult->nresults = args->num_results;
    args->threadresult->threadid = args->tid;
    args->threadresult->results  = (void *) chainedbuf;
#endif

#ifndef NO_TIMING
    /* for a reliable timing we have to wait until all finishes */
    BARRIER_ARRIVE(args->barrier, rv);

    /* probe phase finished, thread-0 checkpoints the time */
    if(args->tid == 0){
      stopTimer(&args->timer1); 
      gettimeofday(&args->end, NULL);
    }
#endif

#ifdef PERF_COUNTERS
    if(args->tid == 0) {
        PCM_stop();
        PCM_log("========== Probe phase profiling results ==========\n");
        PCM_printResults();
        PCM_log("===================================================\n");
        PCM_cleanup();
    }
    /* Just to make sure we get consistent performance numbers */
    BARRIER_ARRIVE(args->barrier, rv);
#endif

    /* clean-up the overflow buffers */
    args->overflow_bytes = bucket_buffer_bytes(overflowbuf);
    free_bucket_buffer(overflowbuf);

    return 0;
}

/** \copydoc NPO */
result_t *
NPO(relation_t *relR, relation_t *relS, int nthreads)
{
    hashtable_t * ht;
    int64_t result = 0;
    uint64_t numR, numS, numRthr, numSthr; /* total and per thread num (M3: 64-bit) */
    int i, rv;
    cpu_set_t set;
    arg_t args[nthreads];
    pthread_t tid[nthreads];
    pthread_attr_t attr;
    pthread_barrier_t barrier;

#ifndef NO_TIMING
    struct timeval t_entry, t_done;
    gettimeofday(&t_entry, NULL);   /* [P1] 函数入口：内部 MY-TOTAL 与 main Join Total 同口径 */
#endif
    result_t * joinresult = 0;
    joinresult = (result_t *) moss_aligned_alloc(sizeof(result_t));
    joinresult->resultlist = NULL;   /* L3: avoid UB pointer arithmetic */

#ifdef JOIN_RESULT_MATERIALIZE
    joinresult->resultlist = (threadresult_t *) moss_aligned_alloc(sizeof(threadresult_t)
                                                       * nthreads);
#endif

    uint32_t nbuckets = (uint32_t)(relR->num_tuples / BUCKET_SIZE);
    if (nbuckets < 1) nbuckets = 1;   /* H2: |R| < BUCKET_SIZE would give 0 buckets */
    allocate_hashtable(&ht, nbuckets, nthreads);

    uint64_t ht_bytes = (uint64_t) ht->num_buckets * sizeof(bucket_t);

    numR = relR->num_tuples;
    numS = relS->num_tuples;
    numRthr = numR / nthreads;
    numSthr = numS / nthreads;
    
    rv = pthread_barrier_init(&barrier, NULL, nthreads);
    if(rv != 0){
        printf("Couldn't create the barrier\n");
        exit(EXIT_FAILURE);
    }

    pthread_attr_init(&attr);
    pthread_attr_setstacksize(&attr, (size_t)2 * 1024 * 1024);   /* [空间优化] 默认 8MB x 768 = 6 GiB 虚拟空间 */
    for(i = 0; i < nthreads; i++){
        int cpu_idx = get_cpu_id(i);

        DEBUGMSG(1, "Assigning thread-%d to CPU-%d\n", i, cpu_idx);

        CPU_ZERO(&set);
        CPU_SET(cpu_idx, &set);
        pthread_attr_setaffinity_np(&attr, sizeof(cpu_set_t), &set);

        args[i].tid = i;
        args[i].ht = ht;
        args[i].barrier = &barrier;

        /* assing part of the relR for next thread */
        args[i].relR.num_tuples = (i == (nthreads-1)) ? numR : numRthr;
        args[i].relR.tuples = relR->tuples + numRthr * i;
        numR -= numRthr;

        /* assing part of the relS for next thread */
        args[i].relS.num_tuples = (i == (nthreads-1)) ? numS : numSthr;
        args[i].relS.tuples = relS->tuples + numSthr * i;
        numS -= numSthr;

        args[i].threadresult = &(joinresult->resultlist[i]);

        rv = pthread_create(&tid[i], &attr, npo_thread, (void*)&args[i]);
        if (rv){
            printf("ERROR; return code from pthread_create() is %d\n", rv);
            exit(-1);
        }

    }

    for(i = 0; i < nthreads; i++){
        pthread_join(tid[i], NULL);
        /* sum up results */
        result += args[i].num_results;
    }
    joinresult->totalresults = result;
    joinresult->nthreads     = nthreads;

    uint64_t overflow_total = 0;
    for(i = 0; i < nthreads; i++)
        overflow_total += args[i].overflow_bytes;
    destroy_hashtable(ht);   /* [P1] free/munmap 也计入内部总时间，与 main Join Total 同口径 */
#ifndef NO_TIMING
    gettimeofday(&t_done, NULL);
    args[0].start = t_entry;   /* 覆盖为函数级窗口（含建表分配+清零+释放） */
    args[0].end   = t_done;
#endif

    /* report the R-side hash table size: main bucket array + overflow
       buckets allocated by all threads */
    fprintf(stdout, "NPO-HASH-TABLE-BYTES: %llu \n",
            (unsigned long long)(ht_bytes + overflow_total));
    fflush(stdout);

#ifndef NO_TIMING
    /* now print the timing results: */
    print_timing(args[0].timer1, args[0].timer2, args[0].timer3,
                relS->num_tuples, result,
                &args[0].start, &args[0].end);
#endif

    return joinresult;
}

/** @}*/
