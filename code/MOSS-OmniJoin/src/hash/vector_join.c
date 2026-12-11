/**
 * @file    vector_join.c
 * @brief   Vector Join (VJ) implementations: VJ-1B, VJ-2B, VJ-4B, PRVJ-1B.
 *
 * Principle:
 *   The build relation R is generated with unique keys in [0, maxid) where
 *   maxid = |R|.  A "vector" is a direct-index lookup table over this key
 *   domain: slot k holds the existence mark of key k, and each slot takes
 *   VLEN bytes (1/2/4).  Total vector size = maxid * VLEN + 4096 (aligned).
 *
 *   Build:   for each tuple t of R:  vec[t.key] = 1
 *   Probe:   for each tuple t of S:  match += (vec[t.key] != 0)
 *
 *   Both phases are parallelized over nthreads by splitting the relations.
 *   PRVJ-1B additionally splits the key domain into radix buckets so that
 *   each bucket owns a contiguous sub-vector (better cache locality).
 *
 * (c) 2026, MEMDB cold-start benchmark environment.
 * [SOFTWARE PREFETCHING OPTIMIZED]
 */

#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif
#include <pthread.h>            
#include <stdio.h>              
#include <stdlib.h>             
#include <string.h>             
#include <sys/time.h>           

#include "vector_join.h"
#include "npj_params.h"         /* PREFETCH_NPJ, PREFETCH_DISTANCE 宏控制共享 */
#include "rdtsc.h"              
#include "common/cpu_mapping.h"        
#include "affinity.h"           
#include "barrier.h"            

#ifndef BARRIER_ARRIVE
#define BARRIER_ARRIVE(B,RV)                            \
    RV = pthread_barrier_wait(B);                       \
    if(RV !=0 && RV != PTHREAD_BARRIER_SERIAL_THREAD){  \
        printf("Couldn't wait on barrier\n");           \
        exit(EXIT_FAILURE);                             \
    }
#endif

extern int g_prefetch_s_nta;
extern int g_prefetch_s_dist;

#ifndef PRVJ_RADIX_BITS
#define PRVJ_RADIX_BITS 8
#endif

#define VJ_PADDING_BYTES 4096

/* ============================================================================
 * [空间优化] 三个开关，默认开启；用 -DXXX=0 可回退做 A/B 对比
 *
 * PRVJ_SLOT_ONLY   : PRVJ 分区数组只存"桶内低位槽位"(int32) 而非完整 tuple_t
 *                    (8 B -> 4 B/tuple)。依据向量连接的语义：
 *                      build 只做 vec[slot]=1，probe 只做 vec[slot] 判位，
 *                      **payload 和高位 key 都不需要**；低位槽位在分区时一次算好，
 *                      probe 阶段完全不再访问原始 key。
 * PRVJ_COVER_INT32 : subsz 只需覆盖 int32 键上界(2^31-1)，不必覆盖 2^32。
 *                    原实现在键域 2^30 时会白分配 2 倍向量（4 GiB -> 2 GiB）。
 * VJ_THREAD_STACK_KB: VJ/PRVJ 工作线程栈大小。默认 8 MB x 768 线程 = 6 GiB 虚拟空间，
 *                    而这两个 kernel 没有大栈变量 -> 1 MB 可省约 5.25 GiB VmPeak。
 * ========================================================================== */
#ifndef PRVJ_SLOT_ONLY
#define PRVJ_SLOT_ONLY 1
#endif
#ifndef PRVJ_COVER_INT32
#define PRVJ_COVER_INT32 1
#endif
#ifndef VJ_THREAD_STACK_KB
#define VJ_THREAD_STACK_KB 1024
#endif

typedef struct vj_arg_t vj_arg_t;

struct vj_arg_t {
    int32_t      tid;
    uint8_t    * vec;            
    uint64_t     maxid;          
    int          vlen;           
    relation_t   relR;           
    relation_t   relS;           
    pthread_barrier_t * barrier;
    int64_t      num_results;
    uint64_t     timer1, timer2; 
    struct timeval start, end;
    int          use_buckets;
    int          shift;
    uint64_t     subsz;
    uint64_t     nbuckets;
};

static inline void
slice_relation(const relation_t * rel, uint64_t offset, uint64_t count,
               relation_t * out)
{
    out->tuples     = rel->tuples + offset;
    out->num_tuples = count;
}

#define VJ_KEY_RANGE(maxid) ((maxid) + 1)

static inline void
vj_mark(void * vec, int vlen, int64_t key, uint64_t maxid)
{
    if(key < 0 || (uint64_t)key > maxid) return;
    switch(vlen) {
        case 1: ((uint8_t *) vec)[key] = 1; break;
        case 2: ((uint16_t *) vec)[key] = 1; break;
        default: ((uint32_t *) vec)[key] = 1; break;
    }
}

static inline int
vj_probe(const void * vec, int vlen, int64_t key, uint64_t maxid)
{
    if(key < 0 || (uint64_t)key > maxid) return 0;
    switch(vlen) {
        case 1: return ((const uint8_t *) vec)[key] != 0;
        case 2: return ((const uint16_t *) vec)[key] != 0;
        default: return ((const uint32_t *) vec)[key] != 0;
    }
}

static inline void
prvj_mark(uint8_t * vec, int64_t key, uint64_t maxid, int shift, uint64_t subsz)
{
    if(key < 0 || (uint64_t)key > maxid) return;
    uint64_t bucket = (uint64_t)key >> shift;
    uint64_t off    = (uint64_t)key & (subsz - 1);
    vec[bucket * subsz + off] = 1;
}

static inline int
prvj_probe(const uint8_t * vec, int64_t key, uint64_t maxid,
           int shift, uint64_t subsz)
{
    if(key < 0 || (uint64_t)key > maxid) return 0;
    uint64_t bucket = (uint64_t)key >> shift;
    uint64_t off    = (uint64_t)key & (subsz - 1);
    return vec[bucket * subsz + off] != 0;
}

/* ============================================================================
 * [KERNEL DEFENSE] 内存安全软预取寻址定位器
 * 根据 vlen 或 radix bucket 策略，精准计算出未来将被访问的 Cache Line 物理地址
 * ============================================================================ */
static inline void *
vj_prefetch_addr(const void * vec, int vlen, int64_t key)
{
    switch(vlen) {
        case 1: return (void *)((const uint8_t *) vec + key);
        case 2: return (void *)((const uint16_t *) vec + key);
        default: return (void *)((const uint32_t *) vec + key);
    }
}

static inline void *
prvj_prefetch_addr(const uint8_t * vec, int64_t key, int shift, uint64_t subsz)
{
    uint64_t bucket = (uint64_t)key >> shift;
    uint64_t off    = (uint64_t)key & (subsz - 1);
    return (void *)(vec + bucket * subsz + off);
}
/* ============================================================================ */

static void *
vj_thread(void * param)
{
    vj_arg_t * args = (vj_arg_t *) param;
    int rv;
    uint64_t i;

    BARRIER_ARRIVE(args->barrier, rv);

    if(args->tid == 0) {
        gettimeofday(&args->start, NULL);
        startTimer(&args->timer1);
        startTimer(&args->timer2);
    }

    /* ---- Build Phase ---- */
#ifdef PREFETCH_NPJ
    /* [PF-D2] 距离按 cache line 计：VJ 每 key 占 vlen 字节；PRVJ 每 key 1 字节 */
    size_t prefetch_index_R = (size_t)PREFETCH_DISTANCE * CACHE_LINE_SIZE
                            / (size_t)(args->use_buckets ? 1 : (args->vlen > 0 ? args->vlen : 1));
    if (prefetch_index_R < 1) prefetch_index_R = 1;
#endif

    if(args->use_buckets) {
        for(i = 0; i < args->relR.num_tuples; i++) {
#ifdef PREFETCH_NPJ
            if (prefetch_index_R < args->relR.num_tuples) {
                int64_t p_key = args->relR.tuples[prefetch_index_R++].key;
                if (p_key >= 0 && (uint64_t)p_key <= args->maxid) {
                    /* 参数: 1 (Write intent), 1 (Low temporal locality) */
                    __builtin_prefetch(prvj_prefetch_addr(args->vec, p_key, args->shift, args->subsz), 1, 1);
                }
            }
#endif
            prvj_mark(args->vec, args->relR.tuples[i].key,
                      args->maxid, args->shift, args->subsz);
        }
    } else {
        for(i = 0; i < args->relR.num_tuples; i++) {
#ifdef PREFETCH_NPJ
            if (prefetch_index_R < args->relR.num_tuples) {
                int64_t p_key = args->relR.tuples[prefetch_index_R++].key;
                if (p_key >= 0 && (uint64_t)p_key <= args->maxid) {
                    __builtin_prefetch(vj_prefetch_addr(args->vec, args->vlen, p_key), 1, 1);
                }
            }
#endif
            vj_mark(args->vec, args->vlen, args->relR.tuples[i].key, args->maxid);
        }
    }

    BARRIER_ARRIVE(args->barrier, rv);

    if(args->tid == 0)
        stopTimer(&args->timer2);   

    /* ---- Probe Phase ---- */
    int64_t matches = 0;
#ifdef PREFETCH_NPJ
    size_t prefetch_index_S = (size_t)PREFETCH_DISTANCE * CACHE_LINE_SIZE
                            / (size_t)(args->use_buckets ? 1 : (args->vlen > 0 ? args->vlen : 1));
    if (prefetch_index_S < 1) prefetch_index_S = 1;
#endif

    if(args->use_buckets) {
        for(i = 0; i < args->relS.num_tuples; i++) {
#ifdef PREFETCH_NPJ
            if (prefetch_index_S < args->relS.num_tuples) {
                int64_t p_key = args->relS.tuples[prefetch_index_S++].key;
                if (p_key >= 0 && (uint64_t)p_key <= args->maxid) {
                    /* 参数: 0 (Read intent), 1 (Low temporal locality) */
                    __builtin_prefetch(prvj_prefetch_addr(args->vec, p_key, args->shift, args->subsz), 0, 1);
                }
            }
#endif
            if (g_prefetch_s_nta && i + g_prefetch_s_dist < args->relS.num_tuples)
                __builtin_prefetch(&args->relS.tuples[i + g_prefetch_s_dist], 0, 0);
            matches += prvj_probe(args->vec, args->relS.tuples[i].key,
                                  args->maxid, args->shift, args->subsz);
        }
    } else {
        for(i = 0; i < args->relS.num_tuples; i++) {
#ifdef PREFETCH_NPJ
            if (prefetch_index_S < args->relS.num_tuples) {
                int64_t p_key = args->relS.tuples[prefetch_index_S++].key;
                if (p_key >= 0 && (uint64_t)p_key <= args->maxid) {
                    __builtin_prefetch(vj_prefetch_addr(args->vec, args->vlen, p_key), 0, 1);
                }
            }
#endif
            if (g_prefetch_s_nta && i + g_prefetch_s_dist < args->relS.num_tuples)
                __builtin_prefetch(&args->relS.tuples[i + g_prefetch_s_dist], 0, 0);
            matches += vj_probe(args->vec, args->vlen,
                                args->relS.tuples[i].key, args->maxid);
        }
    }
    
    args->num_results = matches;

    BARRIER_ARRIVE(args->barrier, rv);
    if(args->tid == 0) {
        stopTimer(&args->timer1);
        gettimeofday(&args->end, NULL);
    }

    return 0;
}

static void
print_vj_timing(uint64_t total, uint64_t build, uint64_t numtuples,
                int64_t result, struct timeval * start, struct timeval * end)
{
    double diff_usec = (((*end).tv_sec*1000000L + (*end).tv_usec)
                        - ((*start).tv_sec*1000000L+(*start).tv_usec));
    double cyclestuple = (numtuples > 0) ? ((double)total / numtuples) : 0.0;

    fprintf(stdout, "RUNTIME TOTAL, BUILD, PART (cycles): \n");
    fprintf(stdout, "%llu \t %llu \t 0 \n", total, build);
    fprintf(stdout, "MY-TOTAL-TIME-USECS: %.4lf \n", diff_usec);
    fprintf(stdout, "TOTAL-TIME-USECS, TOTAL-TUPLES, CYCLES-PER-TUPLE: \n");
    fprintf(stdout, "%.4lf \t %llu \t ", diff_usec, result);
    fflush(stdout);
    fprintf(stdout, "%.4lf \n", cyclestuple);
    fflush(stdout);
}

static result_t *
vj_join_run(relation_t * relR, relation_t * relS, int nthreads, int vlen)
{
    uint64_t maxid = relR->num_tuples;
    int use_buckets = (vlen == 0);
    int slot = use_buckets ? 1 : vlen;
    uint64_t vec_bytes   = maxid * slot + VJ_PADDING_BYTES;
    uint64_t alloc_bytes = vec_bytes;

    pthread_t tid[nthreads];
    pthread_attr_t attr;
    pthread_barrier_t barrier;
    cpu_set_t set;
    vj_arg_t args[nthreads];
    int i, rv;

    int shift = 0;
    uint64_t subsz = 1;
    if(use_buckets) {
        uint64_t nbuckets = 1 << PRVJ_RADIX_BITS;
        uint64_t dom = 1;
        while((dom * nbuckets) < VJ_KEY_RANGE(maxid)) { dom <<= 1; shift++; }
        subsz = dom;
        alloc_bytes = nbuckets * subsz * slot + VJ_PADDING_BYTES;
    } else {
        alloc_bytes = VJ_KEY_RANGE(maxid) * slot + VJ_PADDING_BYTES;
    }

    uint8_t * vec = (uint8_t *) calloc(alloc_bytes, 1);
    if(!vec) {
        perror("vector_join: calloc failed");
        exit(EXIT_FAILURE);
    }
    moss_madv_hugepage(vec, alloc_bytes);   /* [THP-COVERAGE] VJ/PRVJ 向量 */

    rv = pthread_barrier_init(&barrier, NULL, nthreads);
    if(rv != 0) {
        printf("Couldn't create the barrier\n");
        exit(EXIT_FAILURE);
    }

    pthread_attr_init(&attr);
    pthread_attr_setstacksize(&attr, (size_t)VJ_THREAD_STACK_KB * 1024);   /* [空间优化] 默认 1 MB */
    uint64_t numRthr = relR->num_tuples / nthreads;
    uint64_t numSthr = relS->num_tuples / nthreads;

    for(i = 0; i < nthreads; i++) {
        int cpu_idx = get_cpu_id(i);

        CPU_ZERO(&set);
        CPU_SET(cpu_idx, &set);
        pthread_attr_setaffinity_np(&attr, sizeof(cpu_set_t), &set);

        args[i].tid        = i;
        args[i].vec        = vec;
        args[i].maxid      = maxid;
        args[i].vlen       = slot;
        args[i].barrier    = &barrier;
        args[i].use_buckets= use_buckets;
        args[i].shift      = shift;
        args[i].subsz      = subsz;
        args[i].nbuckets   = 1 << PRVJ_RADIX_BITS;

        uint64_t r_off = (uint64_t) i * numRthr;
        uint64_t r_cnt = (i == nthreads-1) ? (relR->num_tuples - r_off)
                                           : numRthr;
        slice_relation(relR, r_off, r_cnt, &args[i].relR);

        uint64_t s_off = (uint64_t) i * numSthr;
        uint64_t s_cnt = (i == nthreads-1) ? (relS->num_tuples - s_off)
                                           : numSthr;
        slice_relation(relS, s_off, s_cnt, &args[i].relS);

        rv = pthread_create(&tid[i], &attr, vj_thread, (void *) &args[i]);
        if(rv) {
            printf("ERROR; return code from pthread_create() is %d\n", rv);
            exit(-1);
        }
    }

    int64_t result = 0;
    for(i = 0; i < nthreads; i++) {
        pthread_join(tid[i], NULL);
        result += args[i].num_results;
    }

    print_vj_timing(args[0].timer1, args[0].timer2, relS->num_tuples,
                    result, &args[0].start, &args[0].end);

    fprintf(stdout, "VJ-VECTOR-SIZE-BYTES: %llu \n", vec_bytes);
    fflush(stdout);

    result_t * joinresult = (result_t *) moss_aligned_alloc(sizeof(result_t));
    joinresult->totalresults = result;
    joinresult->nthreads     = nthreads;
    joinresult->resultlist   = NULL;

    free(vec);
    pthread_barrier_destroy(&barrier);

    return joinresult;
}

/* ============================================================================
 * PRVJ-1B: TRUE Partitioned Radix Vector Join
 *
 *  1) radix-partition R and S into nbuckets by the high bits of the key
 *     (parallel histogram -> exclusive per-thread offsets -> scatter, no atomics)
 *  2) assign buckets round-robin to threads; each thread owns a PRIVATE
 *     sub-vector of subsz bytes and processes its buckets independently
 *     (clear -> mark bucket-R -> probe bucket-S), so there is NO per-bucket
 *     barrier and the working set per pass is only subsz (cache friendly).
 * ==========================================================================*/
#ifndef PRVJ_PART_BITS
#define PRVJ_PART_BITS 12
#endif

typedef struct {
    int          tid, nthreads;
    relation_t   inR, inS;          /* per-thread slices used for partitioning */
#if PRVJ_SLOT_ONLY
    int32_t *    dstR, * dstS;      /* partitioned output: 仅桶内低位槽位 */
#else
    tuple_t *    dstR, * dstS;      /* partitioned output: 完整 tuple */
#endif
    uint64_t *   hist2dR, * hist2dS;/* [nthreads][nbuckets] raw per-thread counts */
    uint64_t *   off2dR, * off2dS;  /* [nthreads][nbuckets] exclusive thread offsets */
    uint64_t *   startR, * startS;  /* [nbuckets+1] bucket start offsets */
    uint64_t *   curR, * curS;      /* [nbuckets] per-thread scatter cursors */
    uint32_t     shift, nbuckets;
    uint8_t *    vec;               /* PRIVATE sub-vector, subsz bytes */
    uint64_t     subsz;
    pthread_barrier_t * barrier;
    int64_t      matches;
} vjp_arg_t;

static void * vjp_thread(void * param) {
    vjp_arg_t * a = (vjp_arg_t *) param;
    int rv;
    const uint32_t nb = a->nbuckets;
    const uint32_t shift = a->shift;
    uint64_t * hR = &a->hist2dR[(size_t)a->tid * nb];
    uint64_t * hS = &a->hist2dS[(size_t)a->tid * nb];

    /* Phase A: per-thread histograms */
    for (uint64_t i = 0; i < a->inR.num_tuples; i++) hR[((uint32_t)a->inR.tuples[i].key) >> shift]++;
    for (uint64_t i = 0; i < a->inS.num_tuples; i++) hS[((uint32_t)a->inS.tuples[i].key) >> shift]++;
    __sync_synchronize();
    BARRIER_ARRIVE(a->barrier, rv);
    __sync_synchronize();

    /* Phase B: thread 0 computes bucket starts + exclusive per-thread offsets */
    if (a->tid == 0) {
        uint64_t accR = 0, accS = 0;
        for (uint32_t b = 0; b < nb; b++) {
            uint64_t preR = 0, preS = 0;
            for (int t = 0; t < a->nthreads; t++) {
                size_t idx = (size_t)t * nb + b;
                uint64_t vR = a->hist2dR[idx], vS = a->hist2dS[idx];
                a->off2dR[idx] = preR; a->off2dS[idx] = preS;
                preR += vR; preS += vS;
            }
            a->startR[b] = accR; a->startS[b] = accS;
            accR += preR; accS += preS;
        }
        a->startR[nb] = accR; a->startS[nb] = accS;
    }
    __sync_synchronize();
    BARRIER_ARRIVE(a->barrier, rv);
    __sync_synchronize();

    /* Phase C: scatter into partitioned arrays */
    uint64_t * oR = &a->off2dR[(size_t)a->tid * nb];
    uint64_t * oS = &a->off2dS[(size_t)a->tid * nb];
    for (uint32_t b = 0; b < nb; b++) { a->curR[b] = a->startR[b] + oR[b]; a->curS[b] = a->startS[b] + oS[b]; }
#if PRVJ_SLOT_ONLY
    /* 只写"桶内低位槽位" = key & (sub-1)，probe 时不再需要 key / payload */
    const uint64_t sub_mask = a->subsz - 1;
    for (uint64_t i = 0; i < a->inR.num_tuples; i++) {
        uint32_t b = ((uint32_t)a->inR.tuples[i].key) >> shift;   /* uint: avoids sign-extend OOB */
        a->dstR[a->curR[b]++] = (int32_t)(((uint32_t)a->inR.tuples[i].key) & sub_mask);
    }
    for (uint64_t i = 0; i < a->inS.num_tuples; i++) {
        uint32_t b = ((uint32_t)a->inS.tuples[i].key) >> shift;
        a->dstS[a->curS[b]++] = (int32_t)(((uint32_t)a->inS.tuples[i].key) & sub_mask);
    }
#else
    for (uint64_t i = 0; i < a->inR.num_tuples; i++) {
        uint32_t b = ((uint32_t)a->inR.tuples[i].key) >> shift;   /* uint: avoids sign-extend OOB */
        a->dstR[a->curR[b]++] = a->inR.tuples[i];
    }
    for (uint64_t i = 0; i < a->inS.num_tuples; i++) {
        uint32_t b = ((uint32_t)a->inS.tuples[i].key) >> shift;
        a->dstS[a->curS[b]++] = a->inS.tuples[i];
    }
#endif
    BARRIER_ARRIVE(a->barrier, rv);   /* all scatter complete before any bucket is read */

    /* Phase D: independent per-bucket build + probe with a private sub-vector */
    uint8_t * vec = a->vec;
    const uint64_t sub = a->subsz;
    int64_t matches = 0;
    for (uint32_t b = (uint32_t)a->tid; b < nb; b += (uint32_t)a->nthreads) {
        uint64_t r0 = a->startR[b], r1 = a->startR[b+1];
        uint64_t s0 = a->startS[b], s1 = a->startS[b+1];
        for (uint64_t k = 0; k < sub; k++) vec[k] = 0;
#if PRVJ_SLOT_ONLY
        for (uint64_t i = r0; i < r1; i++) vec[(uint64_t)a->dstR[i]] = 1;
        for (uint64_t i = s0; i < s1; i++) {
            if (g_prefetch_s_nta && i + g_prefetch_s_dist < s1)
                __builtin_prefetch(&a->dstS[i + g_prefetch_s_dist], 0, 0);
            matches += vec[(uint64_t)a->dstS[i]];
        }
#else
        for (uint64_t i = r0; i < r1; i++) {
            uint64_t off = (uint64_t)a->dstR[i].key & (sub - 1);
            vec[off] = 1;
        }
        for (uint64_t i = s0; i < s1; i++) {
            if (g_prefetch_s_nta && i + g_prefetch_s_dist < s1)
                __builtin_prefetch(&a->dstS[i + g_prefetch_s_dist], 0, 0);
            uint64_t off = (uint64_t)a->dstS[i].key & (sub - 1);
            matches += vec[off];
        }
#endif
    }
    a->matches = matches;
    return 0;
}

static result_t * vj_partitioned_run(relation_t * relR, relation_t * relS, int nthreads) {
    if (nthreads < 1) nthreads = 1;
    const uint64_t maxid = relR->num_tuples;
    const uint32_t nbuckets = 1u << PRVJ_PART_BITS;
    if ((uint32_t)nthreads > nbuckets) nthreads = (int)nbuckets;

    uint64_t subsz = 1; uint32_t shift = 0;
    while (subsz * (uint64_t)nbuckets < (maxid + 1)) { subsz <<= 1; shift++; }
#if PRVJ_COVER_INT32
    if (subsz * (uint64_t)nbuckets < 0x80000000ULL) { subsz <<= 1; shift++; }   /* 只覆盖 int32 上界 2^31-1 */
#else
    if (subsz * (uint64_t)nbuckets < 0x100000000ULL) { subsz <<= 1; shift++; }   /* cover full 32-bit key pattern */
#endif

    result_t * joinresult = (result_t *) moss_aligned_alloc(sizeof(result_t));
    joinresult->resultlist = NULL;
    if (relR->num_tuples == 0 || relS->num_tuples == 0) {
        joinresult->totalresults = 0; joinresult->nthreads = nthreads; return joinresult;
    }

#if PRVJ_SLOT_ONLY
    int32_t * dstR = (int32_t *) malloc((size_t)relR->num_tuples * sizeof(int32_t) + 64);
    int32_t * dstS = (int32_t *) malloc((size_t)relS->num_tuples * sizeof(int32_t) + 64);
#else
    tuple_t * dstR = (tuple_t *) malloc((size_t)relR->num_tuples * sizeof(tuple_t) + 64);
    tuple_t * dstS = (tuple_t *) malloc((size_t)relS->num_tuples * sizeof(tuple_t) + 64);
#endif
    uint64_t * hist2dR = (uint64_t *) calloc((size_t)nthreads * nbuckets, sizeof(uint64_t));
    uint64_t * hist2dS = (uint64_t *) calloc((size_t)nthreads * nbuckets, sizeof(uint64_t));
    uint64_t * off2dR  = (uint64_t *) calloc((size_t)nthreads * nbuckets, sizeof(uint64_t));
    uint64_t * off2dS  = (uint64_t *) calloc((size_t)nthreads * nbuckets, sizeof(uint64_t));
    uint64_t * startR  = (uint64_t *) calloc(nbuckets + 1, sizeof(uint64_t));
    uint64_t * startS  = (uint64_t *) calloc(nbuckets + 1, sizeof(uint64_t));
    uint64_t * curAll  = (uint64_t *) calloc((size_t)nthreads * nbuckets * 2, sizeof(uint64_t));
    uint8_t *  vecAll  = (uint8_t *)  malloc((size_t)nthreads * subsz + 64);
    if (!dstR || !dstS || !hist2dR || !hist2dS || !off2dR || !off2dS || !startR || !startS || !curAll || !vecAll) {
        fprintf(stderr, "[FATAL] vj_partitioned_run: out of memory\n"); exit(EXIT_FAILURE);
    }
    /* [THP-COVERAGE] PRVJ 的 dst 数组是数 GiB 级缓冲 */
    moss_madv_hugepage(dstR, (size_t)relR->num_tuples * sizeof(*dstR) + 64);
    moss_madv_hugepage(dstS, (size_t)relS->num_tuples * sizeof(*dstS) + 64);
    moss_madv_hugepage(vecAll, (size_t)nthreads * subsz + 64);

    vjp_arg_t * args = (vjp_arg_t *) malloc(nthreads * sizeof(vjp_arg_t));
    pthread_t * tid  = (pthread_t *) malloc(nthreads * sizeof(pthread_t));
    pthread_attr_t attr; pthread_attr_init(&attr);
    pthread_attr_setstacksize(&attr, (size_t)VJ_THREAD_STACK_KB * 1024);   /* [空间优化] 默认 1 MB */
    pthread_barrier_t barrier;
    if (pthread_barrier_init(&barrier, NULL, nthreads) != 0) { printf("Couldn't create the barrier\n"); exit(EXIT_FAILURE); }

    uint64_t nr = relR->num_tuples / (uint64_t)nthreads;
    uint64_t ns = relS->num_tuples / (uint64_t)nthreads;
    for (int i = 0; i < nthreads; i++) {
        uint64_t r_off = (uint64_t)i * nr, s_off = (uint64_t)i * ns;
        uint64_t r_cnt = (i == nthreads-1) ? (relR->num_tuples - r_off) : nr;
        uint64_t s_cnt = (i == nthreads-1) ? (relS->num_tuples - s_off) : ns;
        slice_relation(relR, r_off, r_cnt, &args[i].inR);
        slice_relation(relS, s_off, s_cnt, &args[i].inS);
        args[i].tid = i; args[i].nthreads = nthreads;
        args[i].dstR = dstR; args[i].dstS = dstS;
        args[i].hist2dR = hist2dR; args[i].hist2dS = hist2dS;
        args[i].off2dR = off2dR; args[i].off2dS = off2dS;
        args[i].startR = startR; args[i].startS = startS;
        args[i].curR = curAll + (size_t)i * nbuckets;
        args[i].curS = curAll + (size_t)(nthreads + i) * nbuckets;
        args[i].shift = shift; args[i].nbuckets = nbuckets;
        args[i].vec = vecAll + (size_t)i * subsz;
        args[i].subsz = subsz;
        args[i].barrier = &barrier; args[i].matches = 0;
        cpu_set_t set; CPU_ZERO(&set); CPU_SET(get_cpu_id(i), &set);
        pthread_attr_setaffinity_np(&attr, sizeof(cpu_set_t), &set);
        if (pthread_create(&tid[i], &attr, vjp_thread, &args[i])) { printf("ERROR; pthread_create\n"); exit(-1); }
    }
    int64_t result = 0;
    for (int i = 0; i < nthreads; i++) { pthread_join(tid[i], NULL); result += args[i].matches; }

    fprintf(stdout, "PRVJ-PARTITION buckets=%u subsz=%llu shift=%u threads=%d slot_only=%d vec_MB=%.1f"
                    " part_MB=%.1f (slot_only=1 时分区数组 4 B/tuple，否则 8 B/tuple)\n",
            nbuckets, (unsigned long long)subsz, shift, nthreads, PRVJ_SLOT_ONLY,
            (double)((uint64_t)nbuckets * subsz) / 1048576.0,
            (double)((size_t)relR->num_tuples + relS->num_tuples) *
                    (PRVJ_SLOT_ONLY ? sizeof(int32_t) : sizeof(tuple_t)) / 1048576.0);
    fflush(stdout);

    free(vecAll); free(curAll); free(startR); free(startS);
    free(hist2dR); free(hist2dS); free(off2dR); free(off2dS); free(dstR); free(dstS);
    free(args); free(tid); pthread_barrier_destroy(&barrier);

    joinresult->totalresults = result;
    joinresult->nthreads = nthreads;
    return joinresult;
}

result_t * VJ_1B(relation_t * relR, relation_t * relS, int nthreads) { return vj_join_run(relR, relS, nthreads, 1); }
result_t * VJ_2B(relation_t * relR, relation_t * relS, int nthreads) { return vj_join_run(relR, relS, nthreads, 2); }
result_t * VJ_4B(relation_t * relR, relation_t * relS, int nthreads) { return vj_join_run(relR, relS, nthreads, 4); }
result_t * PRVJ_1B(relation_t * relR, relation_t * relS, int nthreads) { return vj_partitioned_run(relR, relS, nthreads); }