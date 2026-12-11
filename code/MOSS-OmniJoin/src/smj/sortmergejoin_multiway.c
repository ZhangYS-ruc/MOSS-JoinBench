/**
 * @file    sortmergejoin_multiway.c
 * @author  Cagri Balkesen <cagri.balkesen@inf.ethz.ch>
 * @date    Sat Dec 15 15:37:54 2012
 * @version $Id $
 *
 * @brief   m-way sort-merge-join algorithm with multi-way merging.
 *
 * (c) 2012-2014, ETH Zurich, Systems Group
 *
 * [Optimized for Extreme Concurrency (768+ threads) & Open-Source Integrity]
 */

#include <stdlib.h> 
#include <math.h>   
#include <string.h>
#include <stdio.h>
#include <sys/time.h>

#include "rdtsc.h"              
#include "barrier.h"            
#include "common/cpu_mapping.h" 

#include "sortmergejoin_multiway.h"
#include "smj/joincommon.h"
#include "smj/partition.h"  
#include "smj/avxsort.h"    
#include "smj/scalarsort.h" 
#include "smj/avx_multiwaymerge.h"         
#include "scalar_multiwaymerge.h"      
#include "merge.h" 

#ifndef CACHE_LINE_SIZE
#define CACHE_LINE_SIZE 64
#endif

#define TUPLESPERCACHELINE (CACHE_LINE_SIZE/sizeof(tuple_t))
#define ALIGN_NUMTUPLES(N) ((N+TUPLESPERCACHELINE-1) & ~(TUPLESPERCACHELINE-1))

#ifndef MWAY_MERGE_BUFFER_SIZE
#define MWAY_MERGE_BUFFER_SIZE (4*1024*1024) 
#endif

static inline void* safe_alloc_aligned(size_t size) {
    if (size == 0) size = 64; 
    void *p = NULL;
    if(posix_memalign(&p, 64, size) != 0) {
        printf("FATAL: Memory allocation failed!\n");
        exit(EXIT_FAILURE);
    }
    moss_madv_hugepage(p, size);   /* [THP-COVERAGE] m-way 排序/合并缓冲 */
    return p;
}

void * sortmergejoin_multiway_thread(void * param);

result_t * sortmergejoin_multiway(relation_t * relR, relation_t * relS, int nthreads) {
    return sortmergejoin_initrun(relR, relS, nthreads, sortmergejoin_multiway_thread);
}

int numa_shuffle_strategy(int my_tid, int i, int nthreads) {
    return (my_tid + i) % nthreads; 
}

void * sortmergejoin_multiway_thread(void * param) {
    arg_t * args   = (arg_t*) param;
    int32_t my_tid = args->my_tid;
    int i, rv;

    relation_t relR, relS, tmpR, tmpS;
    relR.tuples     = args->relR;
    relR.num_tuples = args->numR;
    relS.tuples     = args->relS;
    relS.num_tuples = args->numS;
    
    /* 4MB 护城河缓冲防 AVX 强制刷出越界 */
    uint64_t safe_local_pad = 4 * 1024 * 1024;
    /* [S6] 空分片改用小缓冲，避免空转线程抬 VmPeak */
    tmpR.tuples = safe_alloc_aligned(args->numR ? args->numR * sizeof(tuple_t) + safe_local_pad : 64);
    tmpS.tuples = safe_alloc_aligned(args->numS ? args->numS * sizeof(tuple_t) + safe_local_pad : 64);
    tmpR.num_tuples = args->numR;
    tmpS.num_tuples = args->numS;

    DEBUGMSG(1, "Thread-%d started running ... \n", my_tid);
#ifdef PERF_COUNTERS
    if(my_tid == 0){ PCM_initPerformanceMonitor(NULL, NULL); PCM_start(); }
    BARRIER_ARRIVE(args->barrier, rv);
#endif

    BARRIER_ARRIVE(args->barrier, rv);
    if(my_tid == 0) {
        gettimeofday(&args->start, NULL);
        startTimer(&args->part); startTimer(&args->sort);
        startTimer(&args->mergedelta); startTimer(&args->merge); startTimer(&args->join);
    }

#if 1
    /* VLA 堆逃逸，彻底消灭高并发 Stack Overflow */
    relation_t ** partsR = (relation_t **) malloc(PARTFANOUT * sizeof(relation_t *));
    relation_t ** partsS = (relation_t **) malloc(PARTFANOUT * sizeof(relation_t *));
    relation_t * partsR_mem = (relation_t *) calloc(PARTFANOUT, sizeof(relation_t));
    relation_t * partsS_mem = (relation_t *) calloc(PARTFANOUT, sizeof(relation_t));

    for(i = 0; i < PARTFANOUT; i++) {
        partsR[i] = &partsR_mem[i];
        partsS[i] = &partsS_mem[i];
    }

    /* [CRITICAL BUG FIX]: Exact global relation size calculation. 
     * Bypasses the local chunk remainder discrepancy that causes 
     * divergent partitioning bitshifts across threads. */
    arg_t * all_args = args - my_tid;
    uint64_t global_numR = 0;
    for(int k = 0; k < args->nthreads; k++) global_numR += all_args[k].numR;
    double log2_val = log2((double)global_numR);
    int bitshift = ceil(log2_val);
    if(args->nthreads == 1) bitshift = bitshift - NRADIXBITS + 1;
    else                    bitshift = bitshift - NRADIXBITS - 2;
    if (bitshift < 0) bitshift = 0;

    partition_relation_optimized(partsR, &relR, &tmpR, NRADIXBITS, bitshift);
    partition_relation_optimized(partsS, &relS, &tmpS, NRADIXBITS, bitshift);
#else
    relation_t ** partsR = NULL;
    relation_t ** partsS = NULL;
    partition_relations(&partsR, &partsS, &relR, &relS, &tmpR, &tmpS);
#endif

#ifdef PERF_COUNTERS
    BARRIER_ARRIVE(args->barrier, rv);
    if(my_tid == 0) { PCM_stop(); PCM_log("========= 1) Profiling results of Partitioning Phase =========\n"); PCM_printResults(); }
#endif

    BARRIER_ARRIVE(args->barrier, rv);
    if(my_tid == 0) stopTimer(&args->part);

#ifdef PERF_COUNTERS
    if(my_tid == 0) PCM_start();
    BARRIER_ARRIVE(args->barrier, rv);
#endif

    args->threadrelchunks[my_tid] = (relationpair_t *) safe_alloc_aligned(PARTFANOUT * sizeof(relationpair_t));

    /* Safe Sorted 隔离区，防 cbak 原有指针原地写回越界 */
    uint64_t max_padded_R = args->numR + PARTFANOUT * TUPLESPERCACHELINE + 1024;
    uint64_t max_padded_S = args->numS + PARTFANOUT * TUPLESPERCACHELINE + 1024;
    tuple_t * safe_sorted_R = (tuple_t *) safe_alloc_aligned(args->numR ? max_padded_R * sizeof(tuple_t) : 64);
    tuple_t * safe_sorted_S = (tuple_t *) safe_alloc_aligned(args->numS ? max_padded_S * sizeof(tuple_t) : 64);

    uint64_t ntuples_per_part;
    uint64_t offset = 0;
    for(i = 0; i < PARTFANOUT; i++) {
        tuple_t * inptr  = (partsR[i]->tuples);
        tuple_t * outptr = (safe_sorted_R + offset);
        ntuples_per_part = partsR[i]->num_tuples;

        /* [LOGIC FIX] 零长度精准截断，防止 AVX 引擎野指针越界 */
        if (ntuples_per_part > 0) {
            if(scalarsortflag) scalarsort_tuples(&inptr, &outptr, ntuples_per_part);
            else               avxsort_tuples(&inptr, &outptr, ntuples_per_part);
        }
        args->threadrelchunks[my_tid][i].R.tuples     = outptr;
        args->threadrelchunks[my_tid][i].R.num_tuples = ntuples_per_part;
        offset += ALIGN_NUMTUPLES(ntuples_per_part);
    }

    offset = 0;
    for(i = 0; i < PARTFANOUT; i++) {
        tuple_t * inptr  = (partsS[i]->tuples);
        tuple_t * outptr = (safe_sorted_S + offset);
        ntuples_per_part = partsS[i]->num_tuples;

        if (ntuples_per_part > 0) {
            if(scalarsortflag) scalarsort_tuples(&inptr, &outptr, ntuples_per_part);
            else               avxsort_tuples(&inptr, &outptr, ntuples_per_part);
        }
        args->threadrelchunks[my_tid][i].S.tuples = outptr;
        args->threadrelchunks[my_tid][i].S.num_tuples = ntuples_per_part;
        offset += ALIGN_NUMTUPLES(ntuples_per_part);
    }

    /* 删除了原版导致段错误的 sharedmergebuffer 伪共享初始化代码 */

#ifdef PERF_COUNTERS
    BARRIER_ARRIVE(args->barrier, rv);
    if(my_tid == 0) { PCM_stop(); PCM_log("========= 2) Profiling results of Sorting Phase =========\n"); PCM_printResults(); }
#endif

    BARRIER_ARRIVE(args->barrier, rv);
    if(my_tid == 0) stopTimer(&args->sort);

#ifdef PERF_COUNTERS
    if(my_tid == 0) PCM_start();
    BARRIER_ARRIVE(args->barrier, rv);
#endif

    /** Step.3) Apply multi-way merging with in-cache resident buffers. */
    uint64_t mergeRtotal = 0, mergeStotal = 0;
    tuple_t * tmpoutR = NULL;
    tuple_t * tmpoutS = NULL;

    if(args->nthreads == 1) {
        for(i = 0; i < PARTFANOUT; i ++) {
            relationpair_t * rels = & args->threadrelchunks[my_tid][i];
            mergeRtotal += rels->R.num_tuples;
            mergeStotal += rels->S.num_tuples;
            partsR[i]->tuples = rels->R.tuples; partsR[i]->num_tuples = rels->R.num_tuples;
            partsS[i]->tuples = rels->S.tuples; partsS[i]->num_tuples = rels->S.num_tuples;
        }
        tmpoutR = tmpR.tuples;
        tmpoutS = tmpS.tuples;
    } else {
        uint32_t j;
        
        /* [THE ULTIMATE FIX 1] 无损均分桶距 
         * 当 nthreads > PARTFANOUT 时，原版 integer division 会导致 perthread=0
         * 现利用精确公式完美切割 16384 (或128) 桶，全量覆盖！*/
        const uint32_t start = (my_tid * PARTFANOUT) / args->nthreads;
        const uint32_t end   = ((my_tid + 1) * PARTFANOUT) / args->nthreads;
        
        uint32_t f = 0;
        /* 第一遍：精确统计本线程需要融合的路数 */
        for(j = start; j < end; j ++) {
            for(i = 0; i < args->nthreads; i ++) {
                f++;
            }
        }

        /* [THE ULTIMATE FIX 2] 精准 2次幂对齐 
         * AVX 要求满二叉树，动态补齐 p2。如果 f 为 0（某些线程没分到桶），则跳过！*/
        uint32_t p2 = 1;
        while(p2 < f) p2 <<= 1;
        if(p2 < 2) p2 = 2; 

        relation_t ** Rparts = (relation_t **) malloc(p2 * sizeof(relation_t *));
        relation_t ** Sparts = (relation_t **) malloc(p2 * sizeof(relation_t *));

        uint32_t idx = 0;
        for(j = start; j < end; j ++) {
            for(i = 0; i < args->nthreads; i ++) {
                uint32_t tid = numa_shuffle_strategy(my_tid, i, args->nthreads);
                relationpair_t * rels = & args->threadrelchunks[tid][j];
                Rparts[idx] = & rels->R;
                Sparts[idx] = & rels->S;
                idx++;
                mergeRtotal += rels->R.num_tuples;
                mergeStotal += rels->S.num_tuples;
            }
        }

        /* 填充 0长度空占位符：利用堆区对齐的 INT32_MAX 沉底，完美欺骗败者树且绝不吐出垃圾！*/
        tuple_t * dummy_tup = (tuple_t *) safe_alloc_aligned(64);
        dummy_tup[0].key = 0x7FFFFFFF; /* INT32_MAX 正无穷大 */
        dummy_tup[0].payload = 0;
        relation_t dummy_rel;
        dummy_rel.tuples = dummy_tup;
        dummy_rel.num_tuples = 0; 
        
        for(uint32_t k = f; k < p2; k++) {
            Rparts[k] = &dummy_rel;
            Sparts[k] = &dummy_rel;
        }

        tmpoutR = (tuple_t *) safe_alloc_aligned(mergeRtotal ? (mergeRtotal + 1024)*sizeof(tuple_t) + 4096 : 64);
        tmpoutS = (tuple_t *) safe_alloc_aligned(mergeStotal ? (mergeStotal + 1024)*sizeof(tuple_t) + 4096 : 64);

        /* [THE ULTIMATE FIX 3 - 彻底拔除 FPE 和 段错误!]
         * 彻底废除 sharedmergebuffer！强制赋予大容量独立私有缓冲！
         * 对于 AVX，必须保证 bufsz_thr / p2 >= 16 才安全。
         * 我们直接分配每线程 4MB 的独立内存（约26万 tuples），完全切断多核踩踏！*/
        /* [S3] fifo 大小必须保证 avx_multiway_merge 的 fifosize>=32（否则静默退化为标量）。
           [S6] 只有分到任务 (f>0) 的线程才分配合并缓冲。 */
        tuple_t * thread_private_mergebuf = NULL;
        int bufsz_thr = 0;
        if (f > 0) {
            bufsz_thr = 262144; /* 2M tuples */
            if (bufsz_thr < (int)(p2 * 64)) bufsz_thr = (int)(p2 * 64);
            thread_private_mergebuf = (tuple_t *) safe_alloc_aligned((size_t)bufsz_thr * sizeof(tuple_t));
            if(scalarmergeflag){
                scalar_multiway_merge(tmpoutR, Rparts, p2, thread_private_mergebuf, bufsz_thr);
                scalar_multiway_merge(tmpoutS, Sparts, p2, thread_private_mergebuf, bufsz_thr);
            }
            else {
                avx_multiway_merge(tmpoutR, Rparts, p2, thread_private_mergebuf, bufsz_thr);
                avx_multiway_merge(tmpoutS, Sparts, p2, thread_private_mergebuf, bufsz_thr);
            }
            free(thread_private_mergebuf);
        }
        free(dummy_tup);
        free(Rparts); free(Sparts);
    }

    BARRIER_ARRIVE(args->barrier, rv);
    if(my_tid == 0) {
        stopTimer(&args->mergedelta); args->merge = args->mergedelta; 
        DEBUGMSG(1, "Multi-way merge is complete!\n");
    }

#ifdef PERF_COUNTERS
    BARRIER_ARRIVE(args->barrier, rv);
    if(my_tid == 0) { PCM_stop(); PCM_log("========= 3) Profiling results of Multi-Way NUMA-Merge Phase =========\n"); PCM_printResults(); PCM_start(); }
    BARRIER_ARRIVE(args->barrier, rv);
#endif

    /** Step.4) NUMA-local merge-join on local sorted runs. */
#ifdef JOIN_MATERIALIZE
    chainedtuplebuffer_t * chainedbuf = chainedtuplebuffer_init();
#else
    void * chainedbuf = NULL;
#endif

    uint64_t nresults = 0;

    if(args->nthreads > 1){
        nresults = merge_join((tuple_t *)tmpoutR, (tuple_t *)tmpoutS, mergeRtotal, mergeStotal, chainedbuf);
    } else {
        for(i = 0; i < PARTFANOUT; i ++) {
            nresults += merge_join(partsR[i]->tuples, partsS[i]->tuples,
                    partsR[i]->num_tuples, partsS[i]->num_tuples, chainedbuf);
        }
    }
    args->result = nresults;

#ifdef JOIN_MATERIALIZE
    args->threadresult->nresults = nresults;
    args->threadresult->threadid = my_tid;
    args->threadresult->results  = (void *) chainedbuf;
#endif

    BARRIER_ARRIVE(args->barrier, rv);
    if(my_tid == 0) {
        stopTimer(&args->join); gettimeofday(&args->end, NULL);
    }

    /* 删除了原版导致 Double Free 内存爆炸的 free(partsR[i]) */
    free(partsR_mem); free(partsS_mem); 
    free(partsR); free(partsS);
    
    free(args->threadrelchunks[my_tid]);
    free(tmpR.tuples); free(tmpS.tuples);
    free(safe_sorted_R); free(safe_sorted_S);

    if(args->nthreads > 1){ free(tmpoutR); free(tmpoutS); }

    return 0;
}
