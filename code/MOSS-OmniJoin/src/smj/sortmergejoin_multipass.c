/**
 * @file    sortmergejoin_multipass.c
 * @author  Cagri Balkesen <cagri.balkesen@inf.ethz.ch>
 * @date    Sat Dec 15 15:38:34 2012
 * @version $Id $
 *
 * @brief   m-pass sort-merge-join algorithm with multi-pass merging.
 *          It uses AVX-based sorting and merging if scalarsort and scalarmerge
 *          flags are not provided.
 *
 * (c) 2012-2014, ETH Zurich, Systems Group
 *
 * [Optimized for Extreme Concurrency (768+ threads) & Open-Source Integrity]
 */

#include <stdlib.h> /* moss_aligned_alloc() */
#include <math.h>   /* log2(), ceil() */
#include <string.h>

#include "rdtsc.h"              /* startTimer, stopTimer */
#include "barrier.h"            /* pthread_barrier_* */

#include "sortmergejoin_multipass.h"
#include "smj/joincommon.h"
#include "smj/partition.h"  /* partition_relation_optimized() */
#include "smj/avxsort.h"    /* avxsort_tuples() */
#include "smj/scalarsort.h" /* scalarsort_tuples() */
#include "merge.h"      /* avx_merge_tuples(), scalar_merge_tuples() */

void * sortmergejoin_multipass_thread(void * param);

result_t * sortmergejoin_multipass(relation_t * relR, relation_t * relS, int nthreads) {
    return sortmergejoin_initrun(relR, relS, nthreads, sortmergejoin_multipass_thread);
}

void * sortmergejoin_multipass_thread(void * param) {
    arg_t * args   = (arg_t*) param;
    int32_t my_tid = args->my_tid;
    int i, rv;

    relation_t relR, relS;
    relation_t tmpR, tmpS;

    relR.tuples     = args->relR;
    relR.num_tuples = args->numR;
    relS.tuples     = args->relS;
    relS.num_tuples = args->numS;
    
    /* [KERNEL SURGERY 1] 4MB 独立护城河
     * 保留原意的前提下，替换脆弱的 args->tmpR，抵御 SWWC 强制刷出越界 */
    uint64_t safe_local_pad = 4 * 1024 * 1024;
    /* [S6] 空分片不分配 4MB 护城河，避免 768 线程时空转线程把 VmPeak 抬高数 GB */
    tuple_t * safe_tmpR_tuples = (tuple_t *) moss_aligned_alloc(args->numR ? args->numR * sizeof(tuple_t) + safe_local_pad : 64);
    tuple_t * safe_tmpS_tuples = (tuple_t *) moss_aligned_alloc(args->numS ? args->numS * sizeof(tuple_t) + safe_local_pad : 64);
    tmpR.tuples     = safe_tmpR_tuples;
    tmpR.num_tuples = args->numR;
    tmpS.tuples     = safe_tmpS_tuples;
    tmpS.num_tuples = args->numS;

    DEBUGMSG(1, "Thread-%d started running ... \n", my_tid);
#ifdef PERF_COUNTERS
    if(my_tid == 0){
        PCM_initPerformanceMonitor(NULL, NULL);
    }
    BARRIER_ARRIVE(args->barrier, rv);
#endif

    BARRIER_ARRIVE(args->barrier, rv);
    if(my_tid == 0) {
        gettimeofday(&args->start, NULL);
        startTimer(&args->part); startTimer(&args->sort);
        startTimer(&args->mergedelta); startTimer(&args->merge); startTimer(&args->join);
    }

#if 1
    /* [KERNEL SURGERY 2] VLA 堆逃逸
     * 将 2.09MB 的变长数组迁移至堆区，彻底粉碎高并发 Stack Overflow */
    relation_t ** partsR = (relation_t **) malloc(PARTFANOUT * sizeof(relation_t *));
    relation_t ** partsS = (relation_t **) malloc(PARTFANOUT * sizeof(relation_t *));
    
    for(i = 0; i < PARTFANOUT; i++) {
        partsR[i] = (relation_t *) moss_aligned_alloc(sizeof(relation_t));
        partsS[i] = (relation_t *) moss_aligned_alloc(sizeof(relation_t));
    }

    /** Step.1) NUMA-local partitioning. */
    /* [S2] 分区位宽必须由“全局关系长度”决定：线程本地 numR*nthreads ≈ total，
       但末分片多出的余数会让 ceil() 多进一位，导致各线程分区函数不一致、
       跨线程的同一 key 落入不同归并线程而漏算。 */
    double total = (double)(args->totalR > 0 ? args->totalR : relR.num_tuples);
    int bitshift = (total > 0) ? (int)ceil(log2(total)) - NRADIXBITS - 1 : 0;
    if (bitshift < 0) bitshift = 0;   /* M5: avoid negative shift UB */
    partition_relation_optimized(partsR, &relR, &tmpR, NRADIXBITS, bitshift);
    partition_relation_optimized(partsS, &relS, &tmpS, NRADIXBITS, bitshift);
#else
    relation_t ** partsR = NULL;
    relation_t ** partsS = NULL;
    partition_relations(&partsR, &partsS, &relR, &relS, &tmpR, &tmpS);
#endif

    BARRIER_ARRIVE(args->barrier, rv);
    if(my_tid == 0) stopTimer(&args->part);

    /** Step.2) NUMA-local sorting of cache-sized chunks */
    args->threadrelchunks[my_tid] = (relationpair_t *) moss_aligned_alloc(PARTFANOUT * sizeof(relationpair_t));

    uint64_t ntuples_per_part;
    uint64_t offset = 0;

    for(i = 0; i < PARTFANOUT; i++) {
        tuple_t * inptr  = (partsR[i]->tuples);
        tuple_t * outptr = (relR.tuples + offset);
        ntuples_per_part = partsR[i]->num_tuples;
        offset += ntuples_per_part;

        DEBUGMSG(1, "PART-%d-SIZE: %"PRIu64"\n", i, partsR[i]->num_tuples);

        if(scalarsortflag) scalarsort_tuples(&inptr, &outptr, ntuples_per_part);
        else               avxsort_tuples(&inptr, &outptr, ntuples_per_part);

        args->threadrelchunks[my_tid][i].R.tuples     = outptr;
        args->threadrelchunks[my_tid][i].R.num_tuples = ntuples_per_part;
    }

    offset = 0;
    for(i = 0; i < PARTFANOUT; i++) {
        tuple_t * inptr  = (partsS[i]->tuples);
        tuple_t * outptr = (relS.tuples + offset);
        ntuples_per_part = partsS[i]->num_tuples;
        offset += ntuples_per_part;

        if(scalarsortflag) scalarsort_tuples(&inptr, &outptr, ntuples_per_part);
        else               avxsort_tuples(&inptr, &outptr, ntuples_per_part);

        args->threadrelchunks[my_tid][i].S.tuples = outptr;
        args->threadrelchunks[my_tid][i].S.num_tuples = ntuples_per_part;
    }

    BARRIER_ARRIVE(args->barrier, rv);
    if(my_tid == 0) stopTimer(&args->sort);
#ifdef PERF_COUNTERS
    if(my_tid == 0) PCM_start();
    BARRIER_ARRIVE(args->barrier, rv);
#endif

    /** Step.3.1) Bringing remote runs to local NUMA-node while merging pair-wise */
    int j, cnt = 0;
    /* [S1] 旧的 perthread = PARTFANOUT/nthreads 在 nthreads>128 时为 0，已删除 */
    uint64_t offsetR = 0, offsetS = 0;
    uint64_t mergeRtotal = 0, mergeStotal = 0;
    tuple_t *  tmpoutR;
    tuple_t *  tmpoutS;

    /* [KERNEL SURGERY 3] 闭合遗弃边界与动态队列护城河
     * 解决原版 768 核除不尽导致的 256 个桶被静默丢弃 (丢失基数之源) */
    const int start = (int)(((int64_t)my_tid * PARTFANOUT) / args->nthreads);
    const int end   = (int)(((int64_t)(my_tid + 1) * PARTFANOUT) / args->nthreads);
    
    int my_partitions = end - start;
    uint64_t max_merge_items = my_partitions * ((args->nthreads + 1) / 2) + 1024;
    if (args->nthreads == 1) max_merge_items = PARTFANOUT + 1024;

    /* 动态计算容量，替换原版极度脆弱的 relation_t Smergeouts[PARTFANOUT] 栈溢出杀手 */
    relation_t * Rmergeouts = (relation_t *) malloc(max_merge_items * sizeof(relation_t));
    relation_t * Smergeouts = (relation_t *) malloc(max_merge_items * sizeof(relation_t));

    if(args->nthreads == 1) {
        for(i = 0; i < PARTFANOUT; i ++) {
            relationpair_t * rels = & args->threadrelchunks[my_tid][i];
            Rmergeouts[i].tuples = rels->R.tuples;
            Rmergeouts[i].num_tuples = rels->R.num_tuples;
            mergeRtotal += rels->R.num_tuples;

            Smergeouts[i].tuples = rels->S.tuples;
            Smergeouts[i].num_tuples = rels->S.num_tuples;
            mergeStotal += rels->S.num_tuples;
        }
        cnt = PARTFANOUT;
        tmpoutR = tmpR.tuples;
        tmpoutS = tmpS.tuples;
    }
    else {
        for(j = start; j < end; j ++) {
            for(i = 0; i < args->nthreads; i += 2) {
                int tid1 = (my_tid + i) % (args->nthreads);
                relationpair_t * rels1 = & args->threadrelchunks[tid1][j];
                mergeRtotal += rels1->R.num_tuples;
                mergeStotal += rels1->S.num_tuples;
                
                if (i + 1 < args->nthreads) {
                    int tid2 = (tid1 + 1) % (args->nthreads);
                    relationpair_t * rels2 = & args->threadrelchunks[tid2][j];
                    mergeRtotal += rels2->R.num_tuples;
                    mergeStotal += rels2->S.num_tuples;
                }
            }
        }

        uint64_t safe_pad = 4 * 1024 * 1024;
        tmpoutR = (tuple_t *) moss_aligned_alloc(mergeRtotal ? mergeRtotal * sizeof(tuple_t) + safe_pad : 64);
        tmpoutS = (tuple_t *) moss_aligned_alloc(mergeStotal ? mergeStotal * sizeof(tuple_t) + safe_pad : 64);

        for(j = start; j < end; j ++) {
            for(i = 0; i < args->nthreads; i += 2) {
                int tid1 = (my_tid + i) % (args->nthreads);
                relationpair_t * rels1 = & args->threadrelchunks[tid1][j];

                /* [KERNEL SURGERY 4] 非对称归并防护
                 * 修复原版强制 `i+1` 获取对等线程引发的奇数并发越界灾难 */
                if (i + 1 < args->nthreads) {
                    int tid2 = (tid1 + 1) % (args->nthreads);
                    relationpair_t * rels2 = & args->threadrelchunks[tid2][j];

                    Rmergeouts[cnt].num_tuples = rels1->R.num_tuples + rels2->R.num_tuples;
                    Rmergeouts[cnt].tuples = tmpoutR + offsetR;
                    tuple_t * Rmergeout = Rmergeouts[cnt].tuples;

                    if(scalarmergeflag) scalar_merge_tuples(rels1->R.tuples, rels2->R.tuples, Rmergeout, rels1->R.num_tuples, rels2->R.num_tuples);
                    else                avx_merge_tuples(rels1->R.tuples, rels2->R.tuples, Rmergeout, rels1->R.num_tuples, rels2->R.num_tuples);

                    Smergeouts[cnt].num_tuples = rels1->S.num_tuples + rels2->S.num_tuples;
                    Smergeouts[cnt].tuples = tmpoutS + offsetS;
                    tuple_t * Smergeout = Smergeouts[cnt].tuples;

                    if(scalarmergeflag) scalar_merge_tuples(rels1->S.tuples, rels2->S.tuples, Smergeout, rels1->S.num_tuples, rels2->S.num_tuples);
                    else                avx_merge_tuples(rels1->S.tuples, rels2->S.tuples, Smergeout, rels1->S.num_tuples, rels2->S.num_tuples);
                } else {
                    /* 如果是落单的块，直接保真透传 */
                    Rmergeouts[cnt].num_tuples = rels1->R.num_tuples;
                    Rmergeouts[cnt].tuples = tmpoutR + offsetR;
                    memcpy(Rmergeouts[cnt].tuples, rels1->R.tuples, rels1->R.num_tuples * sizeof(tuple_t));

                    Smergeouts[cnt].num_tuples = rels1->S.num_tuples;
                    Smergeouts[cnt].tuples = tmpoutS + offsetS;
                    memcpy(Smergeouts[cnt].tuples, rels1->S.tuples, rels1->S.num_tuples * sizeof(tuple_t));
                }
                offsetR += Rmergeouts[cnt].num_tuples;
                offsetS += Smergeouts[cnt].num_tuples;
                cnt ++;
            }
        }
    }

    BARRIER_ARRIVE(args->barrier, rv);
    if(my_tid == 0) { stopTimer(&args->mergedelta); DEBUGMSG(1, "First level numa-remote merge is complete!\n"); }

#ifdef PERF_COUNTERS
    BARRIER_ARRIVE(args->barrier, rv);
    if(my_tid == 0) { PCM_stop(); PCM_log("========== Profiling results of First NUMA-Merge Phase ==========\n"); PCM_printResults(); PCM_start(); }
    BARRIER_ARRIVE(args->barrier, rv);
#endif

    /** Step.3.2) Full merge of NUMA-local runs with a pair-wise multi-pass merge. */
    uint64_t safe_pad = 4 * 1024 * 1024;
    tuple_t * tmpoutR2 = (tuple_t *) moss_aligned_alloc(mergeRtotal ? mergeRtotal * sizeof(tuple_t) + safe_pad : 64);
    tuple_t * bufR0 = tmpoutR;   /* H3: track both R buffers */
    tuple_t * bufR1 = tmpoutR2; 
    
    int cntS = cnt;
    int current_cntR = cnt;
    /* [KERNEL SURGERY 5] 鲁棒多趟归并树 
     * 替换原版脆弱的 for(; cnt > 1; cnt >>= 1)。绝不抛弃非 2次幂带来的余数奇数块！*/
    while (current_cntR > 1) {
        offsetR = 0;
        int next_cntR = 0;
        for(i = 0; i < current_cntR; i += 2) {
            tuple_t * inpA = (Rmergeouts[i].tuples);
            uint64_t len1 = Rmergeouts[i].num_tuples;
            tuple_t * out  = (tmpoutR2 + offsetR);

            if (i + 1 < current_cntR) {
                tuple_t * inpB = (Rmergeouts[i+1].tuples);
                uint64_t len2 = Rmergeouts[i+1].num_tuples;

                if(scalarmergeflag) scalar_merge_tuples(inpA, inpB, out, len1, len2);
                else                avx_merge_tuples(inpA, inpB, out, len1, len2);

                Rmergeouts[next_cntR].tuples     = out;
                Rmergeouts[next_cntR].num_tuples = len1 + len2;
            } else {
                memcpy(out, inpA, len1 * sizeof(tuple_t));
                Rmergeouts[next_cntR].tuples     = out;
                Rmergeouts[next_cntR].num_tuples = len1;
            }
            offsetR += Rmergeouts[next_cntR].num_tuples;
            next_cntR++;
        }
        tuple_t * swap = (tuple_t *) tmpoutR;
        tmpoutR        = (tuple_t *) tmpoutR2;
        tmpoutR2       = (tuple_t *) swap;
        current_cntR = next_cntR;
    }
    { tuple_t * spareR = (tmpoutR == bufR0) ? bufR1 : bufR0;
      if(spareR != safe_tmpR_tuples) free(spareR); }


    tuple_t * tmpoutS2 = (tuple_t *) moss_aligned_alloc(mergeStotal ? mergeStotal * sizeof(tuple_t) + safe_pad : 64);
    tuple_t * bufS0 = tmpoutS;
    tuple_t * bufS1 = tmpoutS2; 
    int current_cntS = cntS;
    while (current_cntS > 1) {
        offsetS = 0;
        int next_cntS = 0;
        for(i = 0; i < current_cntS; i += 2) {
            tuple_t * inpA = (Smergeouts[i].tuples);
            uint64_t len1 = Smergeouts[i].num_tuples;
            tuple_t * out  = (tmpoutS2 + offsetS);

            if (i + 1 < current_cntS) {
                tuple_t * inpB = (Smergeouts[i+1].tuples);
                uint64_t len2 = Smergeouts[i+1].num_tuples;

                if(scalarmergeflag) scalar_merge_tuples(inpA, inpB, out, len1, len2);
                else                avx_merge_tuples(inpA, inpB, out, len1, len2);

                Smergeouts[next_cntS].tuples     = out;
                Smergeouts[next_cntS].num_tuples = len1 + len2;
            } else {
                memcpy(out, inpA, len1 * sizeof(tuple_t));
                Smergeouts[next_cntS].tuples     = out;
                Smergeouts[next_cntS].num_tuples = len1;
            }
            offsetS += Smergeouts[next_cntS].num_tuples;
            next_cntS++;
        }
        tuple_t * swap = (tuple_t *) tmpoutS;
        tmpoutS        = (tuple_t *) tmpoutS2;
        tmpoutS2       = (tuple_t *) swap;
        current_cntS = next_cntS;
    }
    { tuple_t * spareS = (tmpoutS == bufS0) ? bufS1 : bufS0;
      if(spareS != safe_tmpS_tuples) free(spareS); }

    BARRIER_ARRIVE(args->barrier, rv);
    if(my_tid == 0) stopTimer(&args->merge);

#ifdef PERF_COUNTERS
    BARRIER_ARRIVE(args->barrier, rv);
    if(my_tid == 0) PCM_stop();
#endif

    /** Step.4) NUMA-local merge-join on local sorted runs. */
    tuple_t * rtuples = (tuple_t *) tmpoutR;
    tuple_t * stuples = (tuple_t *) tmpoutS;

#ifdef JOIN_MATERIALIZE
    chainedtuplebuffer_t * chainedbuf = chainedtuplebuffer_init();
#else
    void * chainedbuf = NULL;
#endif

    uint64_t nresults = merge_join(rtuples, stuples, mergeRtotal, mergeStotal, chainedbuf);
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

    for(i = 0; i < PARTFANOUT; i++) {
        free(partsR[i]); free(partsS[i]);
    }
    free(partsR); free(partsS);
    free(args->threadrelchunks[my_tid]);
    free(Rmergeouts); free(Smergeouts);
    free(safe_tmpR_tuples); free(safe_tmpS_tuples);

    if(tmpoutR != safe_tmpR_tuples) free(tmpoutR);   /* H3: free result buffers once per thread */
    if(tmpoutS != safe_tmpS_tuples) free(tmpoutS);

    return 0;
}
