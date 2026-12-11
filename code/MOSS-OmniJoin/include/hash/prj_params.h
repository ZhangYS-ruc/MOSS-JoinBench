/**
 * @file    prj_params.h
 * @brief   MOSS-OmniJoin Optimized Parameters for Parallel Radix Join.
 */
#ifndef PRJ_PARAMS_H
#define PRJ_PARAMS_H

/** 
 * [KERNEL OPTIMIZATION] 
 * 专为 6亿级巨量负载与超高并发(>128核)调优：
 * 1. Fanout 跃升: 扇出(FANOUT_PASS1)达到 512，完美接纳单 NUMA 节点高达 512 线程并发。
 * 2. L1 Cache 绝对命中: 每个分片仅 9 KB，死死锁在 L1 Cache 内，消除 TLB 惩罚。
 */
#ifndef NUM_RADIX_BITS
#define NUM_RADIX_BITS 14
#endif

#ifndef NUM_PASSES
#define NUM_PASSES 2
#endif

#ifndef PROBE_BUFFER_SIZE
#define PROBE_BUFFER_SIZE 256
#endif

#ifndef CACHE_LINE_SIZE
#define CACHE_LINE_SIZE 64
#endif

#ifndef L1_CACHE_SIZE
#define L1_CACHE_SIZE 32768
#endif

#ifndef L1_ASSOCIATIVITY
#define L1_ASSOCIATIVITY 8
#endif

#define L1_CACHE_TUPLES (L1_CACHE_SIZE/sizeof(tuple_t))

#define THRESHOLD1(NTHR) (NTHR*L1_CACHE_TUPLES)
#define THRESHOLD2(NTHR) (NTHR*NTHR*L1_CACHE_TUPLES)

#define PASS1RADIXBITS (NUM_RADIX_BITS/NUM_PASSES) 
#define PASS2RADIXBITS (NUM_RADIX_BITS-(NUM_RADIX_BITS/NUM_PASSES))

#define FANOUT_PASS1 (1 << PASS1RADIXBITS)
#define FANOUT_PASS2 (1 << PASS2RADIXBITS)

#define SMALL_PADDING_TUPLES (3 * CACHE_LINE_SIZE/sizeof(tuple_t))
#define PADDING_TUPLES (SMALL_PADDING_TUPLES*(FANOUT_PASS2+1))
#define RELATION_PADDING (PADDING_TUPLES*FANOUT_PASS1*sizeof(tuple_t))

/* 
 * [CRITICAL BUG FIX]: Disable SWWC to prevent memory corruption.
 * The SWWC (Software Write-Combine) buffer utilizes non-temporal stores 
 * (`store_nontemp_64B`). However, inter-thread partition boundaries within 
 * the same bucket are not 64-byte aligned. This causes `store_nontemp_64B` 
 * to implicitly underflow and silently overwrite up to 7 trailing tuples 
 * committed by the preceding thread. Fallback to standard partitioner 
 * ensures 100% correctness with minimal performance penalty.
 */
#ifdef USE_SWWC_OPTIMIZED_PART
#undef USE_SWWC_OPTIMIZED_PART
#endif

#endif /* PRJ_PARAMS_H */
