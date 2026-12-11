/**
 * @file tuple_types.h
 * @brief 统一的底层元组、结果集与关系表数据结构定义
 * 
 * 专为 MOSS-OmniJoin 设计。
 * 融合了原 hashjoins 与 smj 的类型定义，并彻底修复了 AVX 内存布局冲突。
 */

#ifndef MOSS_OMNIJOIN_TUPLE_TYPES_H
#define MOSS_OMNIJOIN_TUPLE_TYPES_H

#include <stdint.h>
#include <inttypes.h>
#include <stdlib.h>
#include <sys/mman.h>

extern int g_thp_madvise;
extern unsigned long long g_thp_bytes;
extern unsigned long long g_thp_allocs;

/* [THP] 对"页对齐的内部区间"做 MADV_HUGEPAGE。
 *   注意：posix_memalign(64) 返回的指针往往不是页对齐（glibc 在 mmap 块前有头部），
 *   直接把 malloc 指针丢给 madvise 会 EINVAL 静默失败 —— 这正是
 *   enabled=madvise 下大页数为 0、而 enabled=always 下正常的原因。 */
static inline void moss_madv_hugepage(void *p, size_t sz) {
#ifdef MADV_HUGEPAGE
    if (g_thp_madvise == 0 || p == NULL) return;
    uintptr_t start = ((uintptr_t)p + 4095UL) & ~(uintptr_t)4095UL;
    uintptr_t end   = ((uintptr_t)p + sz) & ~(uintptr_t)4095UL;
    if (end <= start) return;
    if (madvise((void *)start, end - start, MADV_HUGEPAGE) == 0) {
        g_thp_bytes += (end - start); g_thp_allocs++;
    }
#endif
}

static inline __attribute__((always_inline)) void* moss_aligned_alloc(size_t sz) {

    void *p = NULL;

    /* 填充对齐以防边界截断 */

    size_t padded = (sz + 63) & ~63UL;

    if (posix_memalign(&p, 64, padded) != 0) return NULL;

        if (p) {
#ifdef MADV_HUGEPAGE
        moss_madv_hugepage(p, padded);     /* [THP] 页对齐后 madvise；--no-thp 时内部直接返回 */
#endif
    }
    return p;

}

/* 
 * 现代 x86_64 架构典型 L1 缓存行大小 
 */
#ifndef CACHE_LINE_SIZE
#define CACHE_LINE_SIZE 64
#endif
#define ALIGN_CACHE __attribute__((aligned(CACHE_LINE_SIZE)))

/**
 * @defgroup Types Common Types
 * Common type definitions used by all join implementations.
 * @{
 */

/* 
 * 【性能优化】：支持编译期 32位/64位 键值类型切换。
 * 在 TPC-H/SSB 的小 Scale Factor 下，关闭 KEY_8B 可获得近 100% 的带宽提速。
 */
#ifdef KEY_8B /* 64-bit key/payload, 16B tuples */
typedef int64_t intkey_t;
typedef int64_t value_t;
#else         /* 32-bit key/payload, 8B tuples */
typedef int32_t intkey_t;
typedef int32_t value_t;
#endif

typedef struct tuple_t        tuple_t;
typedef struct relation_t     relation_t;
typedef struct result_t       result_t;
typedef struct threadresult_t threadresult_t;

/**
 * @struct tuple_t
 * @brief 基础键值对元组。
 * 
 * 【极度危险/警告】：字段顺序必须是 payload 在前，key 在后！
 * 这是为了兼容 Sort-Merge Join 中的 AVX Double 操作 workaround。
 * Hash Join 算法对此顺序不敏感，以此顺序为统一标准。
 */
struct tuple_t {
    value_t  payload;
    intkey_t key;
};

/**
 * @struct tuple_padded_t
 * @brief 缓存行对齐的扩展元组 (仅用于特定高并发无锁哈希写场景)。
 */
struct ALIGN_CACHE tuple_padded_t {
    value_t  payload;
    intkey_t key;
};

/**
 * @struct relation_t
 * @brief 内存数据库关系表结构。
 */

/* ============================================================================
 * NUMA-Aware Shared-Nothing 存储基建
 * ============================================================================ */
#include <numa.h>
#include <stdio.h>

static inline __attribute__((always_inline)) void* moss_numa_alloc_onnode(size_t sz, int node) {
    size_t padded = (sz + 63) & ~63UL;
    void *p = NULL;
    if (numa_available() < 0) {
        if (posix_memalign(&p, 64, padded) != 0) return NULL;
    } else {
        p = numa_alloc_onnode(padded, node);
    }
    if (!p) {
        fprintf(stderr, "[FATAL] NUMA OOM on node %d\n", node);
        exit(EXIT_FAILURE);
    }
        if (p) {
#ifdef MADV_HUGEPAGE
        moss_madv_hugepage(p, padded);     /* [THP] 页对齐后 madvise；--no-thp 时内部直接返回 */
#endif
    }
    return p;
}

/**
 * @struct numa_relation_t
 * @brief 规避跨 NUMA 延迟的水平分区表结构 (Shared-Nothing 节点抽象)
 */
typedef struct {
    relation_t *partitions; /* 按 NUMA 节点切分的物理分片数组 */
    uint32_t    num_nodes;  /* 系统的 NUMA 节点总数 */
    uint64_t    total_tuples;
} numa_relation_t;

struct relation_t {
    tuple_t  *tuples;     /* 指向物理连续的元组数组首地址 */
    uint64_t  num_tuples; /* 关系表包含的总元组数 */
};

/** 
 * @struct threadresult_t
 * @brief 承载单个工作线程的 Join 匹配结果 
 */
struct threadresult_t {
    int64_t  nresults; /* 该线程完成的匹配数量 */
    void    *results;  /* 指向具体结果集缓冲区的指针 (由具体算法转型) */
    uint32_t threadid; /* 逻辑线程 ID */
};

/** 
 * @struct result_t
 * @brief 承载全局 Join 匹配结果 (汇总) 
 */
struct result_t {
    int64_t         totalresults; /* 总体匹配数量汇总 */
    threadresult_t *resultlist;   /* 各线程结果集数组 */
    int             nthreads;     /* 参与计算的线程总数 */
};

/** @} */

#endif /* MOSS_OMNIJOIN_TUPLE_TYPES_H */
#ifndef MAX_THREADS
#define MAX_THREADS 4096
#endif
