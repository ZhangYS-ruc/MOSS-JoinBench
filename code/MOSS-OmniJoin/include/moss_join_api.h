#ifndef MOSS_JOIN_API_H
#define MOSS_JOIN_API_H

#include "common/tuple_types.h"
/* 引入具体的实现头文件 */
#include "hash/parallel_radix_join.h" 
#include "smj/sortmergejoin_multipass.h"

/* 
 * 向后兼容：保留之前测试脚本依赖的入口函数名
 * 使用 __attribute__((always_inline)) 确保这一层路由在编译期被完全抹除，零损耗。
 */
static inline __attribute__((always_inline)) 
int64_t multicore_hash_join_v1(relation_t *relR, relation_t *relS, int num_threads) {
    // 直接路由到底层具体算法实现
    // 注意：假设原有算法的参数列表有所不同，这里负责填平差异
    return prj_join_impl(relR, relS, num_threads); 
}

static inline __attribute__((always_inline)) 
int64_t sort_merge_join_v1(relation_t *relR, relation_t *relS, int num_threads) {
    return smj_join_impl(relR, relS, num_threads);
}

/* 
 * 扩展接口：供 MOSS-DB 上层查询优化器(Query Optimizer)统一调用的新 API
 */
typedef enum {
    JOIN_ALGO_RADIX_HASH = 0,
    JOIN_ALGO_NO_PART_HASH,
    JOIN_ALGO_SORT_MERGE,
    // JOIN_ALGO_GPU_RADIX // 预留 GPU 分支
} moss_join_algo_t;

static inline __attribute__((always_inline)) 
int64_t moss_execute_join(moss_join_algo_t algo, relation_t *relR, relation_t *relS, int threads) {
    switch(algo) {
        case JOIN_ALGO_RADIX_HASH:
            return prj_join_impl(relR, relS, threads);
        case JOIN_ALGO_NO_PART_HASH:
            return npj_join_impl(relR, relS, threads);
        case JOIN_ALGO_SORT_MERGE:
            return smj_join_impl(relR, relS, threads);
        default:
            return -1;
    }
}
#endif // MOSS_JOIN_API_H