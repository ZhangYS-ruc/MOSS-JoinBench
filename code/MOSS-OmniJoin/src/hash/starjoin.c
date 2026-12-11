/**
 * @file    starjoin.c
 * @brief   Star Join implementations over the 3-table L/O/PS schema.
 *
 * (c) 2026, MEMDB cold-start benchmark environment.
 * [CHIPLET CACHE HIERARCHY ADAPTATION OPTIMIZED - HWLOC DRIVEN]
 * [VECTORIZED PROBE PIPELINE ENGINE ENABLED]
 */

#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif
#include <pthread.h>            
#include <stdio.h>              
#include <stdlib.h>             
#include <string.h>             
#include <sys/time.h>           
#include <sched.h>              
#include <numa.h>               
#include <hwloc.h>              

#include "starjoin.h"
#include "npj_params.h"         
#include "prj_params.h"         
#include "common/tuple_types.h"          
#include "rdtsc.h"              
#include "common/cpu_mapping.h"        
#include "affinity.h"           
#include "barrier.h"            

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
    /* [docx item11] 把原先的 "OS Mem Alloc/Free" 残差拆开，用于解释它到底包含什么 */
    double t_alloc;   /* 结果集/哈希表/向量 的分配 + memset */
    double t_create;  /* pthread_create 循环 */
    double t_join;    /* pthread_join 循环（含真正计算时间） */
    double t_free;    /* free 阶段 */
    double t_reduce;  /* 收尾规约（CCD/NUMA -> 全局） */
} star_breakdown_t;
#endif

#ifndef BARRIER_ARRIVE
#define BARRIER_ARRIVE(B,RV)                            \
    RV = pthread_barrier_wait(B);                       \
    if(RV !=0 && RV != PTHREAD_BARRIER_SERIAL_THREAD){  \
        printf("Couldn't wait on barrier\n");           \
        exit(EXIT_FAILURE);                             \
    }
#endif

#define PAYLOAD_O  3
#define PAYLOAD_L  1
#define PAYLOAD_PS 1
#define CACHE_LINE_INT64 8

#ifndef L2_CACHE_THRESHOLD
#define L2_CACHE_THRESHOLD (1ULL * 1024 * 1024)   /* 1MB L2 Threshold */
#endif

#ifndef L3_CACHE_THRESHOLD
#define L3_CACHE_THRESHOLD (32ULL * 1024 * 1024)  /* 32MB L3 Fallback Threshold */
#endif

/* ---------------------------------------------------------------------------
 * 结果集路由阈值（三方案共用）
 *   SG_L3_PER_SLICE : 单块 CCD L3 切片 = 32 MB
 *   SG_L3_TOTAL()   : L3 总容量 = 切片数 x 32 MB（本机 24 x 32 MB = 768 MB）
 * 均可用 -D 覆盖，便于用实验反标定"CCD 真实可用 L3"
 * ------------------------------------------------------------------------- */
#define SG_L2_PER_CORE    L2_CACHE_THRESHOLD
#define SG_L3_PER_SLICE   L3_CACHE_THRESHOLD
/* hwloc 未初始化时（如 baseline 单进程路径）按 online CPU / 每 CCD 线程数推算切片数 */
#define SG_L3_SLICES()    ((g_num_l3_caches > 0) ? g_num_l3_caches : \
                           (int)((sysconf(_SC_NPROCESSORS_ONLN) + (cores_per_chiplet > 0 ? cores_per_chiplet : 1) - 1) \
                                 / (cores_per_chiplet > 0 ? cores_per_chiplet : 1)))
#define SG_L3_TOTAL()     ((uint64_t)SG_L3_SLICES() * SG_L3_PER_SLICE)

extern int chiplet_aware;
extern int chiplet_partition;
extern int cores_per_chiplet;
extern volatile int moss_sn_mode;
extern int extern_star_vj_mode;

extern void allocate_hashtable(hashtable_t ** ppht, uint32_t nbuckets, int nthreads);
extern int64_t probe_hashtable(hashtable_t * ht, relation_t * rel, void * output);
extern result_t * join_init_run(relation_t * relR, relation_t * relS, 
                                int64_t (*jf)(const relation_t * const, const relation_t * const, relation_t * const, void *), 
                                int nthreads);

/* =====================================================================
 * HWLOC O(1) Topology Routing Tables (Global Definitions)
 * =================================================================== */
int g_hwloc_initialized = 0;
int g_num_l3_caches = 0;
int g_threads_per_l3 = 0;
int g_l3_to_numa[MAX_L3_CACHES];
int g_cpu_to_l3[MAX_LOGICAL_CPUS];
int g_l3_to_cpu[MAX_L3_CACHES][MAX_THREADS_PER_L3];

static int64_t * sg_global_result_vec = NULL;
static int64_t * sg_chiplet_result_vec = NULL;
/* 方案1 新增：NUMA 内共享结果集（原子累加），位于"线程私有"与"全局"之间的中间层 */
static int64_t * sg_numa_result_vec = NULL;
static int64_t sg_groups_count = 1;
static int sg_use_global = 0;
static int sg_use_numa = 0;     /* 累加目标 = NUMA 共享向量 */
static int sg_chiplet_slots = 0;/* CCD 向量份数：普通模式=切片数，chiplet-partition=1（每进程只有本 CCD） */
/* CCD 向量槽位：chiplet-partition 下进程只拥有本 CCD 的一份，槽位恒为 0 */
#define SG_CCD_SLOT(id)  (chiplet_partition ? 0 : (id))
static int sg_numa_level = 0;   /* 收尾需要做 NUMA -> 全局 规约 */
static int sg_num_numa = 0;
/* [C2 FIX] 每个结果槽位占多少个 int64（按 64B 缓存行向上取整）。
   原实现步长 = sg_groups_count*8B，groups<8 时多个 CCD/NUMA 槽位落在同一条
   64B 缓存行，逐行原子累加会跨 CCD 伪共享（groups=1 时 8 个 CCD 挤 1 行）。 */
static size_t sg_slot_stride_i64 = 1;

int init_hwloc_topology(void) {
    if (g_hwloc_initialized) return g_num_l3_caches;
    hwloc_topology_t topology;
    if (hwloc_topology_init(&topology) != 0 || hwloc_topology_load(topology) != 0) {
        goto fallback;
    }
    g_num_l3_caches = 0; g_threads_per_l3 = 0; hwloc_obj_t obj = NULL;
    while ((obj = hwloc_get_next_obj_by_type(topology, HWLOC_OBJ_L3CACHE, obj)) != NULL) {
        if (g_num_l3_caches >= MAX_L3_CACHES) break;
        hwloc_obj_t numa_node = hwloc_get_ancestor_obj_by_type(topology, HWLOC_OBJ_NUMANODE, obj);
        int l3_numa_id = numa_node ? (int)numa_node->os_index : -1;
        hwloc_obj_t pu = NULL; int local_tid = 0; int first_pu = -1;
        while ((pu = hwloc_get_next_obj_inside_cpuset_by_type(topology, obj->cpuset, HWLOC_OBJ_PU, pu)) != NULL) {
            if (first_pu < 0) first_pu = (int)pu->os_index;
            if (pu->os_index < MAX_LOGICAL_CPUS && local_tid < MAX_THREADS_PER_L3) {
                g_cpu_to_l3[pu->os_index] = g_num_l3_caches;
                g_l3_to_cpu[g_num_l3_caches][local_tid] = pu->os_index;
                local_tid++;
            }
        }
        /* [C1-b FIX] 本机 hwloc 2.8 的 L3CACHE 对象没有 NUMANODE 祖先（probe 显示
           numa_ancestor=NULL），旧代码此时把 g_l3_to_numa 置 0，导致 chiplet-partition
           所有子进程都把内存绑到 node 0（实测 24 个子进程 99.9% 页在 N0，跨 socket
           访问把每线程周期数放大 2~7 倍）。改为用该 L3 cpuset 的首个 PU 反查 NUMA 节点。 */
        if (l3_numa_id < 0 && first_pu >= 0 && numa_available() >= 0) {
            int n = numa_node_of_cpu(first_pu);
            if (n >= 0) l3_numa_id = n;
        }
        if (l3_numa_id < 0) l3_numa_id = 0;
        g_l3_to_numa[g_num_l3_caches] = l3_numa_id;
        if (g_num_l3_caches == 0) g_threads_per_l3 = local_tid;
        g_num_l3_caches++;
    }
    hwloc_topology_destroy(topology);
    if (g_num_l3_caches > 0) { g_hwloc_initialized = 1; return g_num_l3_caches; }

fallback:
    g_threads_per_l3 = cores_per_chiplet;
    for (int i = 0; i < MAX_LOGICAL_CPUS; i++) {
        int virtual_chiplet = i / g_threads_per_l3; int local_tid = i % g_threads_per_l3;
        g_cpu_to_l3[i] = virtual_chiplet;
        if(virtual_chiplet < MAX_L3_CACHES) {
            g_l3_to_cpu[virtual_chiplet][local_tid] = i;
            g_l3_to_numa[virtual_chiplet] = numa_node_of_cpu(i) >= 0 ? numa_node_of_cpu(i) : 0;
        }
    }
    g_num_l3_caches = (sysconf(_SC_NPROCESSORS_ONLN) + g_threads_per_l3 - 1) / g_threads_per_l3;
    g_hwloc_initialized = 1;
    return g_num_l3_caches; 
}

static uint64_t get_vmpeak_kb(void) {
    FILE * f = fopen("/proc/self/status", "r"); uint64_t kb = 0; char line[256];
    if(!f) return 0;
    while(fgets(line, sizeof(line), f)) {
        if(sscanf(line, "VmPeak: %llu kB", (unsigned long long *) &kb) == 1) break;
    }
    fclose(f); return kb;
}

static inline void* safe_alloc_aligned(size_t size) {
    if (size == 0) { size = 64; }
    void *p = NULL;
    if(posix_memalign(&p, 64, size) != 0) { printf("FATAL: Memory allocation failed!\n"); exit(EXIT_FAILURE); }
    return p;
}

static void mt_build_ht(hashtable_t *ht, relation_t *rel, int32_t tid, int32_t nthreads, volatile uint8_t *locks) {
    int64_t num_rows = rel->num_tuples;
    int64_t chunk = num_rows / nthreads;
    int64_t begin = tid * chunk;
    int64_t end   = (tid == nthreads - 1) ? num_rows : begin + chunk;
    uint32_t mask = ht->num_buckets - 1; uint32_t skip = ht->skip_bits;

    for(int64_t i = begin; i < end; i++) {
        uint32_t idx = (rel->tuples[i].key >> skip) & mask;
        while (__sync_lock_test_and_set(&locks[idx], 1)) { while (locks[idx]) __asm__ __volatile__("pause"); }
        bucket_t *b = &ht->buckets[idx];
        while (b->count == BUCKET_SIZE) {
            if (b->next == NULL) b->next = (bucket_t*) calloc(1, sizeof(bucket_t));
            b = b->next;
        }
        b->tuples[(int)b->count] = rel->tuples[i]; b->count++;
        __sync_lock_release(&locks[idx]);
    }
}

/* =====================================================================
 * Variant 1: starjoin-npo 
 * =================================================================== */
typedef struct npo_arg_t {
    int32_t tid; int32_t nthreads; hashtable_t * htO; hashtable_t * htPS;
    relation_t  * relO; relation_t * relPS; star_relation_t * relL;
    volatile uint8_t * locksO; volatile uint8_t * locksPS;
    pthread_barrier_t * barrier; int64_t sum;
} npo_arg_t;

static void * npo_thread(void * param) {
    npo_arg_t * args = (npo_arg_t *) param; int rv;
    mt_build_ht(args->htO, args->relO, args->tid, args->nthreads, args->locksO);
    mt_build_ht(args->htPS, args->relPS, args->tid, args->nthreads, args->locksPS);
    BARRIER_ARRIVE(args->barrier, rv);

    int64_t chunkL = args->relL->num_tuples / args->nthreads;
    int64_t beginL = args->tid * chunkL;
    int64_t endL   = (args->tid == args->nthreads - 1) ? args->relL->num_tuples : beginL + chunkL;
    
    int64_t local_sum = 0; relation_t rel; tuple_t t;
    int64_t * local_result_vec = NULL;
    /* [C3 FIX] chiplet-partition 进程即一个 CCD，用线程私有结果集；共享单槽会退化成
       每行一次全局锁原子加（VJ 这类短 kernel 上被放大 5~6 倍）。 */
    if (!sg_use_global && (!chiplet_aware || chiplet_partition)) local_result_vec = calloc(sg_groups_count, sizeof(int64_t));

    int my_chiplet_id = 0, my_numaid = 0;
    if (chiplet_aware && g_hwloc_initialized) {
        int cpu_id = sched_getcpu(); if (cpu_id < 0 || cpu_id >= MAX_LOGICAL_CPUS) cpu_id = 0;
        my_chiplet_id = g_cpu_to_l3[cpu_id];
    }
    if (sg_use_numa) {   /* 方案1：线程私有集回收到本线程所在 NUMA 节点 */
        int cpu_id = sched_getcpu(); if (cpu_id < 0 || cpu_id >= MAX_LOGICAL_CPUS) cpu_id = 0;
        if (g_hwloc_initialized && my_chiplet_id >= 0 && my_chiplet_id < MAX_L3_CACHES)
            my_numaid = g_l3_to_numa[my_chiplet_id];
        else { my_numaid = numa_node_of_cpu(cpu_id); if (my_numaid < 0) my_numaid = 0; }
    }
    int64_t const_val = PAYLOAD_O - (PAYLOAD_L - PAYLOAD_PS);

    for(int64_t i = beginL; i < endL; i++) {
        int32_t kO = args->relL->tuples[i].fko; int32_t kPS = args->relL->tuples[i].fkps;
        t.key = kO; t.payload = 0; rel.tuples = &t; rel.num_tuples = 1;
        int o_hit = (probe_hashtable(args->htO, &rel, NULL) > 0);
        t.key = kPS; int ps_hit = (probe_hashtable(args->htPS, &rel, NULL) > 0);
        
        if(o_hit && ps_hit) {
            int64_t group_idx = (int64_t)(kO % extern_star_groups_O) * extern_star_groups_PS + (kPS % extern_star_groups_PS);
            if (sg_use_global) __sync_fetch_and_add(&sg_global_result_vec[group_idx], const_val);
            else if (chiplet_aware && !chiplet_partition) __sync_fetch_and_add(&sg_chiplet_result_vec[(size_t)SG_CCD_SLOT(my_chiplet_id) * sg_slot_stride_i64 + group_idx], const_val);
            else if (sg_use_numa) __sync_fetch_and_add(&sg_numa_result_vec[(size_t)my_numaid * sg_slot_stride_i64 + group_idx], const_val);
            else local_result_vec[group_idx] += const_val;
            local_sum += const_val;
        }
    }
    if (local_result_vec) {
        if (sg_numa_level && sg_numa_result_vec) {   /* 方案1：线程 -> NUMA */
            int64_t * nv = &sg_numa_result_vec[(size_t)my_numaid * sg_slot_stride_i64];
            for(int64_t g = 0; g < sg_groups_count; g++) { if (local_result_vec[g] != 0) __sync_fetch_and_add(&nv[g], local_result_vec[g]); }
        } else {                                      /* 无隔离标志：线程 -> 全局（旧行为） */
            for(int64_t g = 0; g < sg_groups_count; g++) { if (local_result_vec[g] != 0) __sync_fetch_and_add(&sg_global_result_vec[g], local_result_vec[g]); }
        }
        free(local_result_vec);
    }
    args->sum = local_sum; return 0;
}

/* =====================================================================
 * Variant 2: starjoin-vj 
 * =================================================================== */
/* [空间优化] starjoin-vj 的向量只用于"键是否存在"的存在性判定：
 *     build 写 vec[key] = payload，但 probe 只判 vec[key] != 0，
 *     payload 值从未被使用（聚合用的是常量 PAYLOAD_O-(PAYLOAD_L-PAYLOAD_PS)）。
 *   -> 用位图（1 bit/键）替代 int32（4 B/键），空间省 32 倍。
 *   可用 -DSTAR_VJ_BITMAP=0 回退做 A/B。 */
#ifndef STAR_VJ_BITMAP
#define STAR_VJ_BITMAP 1
#endif
#if STAR_VJ_BITMAP
  #define VJ_VEC_T            uint64_t
  #define VJ_VEC_ALLOC(n)     calloc(((size_t)(n) + 64) / 64, sizeof(uint64_t))
  #define VJ_VEC_BYTES(n)     ((((size_t)(n) + 64) / 64) * sizeof(uint64_t))
  /* [FIX 2026-11-06] 原实现用非原子 |= 写"64 键共享"的 bitmap 字，768 线程并发 build
   * 时后写覆盖先写（丢 update）-> starjoin-vj 输出基数每次少 10^2~10^3（单线程或
   * -DSTAR_VJ_BITMAP=0 回退即精确）。改为 relaxed 原子 OR，正确性与 int32 回退一致。 */
  #define VJ_VEC_SET(v, k)    __atomic_fetch_or(&(v)[(uint64_t)(k) >> 6], (1ULL << ((uint64_t)(k) & 63)), __ATOMIC_RELAXED)
  #define VJ_VEC_GET(v, k)    (((v)[(uint64_t)(k) >> 6] >> ((uint64_t)(k) & 63)) & 1ULL)
#else
  #define VJ_VEC_T            int32_t
  #define VJ_VEC_ALLOC(n)     calloc((size_t)(n) + 1, sizeof(int32_t))
  #define VJ_VEC_BYTES(n)     (((size_t)(n) + 1) * sizeof(int32_t))
  #define VJ_VEC_SET(v, k)    ((v)[(k)] = 1)
  #define VJ_VEC_GET(v, k)    ((v)[(k)])
#endif

typedef struct vj_arg_t {
    int32_t tid; int32_t nthreads; VJ_VEC_T *vecO; VJ_VEC_T *vecPS;
    relation_t * relO; relation_t * relPS; star_relation_t * relL;
    pthread_barrier_t * barrier; int64_t sum;
} vj_arg_t;

static void * vj_thread_row(void * param) {
    vj_arg_t * args = (vj_arg_t *) param; int rv;
    int64_t maxO = args->relO->num_tuples; int64_t maxPS = args->relPS->num_tuples;

    int64_t chunkO = maxO / args->nthreads;
    int64_t beginO = args->tid * chunkO; int64_t endO = (args->tid == args->nthreads - 1) ? maxO : beginO + chunkO;
    for(int64_t i = beginO; i < endO; i++) {
        int64_t k = args->relO->tuples[i].key;
        if (k >= 0 && k <= maxO) { VJ_VEC_SET(args->vecO, k); }
    }

    int64_t chunkPS = maxPS / args->nthreads;
    int64_t beginPS = args->tid * chunkPS; int64_t endPS = (args->tid == args->nthreads - 1) ? maxPS : beginPS + chunkPS;
    for(int64_t i = beginPS; i < endPS; i++) {
        int64_t k = args->relPS->tuples[i].key;
        if (k >= 0 && k <= maxPS) { VJ_VEC_SET(args->vecPS, k); }
    }

    BARRIER_ARRIVE(args->barrier, rv);

    int64_t chunkL = args->relL->num_tuples / args->nthreads;
    int64_t beginL = args->tid * chunkL; int64_t endL = (args->tid == args->nthreads - 1) ? args->relL->num_tuples : beginL + chunkL;
    
    int64_t local_sum = 0; 
    int64_t * local_result_vec = NULL;
    /* [C3 FIX] chiplet-partition 进程即一个 CCD，用线程私有结果集；共享单槽会退化成
       每行一次全局锁原子加（VJ 这类短 kernel 上被放大 5~6 倍）。 */
    if (!sg_use_global && (!chiplet_aware || chiplet_partition)) local_result_vec = calloc(sg_groups_count, sizeof(int64_t));

    int my_chiplet_id = 0, my_numaid = 0;
    if (chiplet_aware && g_hwloc_initialized) {
        int cpu_id = sched_getcpu(); if (cpu_id < 0 || cpu_id >= MAX_LOGICAL_CPUS) cpu_id = 0;
        my_chiplet_id = g_cpu_to_l3[cpu_id];
    }
    if (sg_use_numa) {   /* 方案1：线程私有集回收到本线程所在 NUMA 节点 */
        int cpu_id = sched_getcpu(); if (cpu_id < 0 || cpu_id >= MAX_LOGICAL_CPUS) cpu_id = 0;
        if (g_hwloc_initialized && my_chiplet_id >= 0 && my_chiplet_id < MAX_L3_CACHES)
            my_numaid = g_l3_to_numa[my_chiplet_id];
        else { my_numaid = numa_node_of_cpu(cpu_id); if (my_numaid < 0) my_numaid = 0; }
    }
    int64_t const_val = PAYLOAD_O - (PAYLOAD_L - PAYLOAD_PS);

    for(int64_t i = beginL; i < endL; i++) {
        int32_t kO = args->relL->tuples[i].fko; int32_t kPS = args->relL->tuples[i].fkps;
        if(kO >= 1 && kO <= maxO && kPS >= 1 && kPS <= maxPS && VJ_VEC_GET(args->vecO, kO) != 0 && VJ_VEC_GET(args->vecPS, kPS) != 0) {
            int64_t group_idx = (int64_t)(kO % extern_star_groups_O) * extern_star_groups_PS + (kPS % extern_star_groups_PS);
            if (sg_use_global) __sync_fetch_and_add(&sg_global_result_vec[group_idx], const_val);
            else if (chiplet_aware && !chiplet_partition) __sync_fetch_and_add(&sg_chiplet_result_vec[(size_t)SG_CCD_SLOT(my_chiplet_id) * sg_slot_stride_i64 + group_idx], const_val);
            else if (sg_use_numa) __sync_fetch_and_add(&sg_numa_result_vec[(size_t)my_numaid * sg_slot_stride_i64 + group_idx], const_val);
            else local_result_vec[group_idx] += const_val;
            local_sum += const_val;
        }
    }
    if (local_result_vec) {
        if (sg_numa_level && sg_numa_result_vec) {   /* 方案1：线程 -> NUMA */
            int64_t * nv = &sg_numa_result_vec[(size_t)my_numaid * sg_slot_stride_i64];
            for(int64_t g = 0; g < sg_groups_count; g++) { if (local_result_vec[g] != 0) __sync_fetch_and_add(&nv[g], local_result_vec[g]); }
        } else {                                      /* 无隔离标志：线程 -> 全局（旧行为） */
            for(int64_t g = 0; g < sg_groups_count; g++) { if (local_result_vec[g] != 0) __sync_fetch_and_add(&sg_global_result_vec[g], local_result_vec[g]); }
        }
        free(local_result_vec);
    }
    args->sum = local_sum; return 0;
}

static void * vj_thread_vec(void * param) {
    vj_arg_t * args = (vj_arg_t *) param; int rv;
    int64_t maxO = args->relO->num_tuples; int64_t maxPS = args->relPS->num_tuples;

    int64_t chunkO = maxO / args->nthreads;
    int64_t beginO = args->tid * chunkO; int64_t endO = (args->tid == args->nthreads - 1) ? maxO : beginO + chunkO;
    for(int64_t i = beginO; i < endO; i++) {
        int64_t k = args->relO->tuples[i].key;
        if (k >= 0 && k <= maxO) { VJ_VEC_SET(args->vecO, k); }
    }

    int64_t chunkPS = maxPS / args->nthreads;
    int64_t beginPS = args->tid * chunkPS; int64_t endPS = (args->tid == args->nthreads - 1) ? maxPS : beginPS + chunkPS;
    for(int64_t i = beginPS; i < endPS; i++) {
        int64_t k = args->relPS->tuples[i].key;
        if (k >= 0 && k <= maxPS) { VJ_VEC_SET(args->vecPS, k); }
    }

    BARRIER_ARRIVE(args->barrier, rv);

    int64_t chunkL = args->relL->num_tuples / args->nthreads;
    int64_t beginL = args->tid * chunkL; int64_t endL = (args->tid == args->nthreads - 1) ? args->relL->num_tuples : beginL + chunkL;
    
    int64_t local_sum = 0; 
    int64_t * local_result_vec = NULL;
    /* [C3 FIX] chiplet-partition 进程即一个 CCD，用线程私有结果集；共享单槽会退化成
       每行一次全局锁原子加（VJ 这类短 kernel 上被放大 5~6 倍）。 */
    if (!sg_use_global && (!chiplet_aware || chiplet_partition)) local_result_vec = calloc(sg_groups_count, sizeof(int64_t));

    int my_chiplet_id = 0, my_numaid = 0;
    if (chiplet_aware && g_hwloc_initialized) {
        int cpu_id = sched_getcpu(); if (cpu_id < 0 || cpu_id >= MAX_LOGICAL_CPUS) cpu_id = 0;
        my_chiplet_id = g_cpu_to_l3[cpu_id];
    }
    if (sg_use_numa) {   /* 方案1：线程私有集回收到本线程所在 NUMA 节点 */
        int cpu_id = sched_getcpu(); if (cpu_id < 0 || cpu_id >= MAX_LOGICAL_CPUS) cpu_id = 0;
        if (g_hwloc_initialized && my_chiplet_id >= 0 && my_chiplet_id < MAX_L3_CACHES)
            my_numaid = g_l3_to_numa[my_chiplet_id];
        else { my_numaid = numa_node_of_cpu(cpu_id); if (my_numaid < 0) my_numaid = 0; }
    }
    
    int64_t const_val = PAYLOAD_O - (PAYLOAD_L - PAYLOAD_PS);
    const size_t VEC_LEN = 1024; uint32_t active_idx[VEC_LEN];

    for(int64_t block_start = beginL; block_start < endL; block_start += VEC_LEN) {
        size_t length = (endL - block_start < VEC_LEN) ? (endL - block_start) : VEC_LEN;
        size_t active_count = length;

        _Pragma("GCC ivdep")
        for (size_t i = 0; i < length; ++i) { active_idx[i] = i; }

        size_t new_active_count = 0;
        _Pragma("GCC ivdep")
        for (size_t k = 0; k < active_count; ++k) {
            uint32_t local_i = active_idx[k]; int32_t kO = args->relL->tuples[block_start + local_i].fko;
            if (kO >= 1 && kO <= maxO && VJ_VEC_GET(args->vecO, kO) != 0) { active_idx[new_active_count++] = local_i; }
        }
        active_count = new_active_count; if (active_count == 0) continue; 

        new_active_count = 0;
        _Pragma("GCC ivdep")
        for (size_t k = 0; k < active_count; ++k) {
            uint32_t local_i = active_idx[k]; int32_t kPS = args->relL->tuples[block_start + local_i].fkps;
            if (kPS >= 1 && kPS <= maxPS && VJ_VEC_GET(args->vecPS, kPS) != 0) { active_idx[new_active_count++] = local_i; }
        }
        active_count = new_active_count; if (active_count == 0) continue;

        _Pragma("GCC ivdep")
        for (size_t k = 0; k < active_count; ++k) {
            uint32_t local_i = active_idx[k];
            int32_t kO = args->relL->tuples[block_start + local_i].fko;
            int32_t kPS = args->relL->tuples[block_start + local_i].fkps;
            int64_t group_idx = (int64_t)(kO % extern_star_groups_O) * extern_star_groups_PS + (kPS % extern_star_groups_PS);

            if (sg_use_global) __sync_fetch_and_add(&sg_global_result_vec[group_idx], const_val);
            else if (chiplet_aware && !chiplet_partition) __sync_fetch_and_add(&sg_chiplet_result_vec[(size_t)SG_CCD_SLOT(my_chiplet_id) * sg_slot_stride_i64 + group_idx], const_val);
            else if (sg_use_numa) __sync_fetch_and_add(&sg_numa_result_vec[(size_t)my_numaid * sg_slot_stride_i64 + group_idx], const_val);
            else local_result_vec[group_idx] += const_val;
            local_sum += const_val;
        }
    }
    
    if (local_result_vec) {
        if (sg_numa_level && sg_numa_result_vec) {   /* 方案1：线程 -> NUMA */
            int64_t * nv = &sg_numa_result_vec[(size_t)my_numaid * sg_slot_stride_i64];
            for(int64_t g = 0; g < sg_groups_count; g++) { if (local_result_vec[g] != 0) __sync_fetch_and_add(&nv[g], local_result_vec[g]); }
        } else {                                      /* 无隔离标志：线程 -> 全局（旧行为） */
            for(int64_t g = 0; g < sg_groups_count; g++) { if (local_result_vec[g] != 0) __sync_fetch_and_add(&sg_global_result_vec[g], local_result_vec[g]); }
        }
        free(local_result_vec);
    }
    args->sum = local_sum; return 0;
}

/* =====================================================================
 * Variant 3: starjoin-pro 
 * =================================================================== */
static int32_t * g_radix_t1_fkps = NULL;
static int32_t * g_radix_t1_pay  = NULL;
static int64_t volatile g_radix_atom_cur = 0;
static uint64_t volatile g_radix_mat_write_usec = 0;

typedef struct {
    int tid; int nthreads;
    relation_t *O_std; relation_t *relO; relation_t *L_std; star_relation_t *relL;
    relation_t *PS_std; relation_t *relPS; relation_t *Temp_std; int64_t final_nres;
} pro_prep_arg_t;

static void * pro_prep_thread(void * param) {
    pro_prep_arg_t *args = (pro_prep_arg_t *) param;
    if (args->O_std) {
        int64_t chunk = args->relO->num_tuples / args->nthreads;
        int64_t begin = args->tid * chunk; int64_t end = (args->tid == args->nthreads - 1) ? args->relO->num_tuples : begin + chunk;
        memcpy(args->O_std->tuples + begin, args->relO->tuples + begin, (end - begin) * sizeof(tuple_t));
    }
    if (args->L_std) {
        int64_t chunk = args->relL->num_tuples / args->nthreads;
        int64_t begin = args->tid * chunk; int64_t end = (args->tid == args->nthreads - 1) ? args->relL->num_tuples : begin + chunk;
        for (int64_t i = begin; i < end; i++) {
            args->L_std->tuples[i].key = args->relL->tuples[i].fko;
            args->L_std->tuples[i].payload = args->relL->tuples[i].fkps; 
        }
    }
    if (args->PS_std) {
        int64_t chunk = args->relPS->num_tuples / args->nthreads;
        int64_t begin = args->tid * chunk; int64_t end = (args->tid == args->nthreads - 1) ? args->relPS->num_tuples : begin + chunk;
        memcpy(args->PS_std->tuples + begin, args->relPS->tuples + begin, (end - begin) * sizeof(tuple_t));
    }
    if (args->Temp_std) {
        int64_t chunk = args->final_nres / args->nthreads;
        int64_t begin = args->tid * chunk; int64_t end = (args->tid == args->nthreads - 1) ? args->final_nres : begin + chunk;
        for (int64_t i = begin; i < end; i++) {
            args->Temp_std->tuples[i].key = g_radix_t1_fkps[i];
            args->Temp_std->tuples[i].payload = g_radix_t1_pay[i];
        }
    }
    return NULL;
}

static int64_t radix_mat_L_O(const relation_t * const R, const relation_t * const S, relation_t * const tmpR, void * output) {
    if (R->num_tuples == 0 || S->num_tuples == 0) return 0;   /* M2: NEXT_POW_2(0)/0-size alloc */
    (void) output; (void) tmpR;
    int * next, * bucket; const uint32_t numR = R->num_tuples; uint32_t N = numR;
    N--; N |= N >> 1; N |= N >> 2; N |= N >> 4; N |= N >> 8; N |= N >> 16; N++;
    const uint32_t MASK = (N-1) << (NUM_RADIX_BITS);

    next = (int*) safe_alloc_aligned(sizeof(int) * numR); bucket = (int*) calloc(N, sizeof(int));
    const tuple_t * const Rtuples = R->tuples;
    for(uint32_t i=0; i < numR; ){
        uint32_t idx = (((R->tuples[i].key) & MASK) >> NUM_RADIX_BITS);
        next[i] = bucket[idx]; bucket[idx] = ++i;     
    }
    const tuple_t * const Stuples = S->tuples; const uint32_t numS = S->num_tuples;
    int64_t local_matches = 0;
    for(uint32_t i=0; i < numS; i++ ){
        uint32_t idx = (((Stuples[i].key) & MASK) >> NUM_RADIX_BITS);
        for(int hit = bucket[idx]; hit > 0; hit = next[hit-1]){
            if(Stuples[i].key == Rtuples[hit-1].key) local_matches++;
        }
    }
    
    int64_t base = __sync_fetch_and_add(&g_radix_atom_cur, local_matches);
    struct timeval t_m1, t_m2; gettimeofday(&t_m1, NULL);

    for(uint32_t i=0; i < numS; i++ ){
        uint32_t idx = (((Stuples[i].key) & MASK) >> NUM_RADIX_BITS);
        for(int hit = bucket[idx]; hit > 0; hit = next[hit-1]){
            if(Stuples[i].key == Rtuples[hit-1].key){
                int32_t group_O = Stuples[i].key % extern_star_groups_O;
                int32_t val = PAYLOAD_O - PAYLOAD_L;
                g_radix_t1_fkps[base] = Stuples[i].payload; 
                g_radix_t1_pay[base]  = (group_O << 16) | (val & 0xFFFF);
                base++;
            }
        }
    }
    gettimeofday(&t_m2, NULL);
    __sync_fetch_and_add(&g_radix_mat_write_usec, (t_m2.tv_sec - t_m1.tv_sec)*1000000ULL + (t_m2.tv_usec - t_m1.tv_usec));
    free(bucket); free(next); return local_matches;
}

static int64_t radix_mat_Temp_PS(const relation_t * const R, const relation_t * const S, relation_t * const tmpR, void * output) {
    if (R->num_tuples == 0 || S->num_tuples == 0) return 0;   /* M2: NEXT_POW_2(0)/0-size alloc */
    (void) output; (void) tmpR;
    int * next, * bucket; const uint32_t numR = R->num_tuples; uint32_t N = numR;
    N--; N |= N >> 1; N |= N >> 2; N |= N >> 4; N |= N >> 8; N |= N >> 16; N++;
    const uint32_t MASK = (N-1) << (NUM_RADIX_BITS);

    next = (int*) safe_alloc_aligned(sizeof(int) * numR); bucket = (int*) calloc(N, sizeof(int));
    const tuple_t * const Rtuples = R->tuples;
    for(uint32_t i=0; i < numR; ){
        uint32_t idx = (((R->tuples[i].key) & MASK) >> NUM_RADIX_BITS);
        next[i] = bucket[idx]; bucket[idx] = ++i;     
    }
    const tuple_t * const Stuples = S->tuples; const uint32_t numS = S->num_tuples;
    
    int64_t local_payload_sum = 0;
    int64_t * local_result_vec = NULL;
    /* [C3 FIX] chiplet-partition 进程即一个 CCD，用线程私有结果集；共享单槽会退化成
       每行一次全局锁原子加（VJ 这类短 kernel 上被放大 5~6 倍）。 */
    if (!sg_use_global && (!chiplet_aware || chiplet_partition)) local_result_vec = calloc(sg_groups_count, sizeof(int64_t));

    int my_chiplet_id = 0, my_numaid = 0;
    if (chiplet_aware && g_hwloc_initialized) {
        int cpu_id = sched_getcpu(); if (cpu_id < 0 || cpu_id >= MAX_LOGICAL_CPUS) cpu_id = 0;
        my_chiplet_id = g_cpu_to_l3[cpu_id];
    }
    if (sg_use_numa) {   /* 方案1：线程私有集回收到本线程所在 NUMA 节点 */
        int cpu_id = sched_getcpu(); if (cpu_id < 0 || cpu_id >= MAX_LOGICAL_CPUS) cpu_id = 0;
        if (g_hwloc_initialized && my_chiplet_id >= 0 && my_chiplet_id < MAX_L3_CACHES)
            my_numaid = g_l3_to_numa[my_chiplet_id];
        else { my_numaid = numa_node_of_cpu(cpu_id); if (my_numaid < 0) my_numaid = 0; }
    }

    for(uint32_t i=0; i < numS; i++ ){
        uint32_t idx = (((Stuples[i].key) & MASK) >> NUM_RADIX_BITS);
        for(int hit = bucket[idx]; hit > 0; hit = next[hit-1]){
            if(Stuples[i].key == Rtuples[hit-1].key){
                int64_t group_idx = (int64_t)((Stuples[i].payload >> 16) & 0xFFFF) * extern_star_groups_PS + (Stuples[i].key % extern_star_groups_PS);
                int32_t val = (Stuples[i].payload & 0xFFFF) + PAYLOAD_PS;

                if (sg_use_global) __sync_fetch_and_add(&sg_global_result_vec[group_idx], val);
                else if (chiplet_aware && !chiplet_partition) __sync_fetch_and_add(&sg_chiplet_result_vec[(size_t)SG_CCD_SLOT(my_chiplet_id) * sg_slot_stride_i64 + group_idx], val);
                else if (sg_use_numa) __sync_fetch_and_add(&sg_numa_result_vec[(size_t)my_numaid * sg_slot_stride_i64 + group_idx], val);
                else local_result_vec[group_idx] += val;
                local_payload_sum += val;
            }
        }
    }
    
    if (local_result_vec) {
        if (sg_numa_level && sg_numa_result_vec) {   /* 方案1：线程 -> NUMA */
            int64_t * nv = &sg_numa_result_vec[(size_t)my_numaid * sg_slot_stride_i64];
            for(int64_t g = 0; g < sg_groups_count; g++) { if (local_result_vec[g] != 0) __sync_fetch_and_add(&nv[g], local_result_vec[g]); }
        } else {                                      /* 无隔离标志：线程 -> 全局（旧行为） */
            for(int64_t g = 0; g < sg_groups_count; g++) { if (local_result_vec[g] != 0) __sync_fetch_and_add(&sg_global_result_vec[g], local_result_vec[g]); }
        }
        free(local_result_vec);
    }
    free(bucket); free(next); return local_payload_sum;
}

/* =====================================================================
 * Common driver
 * =================================================================== */
static result_t * starjoin_run(int variant, star_relation_t *relL, relation_t *relO, relation_t *relPS, int nthreads) {
    uint64_t hash_bytes = 0, vec_bytes = 0, mat_bytes = 0; int64_t sum = 0;
    int64_t nL = relL->num_tuples; int64_t nO = relO->num_tuples; int64_t nPS = relPS->num_tuples;
    double t_pure = 0.0, t_write = 0.0, t_prep = 0.0, t_wrapper_prep = 0.0;
    double t_alloc = 0.0, t_create = 0.0, t_join = 0.0, t_free = 0.0, t_reduce = 0.0;
#define TVDIFF(A,B) (((B).tv_sec-(A).tv_sec) + ((B).tv_usec-(A).tv_usec)/1000000.0)

    pthread_t tid[nthreads]; pthread_attr_t attr; pthread_barrier_t barrier; cpu_set_t set; int i, rv;
    rv = pthread_barrier_init(&barrier, NULL, nthreads);
    if(rv != 0) { printf("Couldn't create the barrier\n"); exit(EXIT_FAILURE); }
    pthread_attr_init(&attr);
    pthread_attr_setstacksize(&attr, (size_t)2 * 1024 * 1024);   /* [空间优化] 默认 8MB x 768 = 6 GiB 虚拟空间 */

    /* [CRITICAL FIX]: Dynamic Sandbox Extraction
     * 继承父进程(main.c)通过 sched_setaffinity 配置的严格掩码池，防止 768 个线程全部越狱堆叠到前 32 个核上。
     */
    cpu_set_t process_mask; CPU_ZERO(&process_mask);
    sched_getaffinity(0, sizeof(cpu_set_t), &process_mask);
    int available_cpus[MAX_LOGICAL_CPUS]; int num_available = 0;
    for (int c = 0; c < MAX_LOGICAL_CPUS; c++) {
        if (CPU_ISSET(c, &process_mask)) available_cpus[num_available++] = c;
    }

    int num_numa = numa_num_configured_nodes(); if (num_numa <= 0) num_numa = 16;
    sg_groups_count = (int64_t)extern_star_groups_O * extern_star_groups_PS;
    uint64_t mem_footprint = sg_groups_count * sizeof(int64_t);
    /* [C2 FIX] 结果槽位步长按 64B 缓存行填充（groups>=8 时本就是整数倍，不增加开销） */
    uint64_t slot_stride_bytes = (mem_footprint + 63ULL) & ~63ULL;
    if (slot_stride_bytes < 64ULL) slot_stride_bytes = 64ULL;
    sg_slot_stride_i64 = (size_t)(slot_stride_bytes / sizeof(int64_t));

    /* ---------------- 结果集路由决策（三方案） ----------------
     *  方案1 --numa-aware             : 线程私有(默认) --超限--> NUMA 共享 --> 全局
     *  方案2 --chiplet-aware -c N     : CCD 共享(默认)  --超单块L3--> NUMA 共享 --> 全局
     *  方案3 --chiplet-partition -c N : CCD 共享        --超限--> 全局（进程内仅本 CCD，跳过 NUMA 合并）
     *  无隔离标志                     : 线程私有 --超限--> 全局（保持旧行为）
     * 判据（按方案文档）：
     *   方案1 —— "线程私有结果集总和 > L3 总容量" 才降级
     *   方案2/3 —— "CCD 共享结果集 > 单块 L3"   才降级
     * ------------------------------------------------------- */
    uint64_t l3_total = SG_L3_TOTAL();
    uint64_t ccd_threads = (uint64_t)(cores_per_chiplet > 0 ? cores_per_chiplet : 1);
    /* SN 模式下每个 NUMA/CCD 子进程只知道自己那部分线程，但"线程私有集总和"的判据
       要看全机（各子进程求和），否则会低估 1/num_nodes 而永不降级 */
    uint64_t threads_for_sum = moss_sn_mode ? (uint64_t)sysconf(_SC_NPROCESSORS_ONLN) : (uint64_t)nthreads;
    uint64_t private_total = mem_footprint * threads_for_sum;
    uint64_t ccd_footprint = mem_footprint * ccd_threads;
    uint64_t numa_footprint = private_total / (uint64_t)(num_numa > 0 ? num_numa : 1);

    sg_use_global = 0; sg_use_numa = 0; sg_numa_level = 0;
    if (chiplet_partition) {
        /* 方案3：进程内只有本 CCD —— 默认线程私有结果集（进程即 CCD，不需要共享向量）；
           超单块 L3 时直接退到全局（无 NUMA 层可退） */
        if (ccd_footprint > SG_L3_PER_SLICE || ccd_footprint > l3_total) sg_use_global = 1;
    } else if (chiplet_aware) {
        /* 方案2：CCD 共享为默认；超单块 L3 -> NUMA 共享；连 L3 总容量都超 -> 全局 */
        if (ccd_footprint > l3_total)             sg_use_global = 1;
        else if (ccd_footprint > SG_L3_PER_SLICE) sg_use_numa = 1;
    } else if (moss_sn_mode) {
        if (numa_footprint > l3_total)            sg_use_global = 1;
        else if (private_total > l3_total)        sg_use_numa = 1;
    } else {
        if (mem_footprint > SG_L2_PER_CORE || ccd_footprint > SG_L3_PER_SLICE) sg_use_global = 1;
    }
    if (sg_use_numa && !sg_use_global) sg_numa_level = 1;

    sg_global_result_vec = safe_alloc_aligned(mem_footprint);
    memset(sg_global_result_vec, 0, mem_footprint);
    
    int64_t *numa_sums = NULL;
    if (!sg_use_global && chiplet_aware) {
        /* 方案3 内存优化：chiplet-partition 每个子进程只服务一个 CCD，只需 1 份向量；
           原先按 g_num_l3_caches(24) 份分配，24 个子进程各浪费 23 份 */
        sg_chiplet_slots = chiplet_partition ? 1 : g_num_l3_caches;
        if (sg_chiplet_slots < 1) sg_chiplet_slots = 1;
        sg_chiplet_result_vec = safe_alloc_aligned((size_t)sg_chiplet_slots * slot_stride_bytes);
        memset(sg_chiplet_result_vec, 0, (size_t)sg_chiplet_slots * slot_stride_bytes);
        if (!chiplet_partition) {   /* 方案2 需要 NUMA 中间层；方案3 直接到全局 */
            numa_sums = safe_alloc_aligned((size_t)num_numa * slot_stride_bytes);
            memset(numa_sums, 0, (size_t)num_numa * slot_stride_bytes);
        }
    }
    if (sg_numa_level) {            /* 方案1：NUMA 内共享结果集（原子累加） */
        sg_num_numa = num_numa;
        sg_numa_result_vec = safe_alloc_aligned((size_t)num_numa * slot_stride_bytes);
        memset(sg_numa_result_vec, 0, (size_t)num_numa * slot_stride_bytes);
    }

    {   /* 路由可观测性：跑批时可直接从 stdout 核对走了哪条路 */
        const char *rname = sg_use_global ? "GLOBAL"
                          : sg_use_numa   ? "NUMA_SHARED"
                          : chiplet_aware ? "CCD_SHARED"
                          : chiplet_partition ? "CCD_LOCAL_THREAD_PRIVATE" : "THREAD_PRIVATE";
        double ccd_alloc_mb = (double)sg_chiplet_slots * slot_stride_bytes / 1048576.0;
        fprintf(stdout, "[SG ROUTE] %s | set=%.3fMB private_sum=%.3fMB ccd_set=%.3fMB numa_set=%.3fMB ccd_vec_alloc=%.3fMB(%dx)"
                        " | L2=%.1fMB L3_slice=%.1fMB L3_total=%.1fMB | threads=%d numa_nodes=%d%s\n",
                rname,
                mem_footprint/1048576.0, private_total/1048576.0, ccd_footprint/1048576.0, numa_footprint/1048576.0,
                ccd_alloc_mb, sg_chiplet_slots,
                SG_L2_PER_CORE/1048576.0, SG_L3_PER_SLICE/1048576.0, l3_total/1048576.0,
                nthreads, num_numa,
                chiplet_partition ? " [chiplet-partition: CCD->GLOBAL, skip NUMA merge]" : "");
        fflush(stdout);
    }

    struct timeval start, end; gettimeofday(&start, NULL);

    if(variant == 0) {
        uint32_t nbucketsO = (uint32_t)(nO / BUCKET_SIZE); if(nbucketsO < 1) nbucketsO = 1;
        hashtable_t * htO; allocate_hashtable(&htO, nbucketsO, nthreads);
        uint32_t nbucketsPS = (uint32_t)(nPS / BUCKET_SIZE); if(nbucketsPS < 1) nbucketsPS = 1;
        hashtable_t * htPS; allocate_hashtable(&htPS, nbucketsPS, nthreads);

        volatile uint8_t * locksO = (uint8_t *) calloc(htO->num_buckets, sizeof(uint8_t));
        volatile uint8_t * locksPS = (uint8_t *) calloc(htPS->num_buckets, sizeof(uint8_t));
        hash_bytes = (uint64_t)(htO->num_buckets + htPS->num_buckets) * sizeof(bucket_t);
        npo_arg_t args[nthreads];

        struct timeval c_start, c_end, c_mid, a0; gettimeofday(&a0, NULL);
        t_alloc = TVDIFF(start, a0);                    /* 哈希表分配 + memset */
        gettimeofday(&c_start, NULL);
        for(i = 0; i < nthreads; i++) {
            CPU_ZERO(&set); 
            if(num_available > 1) CPU_SET(available_cpus[i % num_available], &set); 
            else CPU_SET(get_cpu_id(i), &set);
            pthread_attr_setaffinity_np(&attr, sizeof(cpu_set_t), &set);

            args[i].tid = i; args[i].nthreads = nthreads; args[i].htO = htO; args[i].htPS = htPS;
            args[i].relO = relO; args[i].relPS = relPS; args[i].relL = relL;
            args[i].locksO = locksO; args[i].locksPS = locksPS; args[i].barrier = &barrier; args[i].sum = 0;
            pthread_create(&tid[i], &attr, npo_thread, (void *) &args[i]);
        }
        gettimeofday(&c_mid, NULL); t_create = TVDIFF(c_start, c_mid);
        for(i = 0; i < nthreads; i++) { pthread_join(tid[i], NULL); }
        
        gettimeofday(&c_end, NULL); t_join = TVDIFF(c_mid, c_end);
        t_pure = (c_end.tv_sec - c_start.tv_sec) + (c_end.tv_usec - c_start.tv_usec) / 1000000.0;
        { struct timeval f0, f1; gettimeofday(&f0, NULL);
          free(htO->buckets); free(htO); free(htPS->buckets); free(htPS); free((void*)locksO); free((void*)locksPS);
          gettimeofday(&f1, NULL); t_free = TVDIFF(f0, f1); }
    }
    else if(variant == 1) {
        VJ_VEC_T * vecO = (VJ_VEC_T *) VJ_VEC_ALLOC(nO);
        VJ_VEC_T * vecPS = (VJ_VEC_T *) VJ_VEC_ALLOC(nPS);
        vec_bytes = (uint64_t)VJ_VEC_BYTES(nO) + (uint64_t)VJ_VEC_BYTES(nPS);
        vj_arg_t args[nthreads];
        
        struct timeval c_start, c_end, c_mid, a0; gettimeofday(&a0, NULL);
        t_alloc = TVDIFF(start, a0);                    /* 向量分配 + calloc */
        gettimeofday(&c_start, NULL);
        void* (*kernel_func)(void*) = (extern_star_vj_mode == 1) ? vj_thread_vec : vj_thread_row;

        for(i = 0; i < nthreads; i++) {
            CPU_ZERO(&set); 
            if(num_available > 1) CPU_SET(available_cpus[i % num_available], &set); 
            else CPU_SET(get_cpu_id(i), &set);
            pthread_attr_setaffinity_np(&attr, sizeof(cpu_set_t), &set);

            args[i].tid = i; args[i].nthreads = nthreads; args[i].vecO = vecO; args[i].vecPS = vecPS;
            args[i].relO = relO; args[i].relPS = relPS; args[i].relL = relL; args[i].barrier = &barrier; args[i].sum = 0;
            pthread_create(&tid[i], &attr, kernel_func, (void *) &args[i]);
        }
        gettimeofday(&c_mid, NULL); t_create = TVDIFF(c_start, c_mid);
        for(i = 0; i < nthreads; i++) { pthread_join(tid[i], NULL); }
        
        gettimeofday(&c_end, NULL); t_join = TVDIFF(c_mid, c_end);
        t_pure = (c_end.tv_sec - c_start.tv_sec) + (c_end.tv_usec - c_start.tv_usec) / 1000000.0;
        { struct timeval f0, f1; gettimeofday(&f0, NULL);
          free(vecO); free(vecPS);
          gettimeofday(&f1, NULL); t_free = TVDIFF(f0, f1); }
    }
    else {
        struct timeval w_start, w_end; gettimeofday(&w_start, NULL);

        int32_t * temp_fkps = (int32_t *) safe_alloc_aligned(nL * sizeof(int32_t));
        int32_t * temp_pay  = (int32_t *) safe_alloc_aligned(nL * sizeof(int32_t));
        mat_bytes = (uint64_t) nL * (sizeof(int32_t) + sizeof(int32_t)); hash_bytes = mat_bytes;

        relation_t O_standard; O_standard.num_tuples = nO; O_standard.tuples = safe_alloc_aligned(nO * sizeof(tuple_t) + RELATION_PADDING);
        relation_t L_standard; L_standard.num_tuples = nL; L_standard.tuples = safe_alloc_aligned(nL * sizeof(tuple_t) + RELATION_PADDING);
        relation_t PS_standard; PS_standard.num_tuples = nPS; PS_standard.tuples = safe_alloc_aligned(nPS * sizeof(tuple_t) + RELATION_PADDING);
        { struct timeval a0; gettimeofday(&a0, NULL); t_alloc += TVDIFF(w_start, a0); }

        pro_prep_arg_t prep_args[nthreads];
        for(i = 0; i < nthreads; i++) {
            CPU_ZERO(&set); 
            if(num_available > 1) CPU_SET(available_cpus[i % num_available], &set); 
            else CPU_SET(get_cpu_id(i), &set);
            pthread_attr_setaffinity_np(&attr, sizeof(cpu_set_t), &set);

            prep_args[i].tid = i; prep_args[i].nthreads = nthreads;
            prep_args[i].O_std = &O_standard; prep_args[i].relO = relO;
            prep_args[i].L_std = &L_standard; prep_args[i].relL = relL;
            prep_args[i].PS_std = &PS_standard; prep_args[i].relPS = relPS;
            prep_args[i].Temp_std = NULL; 
            pthread_create(&tid[i], &attr, pro_prep_thread, &prep_args[i]);
        }
        struct timeval pc_mid; gettimeofday(&pc_mid, NULL);
        t_create += TVDIFF(w_start, pc_mid) - t_alloc;   /* 近似：create 段 */
        for(i = 0; i < nthreads; i++) pthread_join(tid[i], NULL);
        gettimeofday(&w_end, NULL); t_wrapper_prep = (w_end.tv_sec - w_start.tv_sec) + (w_end.tv_usec - w_start.tv_usec) / 1000000.0;
        t_join += TVDIFF(pc_mid, w_end);

        g_radix_t1_fkps = temp_fkps; g_radix_t1_pay = temp_pay; g_radix_atom_cur = 0; g_radix_mat_write_usec = 0;

        struct timeval s1_start, s1_end; gettimeofday(&s1_start, NULL);
        result_t * stage1_res = join_init_run(&O_standard, &L_standard, radix_mat_L_O, nthreads);
        gettimeofday(&s1_end, NULL); double t_stage1_total = (s1_end.tv_sec - s1_start.tv_sec) + (s1_end.tv_usec - s1_start.tv_usec) / 1000000.0;
#ifdef JOIN_RESULT_MATERIALIZE
        if (stage1_res->resultlist) free(stage1_res->resultlist);
#endif
        free(stage1_res); free(O_standard.tuples); free(L_standard.tuples);

        int64_t final_nres = g_radix_atom_cur;
        
        struct timeval p_start, p_end; gettimeofday(&p_start, NULL);
        relation_t Temp_standard; Temp_standard.num_tuples = final_nres;
        Temp_standard.tuples = safe_alloc_aligned(final_nres * sizeof(tuple_t) + RELATION_PADDING);
        
        for(i = 0; i < nthreads; i++) {
            CPU_ZERO(&set); 
            if(num_available > 1) CPU_SET(available_cpus[i % num_available], &set); 
            else CPU_SET(get_cpu_id(i), &set);
            pthread_attr_setaffinity_np(&attr, sizeof(cpu_set_t), &set);

            prep_args[i].O_std = NULL; prep_args[i].L_std = NULL; prep_args[i].PS_std = NULL;
            prep_args[i].Temp_std = &Temp_standard; prep_args[i].final_nres = final_nres;
            pthread_create(&tid[i], &attr, pro_prep_thread, &prep_args[i]);
        }
        for(i = 0; i < nthreads; i++) pthread_join(tid[i], NULL);
        gettimeofday(&p_end, NULL); t_prep = (p_end.tv_sec - p_start.tv_sec) + (p_end.tv_usec - p_start.tv_usec) / 1000000.0;

        struct timeval s2_start, s2_end; gettimeofday(&s2_start, NULL);
        result_t * stage2_res = join_init_run(&PS_standard, &Temp_standard, radix_mat_Temp_PS, nthreads);
        gettimeofday(&s2_end, NULL); double t_stage2_total = (s2_end.tv_sec - s2_start.tv_sec) + (s2_end.tv_usec - s2_start.tv_usec) / 1000000.0;

#ifdef JOIN_RESULT_MATERIALIZE
        if (stage2_res->resultlist) free(stage2_res->resultlist);
#endif
        free(stage2_res); free(PS_standard.tuples); free(Temp_standard.tuples); free(temp_fkps); free(temp_pay);
        
        t_write = (double)g_radix_mat_write_usec / 1000000.0 / nthreads;
        t_pure  = t_stage1_total + t_stage2_total - t_write;
    }

    /* ---------------- 收尾规约 ---------------- */
    { struct timeval r0, r1; gettimeofday(&r0, NULL);
    if (!sg_use_global && chiplet_aware) {
        if (chiplet_partition) {
            /* 方案3：进程内只有本 CCD，CCD -> 全局，跳过 NUMA 级合并 */
            for (int c = 0; c < sg_chiplet_slots; c++) {
                const int64_t * cv = &sg_chiplet_result_vec[(size_t)c * sg_slot_stride_i64];
                for(int64_t g = 0; g < sg_groups_count; g++) {
                    if (cv[g] != 0) sg_global_result_vec[g] += cv[g];
                }
            }
        } else if (numa_sums) {
            /* 方案2：CCD -> NUMA -> 全局 两级规约 */
            for (int c = 0; c < sg_chiplet_slots; c++) {
                int nid = g_l3_to_numa[c];
                if (nid >= 0 && nid < num_numa) {
                    for(int64_t g = 0; g < sg_groups_count; g++) {
                        numa_sums[(size_t)nid * sg_slot_stride_i64 + g] += sg_chiplet_result_vec[(size_t)c * sg_slot_stride_i64 + g];
                    }
                }
            }
            for (int n = 0; n < num_numa; n++) {
                for(int64_t g = 0; g < sg_groups_count; g++) {
                    sg_global_result_vec[g] += numa_sums[(size_t)n * sg_slot_stride_i64 + g];
                }
            }
        }
        free(sg_chiplet_result_vec); sg_chiplet_result_vec = NULL;
        if (numa_sums) { free(numa_sums); numa_sums = NULL; }
    }
    if (sg_numa_level && sg_numa_result_vec) {
        /* 方案1：线程 -> NUMA 已完成，这里做 NUMA -> 全局 */
        for (int n = 0; n < sg_num_numa; n++) {
            const int64_t * nv = &sg_numa_result_vec[(size_t)n * sg_slot_stride_i64];
            for(int64_t g = 0; g < sg_groups_count; g++) {
                if (nv[g] != 0) sg_global_result_vec[g] += nv[g];
            }
        }
        free(sg_numa_result_vec); sg_numa_result_vec = NULL;
    }

    gettimeofday(&r1, NULL); t_reduce = TVDIFF(r0, r1); }   /* 收尾规约结束 */

    for(int64_t g = 0; g < sg_groups_count; g++) { sum += sg_global_result_vec[g]; }

    star_breakdown_t *bd = (star_breakdown_t*) safe_alloc_aligned(sizeof(star_breakdown_t));
    bd->t_pure_compute = t_pure; bd->t_mat_write = t_write; bd->t_mat_prep = t_prep;
    bd->t_wrapper_prep = t_wrapper_prep; bd->variant = variant;
    bd->t_alloc = t_alloc; bd->t_create = t_create; bd->t_join = t_join;
    bd->t_free = t_free;   bd->t_reduce = t_reduce;
    bd->total_groups = sg_groups_count;
    
    for (int k = 0; k < 5; k++) {
        if (k < sg_groups_count) bd->top5_groups[k] = sg_global_result_vec[k];
        else bd->top5_groups[k] = 0;
    }

    free(sg_global_result_vec); sg_global_result_vec = NULL;
    gettimeofday(&end, NULL);

    if (!moss_sn_mode) {
        double diff_usec = (((end.tv_sec*1000000L + end.tv_usec) - (start.tv_sec*1000000L + start.tv_usec)));
        fprintf(stdout, "MY-TOTAL-TIME-USECS: %.4lf \n", diff_usec);
        fprintf(stdout, "STARJOIN-SUM: %lld \n", (long long) sum);
        fprintf(stdout, "STARJOIN-HASH-TABLE-BYTES: %llu \n", hash_bytes);
        fprintf(stdout, "STARJOIN-VECTOR-BYTES: %llu \n", vec_bytes);
        fprintf(stdout, "STARJOIN-MATERIALIZED-BYTES: %llu \n", mat_bytes);
        fprintf(stdout, "STARJOIN-VMPEAK-KB: %llu \n", get_vmpeak_kb());
        fflush(stdout);
    }

    pthread_barrier_destroy(&barrier);
    result_t * joinresult = (result_t *) safe_alloc_aligned(sizeof(result_t));
    joinresult->totalresults = sum; 
    joinresult->nthreads     = nthreads; 
    joinresult->resultlist = (void *) bd;
    
    return joinresult;
}

result_t * STARJOIN_NPO(relation_t * bundle, relation_t * dummy, int nthreads) { 
    star_bundle_t *b = (star_bundle_t*) bundle; return starjoin_run(0, b->L, b->O, b->PS, nthreads); 
}
result_t * STARJOIN_VJ(relation_t * bundle, relation_t * dummy, int nthreads) { 
    star_bundle_t *b = (star_bundle_t*) bundle; return starjoin_run(1, b->L, b->O, b->PS, nthreads);  
}
result_t * STARJOIN_PRO(relation_t * bundle, relation_t * dummy, int nthreads) { 
    star_bundle_t *b = (star_bundle_t*) bundle; return starjoin_run(2, b->L, b->O, b->PS, nthreads);  
}