/**
 * @file    cpu_mapping.c
 * @brief   MOSS-OmniJoin Unified NUMA & Thread Topology Engine
 * 
 * 融合了原 Hash 与 SMJ 的全部依赖。采用 libnuma 和系统底层 API 打造，
 * 去除了原代码中冗长且易错的文件读取，直接查询 Linux Kernel 拓扑！
 */
#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif

#include "common/cpu_mapping.h"
#include <numa.h>
#include <sched.h>
#include <numaif.h>
#include <unistd.h>
#include <stdio.h>

#define MOSS_MAX_CPUS 4096   /* M1: >= logical CPUs (this box has 768) */
static volatile int cpu_active_map[MOSS_MAX_CPUS] = {0};
static volatile int numa_node_thread_count[MOSS_MAX_CPUS] = {0};

/* ============================================================================
 * 内部核心防越界基建
 * ============================================================================ */
static inline __attribute__((always_inline)) int moss_numa_node_safe(int cpu) {
    if (numa_available() < 0) return 0;
    int n = numa_node_of_cpu(cpu);
    return n < 0 ? 0 : n;
}

/* ============================================================================
 * Hash Joins 依赖 API 核心实现
 * ============================================================================ */

volatile int moss_sn_mode = 0;

__attribute__((unused)) static int get_cpu_id_on_node(int local_tid, int node) {
    if (numa_available() < 0) {
        long max_cpus = sysconf(_SC_NPROCESSORS_ONLN);
        return local_tid % (max_cpus > 0 ? max_cpus : 1);
    }
    struct bitmask *cpus = numa_allocate_cpumask();
    if (!cpus) return local_tid;
    numa_node_to_cpus(node, cpus);
    
    int num_cpus_on_node = 0;
    for (int i = 0; i < cpus->size; i++) {
        if (numa_bitmask_isbitset(cpus, i)) num_cpus_on_node++;
    }
    
    if (num_cpus_on_node == 0) {
        numa_free_cpumask(cpus);
        return local_tid;
    }
    
    /* [KERNEL MAGIC] 对 local_tid 进行取模轮询。
     * 当分配的线程数超过该 NUMA 节点物理核心数时，安全折叠复用物理核心，
     * 坚决防止线程漂移到其它 NUMA 节点造成跨界访存践踏！ */
    int target_idx = local_tid % num_cpus_on_node;
    int current = 0;
    int target_cpu = local_tid;
    
    for (int i = 0; i < cpus->size; i++) {
        if (numa_bitmask_isbitset(cpus, i)) {
            if (current == target_idx) {
                target_cpu = i;
                break;
            }
            current++;
        }
    }
    numa_free_cpumask(cpus);
    return target_cpu;
}
/* [P2] 统一按“当前线程的 CPU 亲和掩码”轮询映射：
   - SN 模式：子进程掩码 = 本 NUMA 节点 / 本 CCD，线程不再越过隔离边界；
   - 单进程模式：尊重 numactl/cpuset 的外层掩码（旧实现直接 i % max_cpus，
     会把 numactl --cpunodebind 设的掩码覆盖掉，使 bind-* 实验失真）。
   返回 -1 表示读不到掩码。 */
static int get_cpu_id_by_mask(int thread_id) {
    cpu_set_t mask; CPU_ZERO(&mask);
    if (sched_getaffinity(0, sizeof(cpu_set_t), &mask) != 0) return -1;
    int num_cpus = 0;
    for (int i = 0; i < CPU_SETSIZE; i++) if (CPU_ISSET(i, &mask)) num_cpus++;
    if (num_cpus <= 0) return -1;
    int target_idx = thread_id % num_cpus;
    int k = 0;
    for (int i = 0; i < CPU_SETSIZE; i++) {
        if (CPU_ISSET(i, &mask)) {
            if (k == target_idx) return i;
            k++;
        }
    }
    return -1;
}
int get_cpu_id(int thread_id) {
    int cpu = get_cpu_id_by_mask(thread_id);
    if (cpu >= 0) return cpu;
    if (!moss_sn_mode) {
        long max_cpus = sysconf(_SC_NPROCESSORS_ONLN);
        if (max_cpus <= 0) max_cpus = 1;
        return thread_id % max_cpus;
    }
    return thread_id;
}
int get_num_numa_regions(void) {
    if (numa_available() < 0) return 1;
    return numa_max_node() + 1;
}

int get_numa_id(int thread_id) {
    int cpu = get_cpu_id(thread_id);
    return moss_numa_node_safe(cpu);
}

int get_numa_node_of_address(void *ptr) {
    int node = 0;
#ifdef MPOL_F_NODE
    /* 查询该内存指针当前所驻留的真实物理 NUMA 节点 */
    if (get_mempolicy(&node, NULL, 0, ptr, MPOL_F_NODE | MPOL_F_ADDR) < 0) {
        return 0; /* 若无权限或系统不支持，退化到节点 0 */
    }
#endif
    return node;
}

/* ============================================================================
 * Sort-Merge Joins 依赖 API 核心实现
 * ============================================================================ */
void numa_thread_mark_active(int cpu_idx) {
    if (cpu_idx < 0 || cpu_idx >= MOSS_MAX_CPUS) return;
    cpu_active_map[cpu_idx] = 1;
    int node = moss_numa_node_safe(cpu_idx);
    if (node >= 0 && node < MOSS_MAX_CPUS) {
        __sync_fetch_and_add(&numa_node_thread_count[node], 1);
    }
}

int get_numa_region_id(int cpu_idx) {
    return moss_numa_node_safe(cpu_idx);
}

int get_num_active_threads_in_numa(int numa_node) {
    if (numa_node < 0 || numa_node >= MOSS_MAX_CPUS) return 0;
    return numa_node_thread_count[numa_node];
}

int is_first_thread_in_numa_region(int cpu_idx) {
    int node = moss_numa_node_safe(cpu_idx);
    for (int i = 0; i < MOSS_MAX_CPUS; i++) {
        if (cpu_active_map[i] && moss_numa_node_safe(i) == node) {
            return (i == cpu_idx) ? 1 : 0;
        }
    }
    return 0;
}

int get_thread_index_in_numa(int cpu_idx) {
    int node = moss_numa_node_safe(cpu_idx);
    int idx = 0;
    for (int i = 0; i <= cpu_idx && i < MOSS_MAX_CPUS; i++) {   /* M1: bound */
        if (cpu_active_map[i] && moss_numa_node_safe(i) == node) {
            if (i == cpu_idx) return idx;
            idx++;
        }
    }
    return idx;
}

void cpu_mapping_cleanup(void) {
    for(int i = 0; i < MOSS_MAX_CPUS; i++) {
        cpu_active_map[i] = 0;
        numa_node_thread_count[i] = 0;
    }
}
