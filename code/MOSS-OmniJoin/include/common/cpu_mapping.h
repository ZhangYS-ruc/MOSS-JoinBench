/**
 * @file    cpu_mapping.h
 * @brief   MOSS-OmniJoin Unified NUMA & Thread Topology Engine
 */
#ifndef MOSS_OMNIJOIN_CPU_MAPPING_H
#define MOSS_OMNIJOIN_CPU_MAPPING_H

#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif

#include "common/config.h"

#ifdef __cplusplus
extern "C" {
#endif

extern volatile int moss_sn_mode;

/* ----- 原 multicore_hashjoins 架构依赖 ----- */
int get_cpu_id(int thread_id);
int get_num_numa_regions(void);
int get_numa_id(int thread_id);
int get_numa_node_of_address(void *ptr);

/* ----- 原 sort-merge-joins 架构依赖 ----- */
void numa_thread_mark_active(int cpu_idx);
int get_numa_region_id(int cpu_idx);
int is_first_thread_in_numa_region(int cpu_idx);
int get_num_active_threads_in_numa(int numa_node);
int get_thread_index_in_numa(int cpu_idx);
void cpu_mapping_cleanup(void);

#ifdef __cplusplus
}
#endif

#endif /* MOSS_OMNIJOIN_CPU_MAPPING_H */
