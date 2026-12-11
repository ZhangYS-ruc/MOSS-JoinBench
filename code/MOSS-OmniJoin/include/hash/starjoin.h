#ifndef STARJOIN_H
#define STARJOIN_H

#include "common/tuple_types.h" /* relation_t, result_t */

/** Global SSB scale factor, set from the --sf command line option. */
extern int starjoin_sf;

/** StarJoin Selectivity & Grouping Configurations */
extern int extern_star_sel_O;
extern int extern_star_sel_PS;
extern int extern_star_groups_O;
extern int extern_star_groups_PS;

/*=============================================================================
 * HWLOC Topology Context (Pre-computed at Bootstrap)
 *===========================================================================*/
#define MAX_LOGICAL_CPUS   4096
#define MAX_L3_CACHES      1024
#define MAX_THREADS_PER_L3 256

extern int g_hwloc_initialized;
extern int g_num_l3_caches;
extern int g_threads_per_l3;
/* Mapping: L3 Cache ID -> Associated NUMA Node */
extern int g_l3_to_numa[MAX_L3_CACHES];
/* Mapping: OS Logical CPU ID -> L3 Cache ID */
extern int g_cpu_to_l3[MAX_LOGICAL_CPUS];
/* Mapping: [L3 Cache ID][Local Thread Index] -> OS Logical CPU ID */
extern int g_l3_to_cpu[MAX_L3_CACHES][MAX_THREADS_PER_L3];

/** HWLOC Topology Initialization. Returns number of detected L3 Caches, or 0 on fallback. */
int init_hwloc_topology(void);

/** starjoin-npo: star join with bucket-chained hash tables. */
result_t * STARJOIN_NPO(relation_t *relR, relation_t *relS, int nthreads);
/** starjoin-vj: star join with direct-index vector lookups. */
result_t * STARJOIN_VJ(relation_t *relR, relation_t *relS, int nthreads);
/** starjoin-pro: star join with histogram-based hash tables. */
result_t * STARJOIN_PRO(relation_t *relR, relation_t *relS, int nthreads);

#endif /* STARJOIN_H */