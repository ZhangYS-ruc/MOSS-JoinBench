/**
 * @file    vector_join.h
 * @brief   Interface of Vector Join (VJ) implementations.
 *
 * The vector join builds a direct-index lookup table ("vector") over the
 * key domain [0, maxid) of the build relation R. Each key slot occupies
 * VLEN bytes (1, 2 or 4), so the vector size is maxid * VLEN bytes.
 * Probing is an O(1) array index per outer tuple.
 *
 * Implemented variants:
 *  - VJ-1B  : vector join with 1-byte slots
 *  - VJ-2B  : vector join with 2-byte slots
 *  - VJ-4B  : vector join with 4-byte slots
 *  - PRVJ-1B: parallel radix vector join (radix-bucketed sub-vectors, 1B slots)
 *
 * (c) 2026, MEMDB cold-start benchmark environment.
 */

#ifndef VECTOR_JOIN_H
#define VECTOR_JOIN_H

#include "common/tuple_types.h" /* relation_t, result_t */

/**
 * VJ-1B: vector join with 1-byte slots.
 */
result_t *
VJ_1B(relation_t *relR, relation_t *relS, int nthreads);

/**
 * VJ-2B: vector join with 2-byte slots.
 */
result_t *
VJ_2B(relation_t *relR, relation_t *relS, int nthreads);

/**
 * VJ-4B: vector join with 4-byte slots.
 */
result_t *
VJ_4B(relation_t *relR, relation_t *relS, int nthreads);

/**
 * PRVJ-1B: parallel radix vector join with 1-byte slots.
 * The key domain is split into 2^RADIXBITS buckets; each bucket owns a
 * contiguous sub-vector, so build/probe keep working on cache-sized pieces.
 */
result_t *
PRVJ_1B(relation_t *relR, relation_t *relS, int nthreads);

#endif /* VECTOR_JOIN_H */
