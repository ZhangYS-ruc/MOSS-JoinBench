/**
 * @file    npj_params.h
 * @author  Cagri Balkesen <cagri.balkesen@inf.ethz.ch>
 * @date    Tue May 22 13:39:58 2012
 * @version $Id: npj_params.h 3017 2012-12-07 10:56:20Z bcagri $
 * 
 * @brief  Constant parameters used by No Partitioning Join implementations.
 * 
 */
#ifndef NPJ_PARAMS_H
#define NPJ_PARAMS_H
// DEBUG
// KEY_8B
// NO_TIMING
// PREFETCH_NPJ

/** Number of tuples that each bucket can hold */
#ifndef BUCKET_SIZE
#define BUCKET_SIZE 4
#endif

/** Size of system cache line in bytes */
#ifndef CACHE_LINE_SIZE
#define CACHE_LINE_SIZE 64
#endif

/** Pre-allocation size for overflow buffers */
#ifndef OVERFLOW_BUF_SIZE
#define OVERFLOW_BUF_SIZE 1024 
#endif

/** Should hashtable buckets be padded to cache line size */
#ifndef PADDED_BUCKET
#define PADDED_BUCKET 0 /* default case: not padded */
#endif

#ifndef PREFETCH_DISTANCE
#define PREFETCH_DISTANCE 4
#endif

#endif /* NPJ_PARAMS_H */
typedef struct bucket_t        bucket_t;
typedef struct hashtable_t     hashtable_t;
typedef struct bucket_buffer_t bucket_buffer_t;

#if PADDED_BUCKET==0
struct bucket_t {
    volatile char     latch;
    /* 3B hole */
    uint32_t          count;
    tuple_t           tuples[BUCKET_SIZE];
    struct bucket_t * next;
};
#else
struct bucket_t {
    volatile char     latch;
    /* 3B hole */
    uint32_t          count;
    tuple_t           tuples[BUCKET_SIZE];
    struct bucket_t * next;
} __attribute__ ((aligned(CACHE_LINE_SIZE)));
#endif

struct hashtable_t {
    bucket_t * buckets;
    int32_t    num_buckets;
    uint32_t   hash_mask;
    uint32_t   skip_bits;
};

struct bucket_buffer_t {
    struct bucket_buffer_t * next;
    uint32_t count;
    bucket_t buf[OVERFLOW_BUF_SIZE];
};