/*
  +----------------------------------------------------------------------+
  | Copyright 2026 Adrián Morelos                                        |
  +----------------------------------------------------------------------+
  | This source file is subject to the Apache License 2.0 that is        |
  | bundled with this package in the file LICENSE, and is available      |
  | through the World Wide Web at                                        |
  | <https://www.apache.org/licenses/LICENSE-2.0>.                       |
  |                                                                      |
  | SPDX-License-Identifier: Apache-2.0                                  |
  +----------------------------------------------------------------------+
  | Author: Adrián Morelos <https://github.com/adrian-tech-enthusiast>   |
  +----------------------------------------------------------------------+
*/

/**
 * @file pool_bins.c
 * @brief Put bins together that expect too few counts, and other counts in the same way.
 */

#include <stdbool.h>
#include <stddef.h>
#include <allocator_overlap.h>
#include <allocator_size.h>
#include <num.h>
#include "../include/stats.h"
#include "counts.h"

/**
 * The pool that takes the bins, one after the other.
 */
struct open_pool {

  /**
   * Its place among the pools, from 0.
   *
   * @var size_t place.
   */
  size_t place;

  /**
   * How many bins were added to its first one.
   *
   * @var size_t addition_count.
   */
  size_t addition_count;
};

/**
 * Fill one pool after the other, from the first bin to the last.
 *
 * @param double least_expected
 *   What a pool has to expect before the next one begins.
 * @param double *expected
 *   The expected counts of the bins. The first places get those of the pools.
 * @param struct stats_pools *pools
 *   At least one bin, with a place for the pool of each one.
 *
 * @return struct open_pool
 *   The last pool, which can still expect too little.
 */
static struct open_pool fill_pools(double least_expected, double *expected, struct stats_pools *pools) {
  struct open_pool pool = {.place = 0, .addition_count = 0};
  pools->pool_of_bin[0] = 0;
  for (size_t bin = 1; bin < pools->bin_count; bin++) {
    if (stats_internal_expects_enough(least_expected, expected[pool.place], pool.addition_count)) {
      pool.place++;
      pool.addition_count = 0;
      expected[pool.place] = expected[bin];
    } else {
      pool.addition_count++;
      expected[pool.place] += expected[bin];
    }
    pools->pool_of_bin[bin] = pool.place;
  }
  return pool;
}

/**
 * Put the last pool into the one before it.
 *
 * @param double *expected
 *   The expected counts of the pools.
 * @param size_t last_pool
 *   The last pool, at least 1.
 * @param struct stats_pools *pools
 *   The bins and their pools.
 */
static void join_last_pool(double *expected, size_t last_pool, struct stats_pools *pools) {
  expected[last_pool - 1] += expected[last_pool];

  // The bins of the last pool are the last ones, and pool 0 ends the loop.
  size_t *pool_of_bin = pools->pool_of_bin;
  for (size_t bin = pools->bin_count - 1; pool_of_bin[bin] == last_pool; bin--) {
    pool_of_bin[bin] = last_pool - 1;
  }
}

/**
 * Tell whether bins can be put together.
 *
 * @param double least_expected
 *   What a pool has to expect.
 * @param const double *expected
 *   The expected counts of the bins.
 * @param const struct stats_pools *pools
 *   The bins, with the place for the pool of each one.
 *
 * @return enum stats_status
 *   STATS_OK, or why they can't.
 */
static enum stats_status check_bins(double least_expected, const double *expected, const struct stats_pools *pools) {
  if (expected == NULL || pools->pool_of_bin == NULL || pools->bin_count == 0) {
    return STATS_BAD_ARGUMENT;
  }

  // The places are no larger than the counts.
  if (!allocator_is_possible(pools->bin_count, sizeof(*expected))) {
    return STATS_TOO_LARGE;
  }
  const struct allocator_block blocks[] = {
    allocator_written_doubles(expected, pools->bin_count),
    allocator_written_items(pools->pool_of_bin, pools->bin_count, sizeof(*pools->pool_of_bin)),
  };
  if (!allocator_are_apart(blocks, sizeof(blocks) / sizeof(blocks[0]))) {
    return STATS_BAD_ARGUMENT;
  }
  return stats_internal_check_bins(least_expected, expected, pools->bin_count);
}

/** {@inheritdoc} */
enum stats_status stats_pool_bins(double least_expected, double *expected, struct stats_pools *pools) {
  if (pools == NULL) {
    return STATS_BAD_ARGUMENT;
  }
  pools->pool_count = 0;
  enum stats_status status = check_bins(least_expected, expected, pools);
  if (status != STATS_OK) {
    return status;
  }
  struct open_pool last = fill_pools(least_expected, expected, pools);
  pools->pool_count = last.place + 1;
  if (last.place > 0 && !stats_internal_expects_enough(least_expected, expected[last.place], last.addition_count)) {
    join_last_pool(expected, last.place, pools);
    pools->pool_count = last.place;
  }
  return STATS_OK;
}

/**
 * Tell whether each bin has a pool that is there.
 *
 * @param const struct stats_pools *pools
 *   The bins and their pools.
 *
 * @return bool
 *   true when each one has; otherwise false.
 */
static bool have_all_bins_a_pool(const struct stats_pools *pools) {
  for (size_t bin = 0; bin < pools->bin_count; bin++) {
    if (pools->pool_of_bin[bin] >= pools->pool_count) {
      return false;
    }
  }
  return true;
}

/**
 * Look at the pools, at counts for them, and at the place for the sums.
 *
 * @param const struct stats_pools *pools
 *   The pools, or NULL.
 * @param const double *counts
 *   The counts of the bins.
 * @param const double *pooled
 *   The place for the sums.
 *
 * @return enum stats_status
 *   STATS_OK when the counts can be put together, or why they can't.
 */
static enum stats_status check_pools(const struct stats_pools *pools, const double *counts, const double *pooled) {
  if (pools == NULL || counts == NULL || pooled == NULL) {
    return STATS_BAD_ARGUMENT;
  }

  // The places are no larger than the counts.
  if (!allocator_is_possible(pools->bin_count, sizeof(*counts))) {
    return STATS_TOO_LARGE;
  }
  if (pools->pool_of_bin == NULL || pools->pool_count == 0 || !have_all_bins_a_pool(pools)) {
    return STATS_BAD_ARGUMENT;
  }
  const struct allocator_block blocks[] = {
    allocator_read_doubles(counts, pools->bin_count),
    allocator_read_items(pools->pool_of_bin, pools->bin_count, sizeof(*pools->pool_of_bin)),
    allocator_written_doubles(pooled, pools->pool_count),
  };
  return allocator_are_apart(blocks, sizeof(blocks) / sizeof(blocks[0])) ? STATS_OK : STATS_BAD_ARGUMENT;
}

/** {@inheritdoc} */
enum stats_status stats_pool_counts(const struct stats_pools *pools, const double *counts, double *pooled_out) {
  enum stats_status status = check_pools(pools, counts, pooled_out);
  if (status != STATS_OK) {
    return status;
  }
  num_clear(pooled_out, pools->pool_count);
  for (size_t bin = 0; bin < pools->bin_count; bin++) {
    pooled_out[pools->pool_of_bin[bin]] += counts[bin];
  }
  return STATS_OK;
}
