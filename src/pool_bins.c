/**
 * @file pool_bins.c
 * @brief Put bins together that expect too few counts for a chi-square test.
 */

#include <stddef.h>
#include <num.h>
#include "../include/stats.h"

/**
 * Fill one pool after the other, from the first bin to the last.
 *
 * @param double *expected
 *   The expected counts of the bins. The first places get those of the pools.
 * @param size_t bin_count
 *   The number of bins, at least 1.
 * @param double least_expected
 *   What a pool has to expect before the next one begins.
 * @param size_t *pools_out
 *   Receives the pool of each bin.
 *
 * @return size_t
 *   The last pool, which can still expect too little.
 */
static size_t fill_pools(double *expected, size_t bin_count, double least_expected, size_t *pools_out) {
  size_t pool = 0;
  pools_out[0] = 0;
  for (size_t bin = 1; bin < bin_count; bin++) {
    if (expected[pool] < least_expected) {
      expected[pool] += expected[bin];
    } else {
      pool++;
      expected[pool] = expected[bin];
    }
    pools_out[bin] = pool;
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
 * @param size_t *pools
 *   The pool of each bin.
 * @param size_t bin_count
 *   The number of bins.
 */
static void join_last_pool(double *expected, size_t last_pool, size_t *pools, size_t bin_count) {
  expected[last_pool - 1] += expected[last_pool];

  // The bins of the last pool are the last ones, and pool 0 ends the loop.
  for (size_t bin = bin_count - 1; pools[bin] == last_pool; bin--) {
    pools[bin] = last_pool - 1;
  }
}

/** {@inheritdoc} */
size_t stats_pool_bins(double *expected, size_t bin_count, double least_expected, size_t *pools_out) {
  if (bin_count == 0 || expected == NULL || pools_out == NULL) {
    return 0;
  }
  if (!num_is_finite_non_negative(least_expected) || !num_are_finite_non_negative(expected, bin_count)) {
    return 0;
  }

  size_t last_pool = fill_pools(expected, bin_count, least_expected, pools_out);
  if (last_pool > 0 && expected[last_pool] < least_expected) {
    join_last_pool(expected, last_pool, pools_out, bin_count);
    last_pool--;
  }
  return last_pool + 1;
}
