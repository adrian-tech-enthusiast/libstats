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
 * @brief Put bins together that expect too few counts for a chi-square test.
 */

#include <float.h>
#include <stddef.h>
#include <stdint.h>
#include <allocator.h>
#include <allocator_size.h>
#include <num.h>
#include "../include/stats.h"

/**
 * The most that all bins together may expect. Each order of adding them rounds in another way,
 * and up to this half none of them leaves the numbers that a double has.
 */
#define LARGEST_SUM (DBL_MAX / 2)

/**
 * The pools are an array of size_t with one entry for each bin. A compiler with a larger size_t
 * stops here with the message.
 */
_Static_assert(sizeof(size_t) <= sizeof(double), "libstats needs a size_t that isn't larger than a double: stats_pool_bins() checks only the size of the expected counts");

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
 * Tell whether a pool expects the least count, also when its sum is a little below only because
 * it is rounded: 0.1, 0.2, 4.1 and 0.6 are 5 together, and 4.999999999999999 in a double.
 *
 * An addition is wrong by at most half of DBL_EPSILON times its result, and no result is larger
 * than the last one, the sum. The numbers that are added can be rounded as well, as 0.1 is. So
 * each addition gets twice that much: DBL_EPSILON times the sum.
 *
 * @param double sum
 *   What the pool expects.
 * @param size_t addition_count
 *   How many additions the sum took. With 0 it is the count of one bin, and nothing is added
 *   to it.
 * @param double least_expected
 *   The least count.
 *
 * @return int
 *   1 when it does, otherwise 0.
 */
static int expects_enough(double sum, size_t addition_count, double least_expected) {
  double largest_error = (double)addition_count * DBL_EPSILON * sum;

  // The difference of two close numbers is exact, so it is compared, and not a limit
  // that would be rounded.
  double missing = least_expected - sum;
  return missing <= largest_error;
}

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
 * @return struct open_pool
 *   The last pool, which can still expect too little.
 */
static struct open_pool fill_pools(double *expected, size_t bin_count, double least_expected, size_t *pools_out) {
  struct open_pool pool = {.place = 0, .addition_count = 0};
  pools_out[0] = 0;
  for (size_t bin = 1; bin < bin_count; bin++) {
    if (expects_enough(expected[pool.place], pool.addition_count, least_expected)) {
      pool.place++;
      pool.addition_count = 0;
      expected[pool.place] = expected[bin];
    } else {
      pool.addition_count++;
      expected[pool.place] += expected[bin];
    }
    pools_out[bin] = pool.place;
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

/**
 * Tell whether the counts are numbers that can be put together.
 *
 * @param const double *expected
 *   The expected counts of the bins.
 * @param size_t bin_count
 *   The number of bins.
 * @param double least_expected
 *   The least count.
 *
 * @return int
 *   1 when each of them is finite and not negative, and all bins together expect at most
 *   LARGEST_SUM; otherwise 0.
 */
static int holds_right_counts(const double *expected, size_t bin_count, double least_expected) {
  if (!num_is_finite_non_negative(least_expected) || !num_are_finite_non_negative(expected, bin_count)) {
    return 0;
  }
  double sum = num_sum(expected, bin_count);
  return sum <= LARGEST_SUM;
}

/**
 * Tell whether the pools can be written without a change of the expected counts.
 *
 * @param const double *expected
 *   The expected counts.
 * @param size_t bin_count
 *   The number of bins.
 * @param const size_t *pools
 *   The place for the pools.
 *
 * @return int
 *   1 when they can. 0 when the two arrays overlap, or when the bytes of one don't fit in a
 *   size_t.
 */
static int arrays_are_apart(const double *expected, size_t bin_count, const size_t *pools) {
  size_t expected_size = allocator_size_multiply(bin_count, sizeof(*expected));
  size_t pools_size = allocator_size_multiply(bin_count, sizeof(*pools));

  // SIZE_MAX says that a size doesn't fit. No array is that large. A size_t isn't larger than a
  // double, so the pools fit whenever the expected counts do.
  if (expected_size == SIZE_MAX) {
    return 0;
  }
  return !allocator_blocks_overlap(expected, expected_size, pools, pools_size);
}

/** {@inheritdoc} */
size_t stats_pool_bins(double *expected, size_t bin_count, double least_expected, size_t *pools_out) {
  if (bin_count == 0 || expected == NULL || pools_out == NULL) {
    return 0;
  }
  if (!arrays_are_apart(expected, bin_count, pools_out) || !holds_right_counts(expected, bin_count, least_expected)) {
    return 0;
  }
  struct open_pool last = fill_pools(expected, bin_count, least_expected, pools_out);
  if (last.place == 0 || expects_enough(expected[last.place], last.addition_count, least_expected)) {
    return last.place + 1;
  }
  join_last_pool(expected, last.place, pools_out, bin_count);
  return last.place;
}
