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
 * @file chi_square_pooled.c
 * @brief The chi-square statistic of pooled bins, in one pass and without an array.
 *
 * It forms the same pools as stats_pool_bins(), and adds the counts in the same order. So the
 * results are the same to the last bit.
 */

#include <math.h>
#include <stdbool.h>
#include <stddef.h>
#include <allocator_size.h>
#include "../include/stats.h"
#include "counts.h"

/**
 * The counts of one pool.
 */
struct pool_counts {

  /**
   * What the pool expects.
   *
   * @var double expected.
   */
  double expected;

  /**
   * What was observed.
   *
   * @var double observed.
   */
  double observed;
};

/**
 * The pass over the bins. The last pool can still go into the one before it. So the term of a pool
 * is added only when the pool behind it is full.
 */
struct pooling {

  /**
   * The pool that takes the bins.
   *
   * @var struct pool_counts open.
   */
  struct pool_counts open;

  /**
   * How many bins were added to its first one.
   *
   * @var size_t addition_count.
   */
  size_t addition_count;

  /**
   * The pool before it, which is full. Its term isn't in the statistic yet.
   *
   * @var struct pool_counts full.
   */
  struct pool_counts full;

  /**
   * What was observed in both of them, added bin by bin.
   *
   * @var double observed_in_both.
   */
  double observed_in_both;

  /**
   * How many pools were begun.
   *
   * @var size_t pool_count.
   */
  size_t pool_count;

  /**
   * The sum of the terms.
   *
   * @var double statistic.
   */
  double statistic;
};

/**
 * Add the term of the full pool, when there is one.
 *
 * @param struct pooling *pooling
 *   The pass.
 */
static void add_full_pool(struct pooling *pooling) {
  if (pooling->pool_count > 1) {
    pooling->statistic += stats_internal_chi_square_term(pooling->full.observed, pooling->full.expected);
  }
}

/**
 * Take the next bin: into the open pool, or as the first one of a new pool.
 *
 * @param double least_expected
 *   What a pool has to expect.
 * @param struct pool_counts bin
 *   The counts of the bin.
 * @param struct pooling *pooling
 *   The pass, with one bin at least.
 */
static void take_bin(double least_expected, struct pool_counts bin, struct pooling *pooling) {
  if (stats_internal_expects_enough(least_expected, pooling->open.expected, pooling->addition_count)) {
    add_full_pool(pooling);
    pooling->full = pooling->open;
    pooling->observed_in_both = pooling->open.observed + bin.observed;
    pooling->open = bin;
    pooling->addition_count = 0;
    pooling->pool_count++;
    return;
  }
  pooling->open.expected += bin.expected;
  pooling->open.observed += bin.observed;
  pooling->observed_in_both += bin.observed;
  pooling->addition_count++;
}

/**
 * Add the terms of the last two pools, or of both as one pool.
 *
 * @param double least_expected
 *   What a pool has to expect.
 * @param struct pooling *pooling
 *   The pass, behind the last bin.
 */
static void finish_pools(double least_expected, struct pooling *pooling) {
  bool is_open_enough = stats_internal_expects_enough(least_expected, pooling->open.expected, pooling->addition_count);
  if (pooling->pool_count > 1 && !is_open_enough) {
    pooling->open.expected = pooling->full.expected + pooling->open.expected;
    pooling->open.observed = pooling->observed_in_both;
    pooling->pool_count--;
  } else {
    add_full_pool(pooling);
  }
  pooling->statistic += stats_internal_chi_square_term(pooling->open.observed, pooling->open.expected);
}

/**
 * Look at the counts of both kinds.
 *
 * @param double least_expected
 *   What a pool has to expect.
 * @param const double *observed
 *   The observed counts, or NULL.
 * @param const double *expected
 *   The expected counts, or NULL.
 * @param size_t bin_count
 *   The number of bins.
 *
 * @return enum stats_status
 *   STATS_OK, or why there is no statistic.
 */
static enum stats_status check_both_counts(double least_expected, const double *observed, const double *expected, size_t bin_count) {
  if (observed == NULL || expected == NULL || bin_count == 0) {
    return STATS_BAD_ARGUMENT;
  }
  if (!allocator_is_possible(bin_count, sizeof(*observed))) {
    return STATS_TOO_LARGE;
  }
  enum stats_status status = stats_internal_check_counts(observed, bin_count);
  return (status != STATS_OK) ? status : stats_internal_check_bins(least_expected, expected, bin_count);
}

/** {@inheritdoc} */
enum stats_status stats_chi_square_pooled(double least_expected, const double *observed, const double *expected, size_t bin_count, double *statistic_out, size_t *pool_count_out) {
  struct pooling pooling = {.pool_count = 0, .statistic = (double)NAN};
  enum stats_status status = (statistic_out == NULL) ? STATS_BAD_ARGUMENT : check_both_counts(least_expected, observed, expected, bin_count);
  if (status == STATS_OK) {
    pooling = (struct pooling){.open = {.expected = expected[0], .observed = observed[0]}, .pool_count = 1};
    for (size_t i = 1; i < bin_count; i++) {
      struct pool_counts bin = {.expected = expected[i], .observed = observed[i]};
      take_bin(least_expected, bin, &pooling);
    }
    finish_pools(least_expected, &pooling);
  }
  if (statistic_out != NULL) {
    *statistic_out = pooling.statistic;
  }
  if (pool_count_out != NULL) {
    *pool_count_out = pooling.pool_count;
  }
  return status;
}
