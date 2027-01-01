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
 * @file pool_counts_unit_tests.c
 * @brief Unit tests for putting counts together in the pools of their bins.
 */

#include <math.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>
#include <test.h>
#include "../include/stats.h"
#include "pool_counts_unit_tests.h"

/**
 * What an output holds before a call that must not write it.
 */
#define UNTOUCHED (-77.0)

/**
 * The number of bins in these tests.
 */
#define BIN_COUNT 5

/**
 * Check known sums. A pool can also have bins that aren't neighbors, and it can have none.
 *
 * @return int
 *   The number of failed checks.
 */
static int check_known_sums(void) {
  static const double counts[BIN_COUNT] = {3.0, 1.0, 4.0, 8.0, 4.0};
  static const double neighbors[BIN_COUNT] = {4.0, 4.0, 12.0, UNTOUCHED, UNTOUCHED};
  static const double scattered[BIN_COUNT] = {7.0, 0.0, 1.0, 12.0, UNTOUCHED};
  size_t neighbor_pools[BIN_COUNT] = {0, 0, 1, 2, 2};
  size_t scattered_pools[BIN_COUNT] = {0, 2, 0, 3, 3};
  const struct stats_pools three = {.pool_of_bin = neighbor_pools, .bin_count = BIN_COUNT, .pool_count = 3};
  const struct stats_pools four = {.pool_of_bin = scattered_pools, .bin_count = BIN_COUNT, .pool_count = 4};
  double pooled[BIN_COUNT] = {UNTOUCHED, UNTOUCHED, UNTOUCHED, UNTOUCHED, UNTOUCHED};
  double others[BIN_COUNT] = {UNTOUCHED, UNTOUCHED, UNTOUCHED, UNTOUCHED, UNTOUCHED};
  enum stats_status of_three = stats_pool_counts(&three, counts, pooled);
  enum stats_status of_four = stats_pool_counts(&four, counts, others);
  int failures = unit_test_report("stats_pool_counts()", of_three == STATS_OK && of_four == STATS_OK, "pools are accepted");
  failures += unit_test_array("the sums of three pools", pooled, neighbors, BIN_COUNT, 0.0);
  return failures + unit_test_array("the sums of four pools, one of them without a bin", others, scattered, BIN_COUNT, 0.0);
}

/**
 * Check that the counts are only added: NaN and an infinite one are numbers like the others here.
 *
 * @return int
 *   0 when the check passed, otherwise 1.
 */
static int check_any_count(void) {
  static const double counts[] = {NAN, 1.0, INFINITY, -2.0};
  static const double expected[] = {NAN, INFINITY};
  size_t pool_of_bin[] = {0, 0, 1, 1};
  const struct stats_pools pools = {.pool_of_bin = pool_of_bin, .bin_count = 4, .pool_count = 2};
  double pooled[] = {UNTOUCHED, UNTOUCHED};
  enum stats_status status = stats_pool_counts(&pools, counts, pooled);
  if (status != STATS_OK) {
    return unit_test_report("stats_pool_counts()", 0, "any numbers are accepted");
  }
  return unit_test_array("the sums of any numbers", pooled, expected, 2, 0.0);
}

/**
 * Check one call that is refused, and that it writes nothing.
 *
 * @param const struct stats_pools *pools
 *   The pools.
 * @param const double *counts
 *   The counts.
 * @param const char *name
 *   What is refused.
 *
 * @return int
 *   0 when the check passed, otherwise 1.
 */
static int check_refused(const struct stats_pools *pools, const double *counts, const char *name) {
  double pooled[] = {UNTOUCHED, UNTOUCHED};
  enum stats_status status = stats_pool_counts(pools, counts, pooled);
  bool is_untouched = (pooled[0] == UNTOUCHED && pooled[1] == UNTOUCHED);
  return unit_test_report("stats_pool_counts()", status == STATS_BAD_ARGUMENT && is_untouched, name);
}

/**
 * Check the calls that are refused.
 *
 * @return int
 *   The number of failed checks.
 */
static int check_refusals(void) {
  static const double counts[] = {1.0, 2.0};
  size_t pool_of_bin[] = {0, 1};
  const struct stats_pools right = {.pool_of_bin = pool_of_bin, .bin_count = 2, .pool_count = 2};
  const struct stats_pools without_places = {.pool_of_bin = NULL, .bin_count = 2, .pool_count = 2};
  const struct stats_pools without_pools = {.pool_of_bin = pool_of_bin, .bin_count = 2, .pool_count = 0};
  const struct stats_pools with_nothing = {.pool_of_bin = pool_of_bin, .bin_count = 0, .pool_count = 0};
  const struct stats_pools with_too_few = {.pool_of_bin = pool_of_bin, .bin_count = 2, .pool_count = 1};
  int failures = check_refused(NULL, counts, "no pools are refused");
  failures += check_refused(&right, NULL, "no counts are refused");
  failures += check_refused(&without_places, counts, "pools without the pool of each bin are refused");
  failures += check_refused(&without_pools, counts, "pools that a refused call has left are refused");
  failures += check_refused(&with_nothing, counts, "no bin and no pool are refused");
  failures += check_refused(&with_too_few, counts, "a bin whose pool isn't there is refused");
  enum stats_status without_place = stats_pool_counts(&right, counts, NULL);
  return failures + unit_test_report("stats_pool_counts()", without_place == STATS_BAD_ARGUMENT, "no place for the sums is refused");
}

/**
 * The length of a block for an input of three numbers and two sums, at each place around it.
 */
#define BLOCK_COUNT 7

/**
 * The place of the input in the block, and its length.
 */
#define INPUT_START 2
#define INPUT_COUNT 3

/**
 * Put counts together, with one of the inputs and the sums in one block.
 *
 * @param size_t start
 *   The place of the block where the sums begin.
 * @param bool are_counts_shared
 *   Whether the counts stand in the block; otherwise it is the pool of each bin.
 *
 * @return bool
 *   true when sums that share a part with the input are refused and change nothing, and any others
 *   are written; otherwise false.
 */
static bool is_place_of_sums_right(size_t start, bool are_counts_shared) {
  static const double counts[INPUT_COUNT] = {1.0, 2.0, 3.0};
  static const size_t places[INPUT_COUNT] = {0, 1, 1};
  _Static_assert(sizeof(counts) == sizeof(places), "the block needs a size_t as large as a double");
  double block[BLOCK_COUNT] = {0.0};
  size_t pool_of_bin[INPUT_COUNT] = {0, 1, 1};
  void *shared = &block[INPUT_START];
  const void *input = are_counts_shared ? (const void *)counts : (const void *)places;
  memcpy(shared, input, sizeof(counts));
  const struct stats_pools pools = {.pool_of_bin = are_counts_shared ? pool_of_bin : shared, .bin_count = INPUT_COUNT, .pool_count = 2};
  enum stats_status status = stats_pool_counts(&pools, are_counts_shared ? shared : counts, &block[start]);
  bool is_apart = (start + 2 <= INPUT_START || start >= INPUT_START + INPUT_COUNT);
  int difference = memcmp(shared, input, sizeof(counts));
  return status == (is_apart ? STATS_OK : STATS_BAD_ARGUMENT) && difference == 0;
}

/**
 * Check the sums at each place around the counts, and around the pool of each bin.
 *
 * @return int
 *   The number of failed checks.
 */
static int check_overlap(void) {
  bool is_right_for_counts = true;
  bool is_right_for_pools = true;
  for (size_t start = 0; start + 2 <= BLOCK_COUNT; start++) {
    is_right_for_counts = is_right_for_counts && is_place_of_sums_right(start, true);
    is_right_for_pools = is_right_for_pools && is_place_of_sums_right(start, false);
  }
  int failures = unit_test_report("stats_pool_counts()", is_right_for_counts, "the sums are refused exactly when they overlap the counts");
  return failures + unit_test_report("stats_pool_counts()", is_right_for_pools, "the sums are refused exactly when they overlap the pools");
}

/** {@inheritdoc} */
int run_pool_counts_unit_tests(void) {
  int failures = check_known_sums();
  failures += check_any_count();
  failures += check_refusals();
  failures += check_overlap();
  return (failures == 0) ? EXIT_SUCCESS : EXIT_FAILURE;
}
