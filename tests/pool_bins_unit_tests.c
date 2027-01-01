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
 * @file pool_bins_unit_tests.c
 * @brief The unit tests of stats_pool_bins().
 *
 * Each pool is worked out by hand. Its count is exact in a double, or it is written with the
 * last bits that the rounding gives it. So the checks have no tolerance.
 */

#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <string.h>
#include <test.h>
#include "../include/stats.h"
#include "pool_bins_unit_tests.h"

/**
 * The bins of each case.
 */
#define BIN_COUNT 5

/**
 * Some bins and their pools.
 */
struct pool_case {

  /**
   * What is special about them.
   *
   * @var const char *name.
   */
  const char *name;

  /**
   * The expected counts of the bins.
   *
   * @var double bins[BIN_COUNT].
   */
  double bins[BIN_COUNT];

  /**
   * The least count.
   *
   * @var double least_expected.
   */
  double least_expected;

  /**
   * The number of pools.
   *
   * @var size_t pool_count.
   */
  size_t pool_count;

  /**
   * The expected counts of the pools, as many as there are.
   *
   * @var double pool_counts[BIN_COUNT].
   */
  double pool_counts[BIN_COUNT];

  /**
   * The pool of each bin.
   *
   * @var size_t pools[BIN_COUNT].
   */
  size_t pools[BIN_COUNT];
};

/**
 * The cases. In the one about the sum, each of the two last bins is too small to change a 6 on
 * its own, and both together make it larger by its last bit.
 *
 * In those about the rounding, 0.1, 0.2, 4.1 and 0.6 make 5 - 4 * DBL_EPSILON, the double right
 * below 5. After three additions, a sum may be too small by 3 * DBL_EPSILON * 5, which is
 * 15 * DBL_EPSILON.
 */
static const struct pool_case pool_cases[] = {
  {"bins that expect enough stay alone", {5, 6, 7, 8, 9}, 5, 5, {5, 6, 7, 8, 9}, {0, 1, 2, 3, 4}},
  {"bins at the start fill a pool to exactly the least count", {1, 2, 2, 9, 6}, 5, 3, {5, 9, 6}, {0, 0, 0, 1, 2}},
  {"a pool ends with the bin that makes it large enough", {4, 6, 3, 7, 8}, 5, 3, {10, 10, 8}, {0, 0, 1, 1, 2}},
  {"the last bin goes to the pool before it", {6, 7, 8, 9, 1}, 5, 4, {6, 7, 8, 10}, {0, 1, 2, 3, 3}},
  {"a last bin of exactly the least count stays alone", {6, 7, 8, 9, 5}, 5, 5, {6, 7, 8, 9, 5}, {0, 1, 2, 3, 4}},
  {"a last pool of two bins goes to the one before it", {6, 7, 8, 1, 2}, 5, 3, {6, 7, 11}, {0, 1, 2, 2, 2}},
  {"the pool before the last one can be the first", {1, 7, 1, 1, 2}, 5, 1, {12}, {0, 0, 0, 0, 0}},
  {"bins that expect nothing need a neighbor", {0, 0, 5, 0, 0}, 5, 1, {5}, {0, 0, 0, 0, 0}},
  {"all bins together expect too little", {1, 0.5, 1, 0.5, 1}, 5, 1, {4}, {0, 0, 0, 0, 0}},
  {"a least count of 0 leaves each bin alone", {0, 0, 1, 0, 2}, 0, 5, {0, 0, 1, 0, 2}, {0, 1, 2, 3, 4}},
  {"a least count with a fraction", {0.25, 0.25, 0.5, 0.25, 0.5}, 0.5, 3, {0.5, 0.5, 0.75}, {0, 0, 1, 2, 2}},
  {"a sum that only the rounding keeps below the least count", {0.1, 0.2, 4.1, 0.6, 6}, 5, 2, {5 - 4 * DBL_EPSILON, 6}, {0, 0, 0, 0, 1}},
  {"a last pool that only the rounding keeps below the least count", {6, 0.1, 0.2, 4.1, 0.6}, 5, 2, {6, 5 - 4 * DBL_EPSILON}, {0, 1, 1, 1, 1}},
  {"a sum as small as three additions can make it", {1, 1, 1, 2 - 12 * DBL_EPSILON, 6}, 5, 2, {5 - 12 * DBL_EPSILON, 6}, {0, 0, 0, 0, 1}},
  {"a sum that is smaller than three additions can make it", {1, 1, 1, 2 - 16 * DBL_EPSILON, 6}, 5, 1, {11 - 16 * DBL_EPSILON}, {0, 0, 0, 0, 0}},
  {"a bin alone right below the least count needs a neighbor", {5 - 4 * DBL_EPSILON, 1, 6, 6, 6}, 5, 4, {6 - 4 * DBL_EPSILON, 6, 6, 6}, {0, 0, 1, 2, 3}},
  {"a last bin alone right below the least count needs one too", {6, 6, 6, 6, 5 - 4 * DBL_EPSILON}, 5, 4, {6, 6, 6, 11}, {0, 1, 2, 3, 3}},
  {"the additions of one pool don't count for the next one", {1, 1, 1, 2, 5 - 4 * DBL_EPSILON}, 5, 1, {10}, {0, 0, 0, 0, 0}},
  {"the last pool is added as one sum", {6, 6, 6, 4e-16, 4e-16}, 5, 3, {6, 6, 6 + 4 * DBL_EPSILON}, {0, 1, 2, 2, 2}},
};

/**
 * Check the known pools.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_pools(void) {
  size_t failures = 0;
  for (size_t i = 0; i < sizeof(pool_cases) / sizeof(pool_cases[0]); i++) {
    const struct pool_case *known = &pool_cases[i];
    double expected[BIN_COUNT];
    size_t pool_of_bin[BIN_COUNT];
    struct stats_pools pools = {.pool_of_bin = pool_of_bin, .bin_count = BIN_COUNT};
    memcpy(expected, known->bins, sizeof(expected));
    enum stats_status status = stats_pool_bins(known->least_expected, expected, &pools);
    int difference = memcmp(pool_of_bin, known->pools, sizeof(pool_of_bin));
    failures += unit_test_report(known->name, "the number of pools is right", status == STATS_OK && pools.pool_count == known->pool_count);
    failures += unit_test_report(known->name, "each bin has its pool", difference == 0);
    failures += unit_test_array(known->name, expected, known->pool_counts, known->pool_count);
  }
  return failures;
}

/**
 * Check one bin and two bins.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_few_bins(void) {
  double alone[] = {2.0};
  double two[] = {2.0, 5.0};
  size_t pool_of_bin[] = {9, 9};
  struct stats_pools one_bin = {.pool_of_bin = pool_of_bin, .bin_count = 1};
  enum stats_status with_one = stats_pool_bins(5.0, alone, &one_bin);
  size_t failures = unit_test_report("stats_pool_bins()", "one bin is one pool, whatever it expects", with_one == STATS_OK && one_bin.pool_count == 1);
  failures += unit_test_report("stats_pool_bins()", "only the pool of this bin is written", pool_of_bin[0] == 0 && pool_of_bin[1] == 9);
  struct stats_pools two_bins = {.pool_of_bin = pool_of_bin, .bin_count = 2};
  enum stats_status with_two = stats_pool_bins(5.0, two, &two_bins);
  failures += unit_test_report("stats_pool_bins()", "two bins can be one pool", with_two == STATS_OK && two_bins.pool_count == 1 && pool_of_bin[1] == 0);
  return failures + unit_test_value("the pool of two bins", two[0], 7.0);
}

/**
 * Check that a number is refused, as the last count of the bins or as the least count.
 *
 * @param double count
 *   The last count of three bins.
 * @param double least_expected
 *   The least count.
 * @param enum stats_status expected_status
 *   The status.
 * @param const char *name
 *   What is refused.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_refused_number(double count, double least_expected, enum stats_status expected_status, const char *name) {
  const double before[] = {1.0, 6.0, count};
  const size_t places_before[] = {7, 8, 9};
  double expected[3];
  size_t pool_of_bin[3];
  memcpy(expected, before, sizeof(expected));
  memcpy(pool_of_bin, places_before, sizeof(pool_of_bin));
  struct stats_pools pools = {.pool_of_bin = pool_of_bin, .bin_count = 3, .pool_count = 7};
  enum stats_status status = stats_pool_bins(least_expected, expected, &pools);
  int difference = memcmp(pool_of_bin, places_before, sizeof(pool_of_bin));
  size_t failures = unit_test_report(name, "it is refused, and there is no pool", status == expected_status && pools.pool_count == 0);
  failures += unit_test_report(name, "no pool of a bin is written", difference == 0);
  return failures + unit_test_array(name, expected, before, 3);
}

/**
 * Check one sum around the largest one, which is half of the largest number.
 *
 * @param const double *bins
 *   The expected counts of three bins.
 * @param enum stats_status expected_status
 *   The status.
 * @param const char *name
 *   What the bins are.
 *
 * @return size_t
 *   0 when the check passed, otherwise 1.
 */
static size_t check_sum(const double *bins, enum stats_status expected_status, const char *name) {
  double expected[3];
  size_t pool_of_bin[] = {9, 9, 9};
  memcpy(expected, bins, sizeof(expected));
  struct stats_pools pools = {.pool_of_bin = pool_of_bin, .bin_count = 3, .pool_count = 7};
  enum stats_status status = stats_pool_bins(DBL_MAX, expected, &pools);
  size_t pool_count = (expected_status == STATS_OK) ? 1 : 0;
  size_t last_pool = (expected_status == STATS_OK) ? 0 : 9;
  bool is_written = (expected_status == STATS_OK);
  bool is_count_right = is_written ? (expected[0] == DBL_MAX / 2) : (expected[0] == bins[0]);
  bool is_right = (status == expected_status && pools.pool_count == pool_count);
  return unit_test_report("stats_pool_bins()", name, is_right && pool_of_bin[2] == last_pool && is_count_right);
}

/**
 * Check the largest sum of all bins.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_largest_sum(void) {
  static const double most[] = {DBL_MAX / 4, DBL_MAX / 4, 0.0};
  static const double too_much[] = {DBL_MAX / 4, DBL_MAX / 4, DBL_MAX * DBL_EPSILON};
  static const double infinite[] = {DBL_MAX / 2, DBL_MAX, DBL_MAX};
  size_t failures = check_sum(most, STATS_OK, "bins that expect half of the largest number are put together");
  failures += check_sum(too_much, STATS_TOO_LARGE, "bins that expect more than half of the largest number are refused");
  return failures + check_sum(infinite, STATS_TOO_LARGE, "bins whose sum is infinite are refused");
}

/**
 * The places of the block below, and the bins and pools that lie in it.
 */
#define BLOCK_COUNT 8
#define SHARED_COUNT 3

/**
 * Where the expected counts lie in the block.
 */
#define COUNTS_START 3

/**
 * Put three bins together, with the counts and the pools in one block. Both have 8 bytes for
 * each bin.
 *
 * @param size_t start
 *   The place of the block where the pools begin.
 *
 * @return bool
 *   true when pools that share a byte with the counts are refused and change nothing, and any
 *   others are written; otherwise false.
 */
static bool is_place_of_pools_right(size_t start) {
  static const double counts[SHARED_COUNT] = {6.0, 7.0, 8.0};
  double block[BLOCK_COUNT + 1] = {0.0};
  memcpy(&block[COUNTS_START], counts, sizeof(counts));
  void *place = &block[start];
  struct stats_pools pools = {.pool_of_bin = place, .bin_count = SHARED_COUNT};
  enum stats_status status = stats_pool_bins(5.0, &block[COUNTS_START], &pools);
  bool is_apart = (start + SHARED_COUNT <= COUNTS_START || start >= COUNTS_START + SHARED_COUNT);
  enum stats_status expected_status = is_apart ? STATS_OK : STATS_BAD_ARGUMENT;
  bool are_same = unit_test_are_same_numbers(&block[COUNTS_START], counts, SHARED_COUNT);
  return status == expected_status && are_same;
}

/**
 * Check pools at each place around the expected counts: right before them, over the first of
 * them, over all of them, over the last one and right behind them.
 *
 * @return size_t
 *   0 when the check passed, otherwise 1.
 */
static size_t check_overlap(void) {
  int wrong_count = 0;
  for (size_t start = 0; start <= COUNTS_START + SHARED_COUNT; start++) {
    if (!is_place_of_pools_right(start)) {
      wrong_count++;
    }
  }
  return unit_test_report("stats_pool_bins()", "the pools are refused exactly when they overlap the expected counts", wrong_count == 0);
}

/**
 * Check a number of bins whose size in bytes doesn't fit in a size_t.
 *
 * @return size_t
 *   0 when the check passed, otherwise 1.
 */
static size_t check_too_many_bins(void) {
  double expected[] = {6.0, 6.0};
  size_t pool_of_bin[] = {9, 9};
  struct stats_pools pools = {.pool_of_bin = pool_of_bin, .bin_count = SIZE_MAX / 8 + 2};
  enum stats_status status = stats_pool_bins(5.0, expected, &pools);
  bool is_untouched = (expected[0] == 6.0 && pool_of_bin[0] == 9);
  return unit_test_report("stats_pool_bins()", "more bins than a size_t has bytes for are refused", status == STATS_BAD_ARGUMENT && is_untouched);
}

/**
 * Check the calls without something that they need.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_missing_parts(void) {
  double expected[] = {6.0};
  size_t pool_of_bin[] = {9};
  struct stats_pools pools = {.pool_of_bin = pool_of_bin, .bin_count = 1, .pool_count = 7};
  struct stats_pools without_places = {.pool_of_bin = NULL, .bin_count = 1, .pool_count = 7};
  struct stats_pools without_bins = {.pool_of_bin = pool_of_bin, .bin_count = 0, .pool_count = 7};
  enum stats_status no_counts = stats_pool_bins(5.0, NULL, &pools);
  enum stats_status no_places = stats_pool_bins(5.0, expected, &without_places);
  enum stats_status no_bins = stats_pool_bins(5.0, expected, &without_bins);
  enum stats_status no_pools = stats_pool_bins(5.0, expected, NULL);
  size_t failures = unit_test_report("stats_pool_bins()", "no expected counts are refused", no_counts == STATS_BAD_ARGUMENT && pools.pool_count == 0);
  failures += unit_test_report("stats_pool_bins()", "no place for the pool of each bin is refused", no_places == STATS_BAD_ARGUMENT && without_places.pool_count == 0);
  failures += unit_test_report("stats_pool_bins()", "no bins are refused", no_bins == STATS_BAD_ARGUMENT && without_bins.pool_count == 0);
  failures += unit_test_report("stats_pool_bins()", "no place for the pools is refused", no_pools == STATS_BAD_ARGUMENT);
  return failures + unit_test_report("stats_pool_bins()", "a refused call writes no array", pool_of_bin[0] == 9 && expected[0] == 6.0);
}

/**
 * Check the calls that are refused.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_refusals(void) {
  size_t failures = check_refused_number(-1.0, 5.0, STATS_BAD_ARGUMENT, "a negative last count");
  failures += check_refused_number(NAN, 5.0, STATS_NOT_FINITE, "a last count that isn't a number");
  failures += check_refused_number(INFINITY, 5.0, STATS_NOT_FINITE, "an infinite last count");
  failures += check_refused_number(6.0, -5.0, STATS_BAD_ARGUMENT, "a negative least count");
  failures += check_refused_number(6.0, NAN, STATS_NOT_FINITE, "a least count that isn't a number");
  failures += check_refused_number(6.0, INFINITY, STATS_NOT_FINITE, "an infinite least count");
  return failures + check_missing_parts();
}

/** {@inheritdoc} */
size_t run_pool_bins_unit_tests(void) {
  size_t failures = check_pools();
  failures += check_few_bins();
  failures += check_refusals();
  failures += check_largest_sum();
  failures += check_overlap();
  failures += check_too_many_bins();
  return failures;
}
