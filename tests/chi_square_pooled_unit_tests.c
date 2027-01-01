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
 * @file chi_square_pooled_unit_tests.c
 * @brief Unit tests for the chi-square statistic of pooled bins.
 */

#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <test.h>
#include "../include/stats.h"
#include "chi_square_pooled_unit_tests.h"

/**
 * The room for the name of a check.
 */
#define NAME_SIZE 256

/**
 * What an output holds before a call.
 */
#define UNTOUCHED (-77.0)

/**
 * The most bins of a comparison.
 */
#define MOST_BINS 40

/**
 * The statistic of some bins and the number of their pools.
 */
struct pooled_result {

  /**
   * The status.
   *
   * @var enum stats_status status.
   */
  enum stats_status status;

  /**
   * The statistic.
   *
   * @var double statistic.
   */
  double statistic;

  /**
   * The number of pools.
   *
   * @var size_t pool_count.
   */
  size_t pool_count;
};

/**
 * Check an example that can be calculated by hand: the pools expect 5, 6 and 9, and have 4, 4 and
 * 12.
 *
 * @return int
 *   The number of failed checks.
 */
static int check_known_answer(void) {
  static const double observed[] = {3.0, 1.0, 4.0, 8.0, 4.0};
  static const double expected[] = {1.0, 4.0, 6.0, 7.0, 2.0};
  double statistic = UNTOUCHED;
  size_t pool_count = 0;
  enum stats_status status = stats_chi_square_pooled(5.0, observed, expected, 5, &statistic, &pool_count);
  int failures = unit_test_report("stats_chi_square_pooled()", status == STATS_OK && pool_count == 3, "five bins give three pools");
  failures += unit_test_value("the statistic of three pools", statistic, 1.0 / 5.0 + 4.0 / 6.0 + 9.0 / 9.0, 0.0);
  double alone = UNTOUCHED;
  enum stats_status without_count = stats_chi_square_pooled(5.0, observed, expected, 5, &alone, NULL);
  return failures + unit_test_report("stats_chi_square_pooled()", without_count == STATS_OK && alone == statistic, "the number of pools may be left out");
}

/**
 * Get the same results with an array for each step: pool the expected counts, pool the observed
 * ones, and compare them.
 *
 * @param double least_expected
 *   The least count.
 * @param const double *observed
 *   The observed counts.
 * @param const double *expected
 *   The expected counts.
 * @param size_t bin_count
 *   The number of bins, at most MOST_BINS.
 *
 * @return struct pooled_result
 *   The status of the step that refused, or of the last one, and its results.
 */
static struct pooled_result compare_step_by_step(double least_expected, const double *observed, const double *expected, size_t bin_count) {
  double pooled_expected[MOST_BINS];
  double pooled_observed[MOST_BINS];
  size_t pool_of_bin[MOST_BINS];
  struct stats_pools pools = {.pool_of_bin = pool_of_bin, .bin_count = bin_count};
  struct pooled_result result = {.status = STATS_OK, .statistic = NAN, .pool_count = 0};
  memcpy(pooled_expected, expected, bin_count * sizeof(*expected));
  result.status = stats_pool_bins(least_expected, pooled_expected, &pools);
  if (result.status != STATS_OK) {
    return result;
  }
  result.pool_count = pools.pool_count;
  result.status = stats_pool_counts(&pools, observed, pooled_observed);
  if (result.status == STATS_OK) {
    result.status = stats_chi_square(pooled_observed, pooled_expected, pools.pool_count, &result.statistic);
  }
  return result;
}

/**
 * Tell whether one call gives what the steps give, to the last bit.
 *
 * @param double least_expected
 *   The least count.
 * @param const double *observed
 *   The observed counts.
 * @param const double *expected
 *   The expected counts.
 * @param size_t bin_count
 *   The number of bins, at most MOST_BINS.
 *
 * @return bool
 *   true when it does; otherwise false.
 */
static bool is_like_step_by_step(double least_expected, const double *observed, const double *expected, size_t bin_count) {
  struct pooled_result steps = compare_step_by_step(least_expected, observed, expected, bin_count);
  struct pooled_result call = {.status = STATS_OK, .statistic = UNTOUCHED, .pool_count = 99};
  call.status = stats_chi_square_pooled(least_expected, observed, expected, bin_count, &call.statistic, &call.pool_count);
  bool is_same_number = unit_test_are_same_numbers(&call.statistic, &steps.statistic, 1);
  return call.status == steps.status && call.pool_count == steps.pool_count && is_same_number;
}

/**
 * Compare both ways for every number of bins up to MOST_BINS. The counts have many decimals, so
 * another order of the additions would show in the last bits.
 *
 * @param double least_expected
 *   The least count.
 *
 * @return int
 *   0 when the check passed, otherwise 1.
 */
static int check_every_number_of_bins(double least_expected) {
  double observed[MOST_BINS];
  double expected[MOST_BINS];
  size_t mismatches = 0;
  for (size_t bin = 0; bin < MOST_BINS; bin++) {
    observed[bin] = (double)((bin * 7) % 5) / 3.0;
    expected[bin] = (double)((bin * 5) % 11) / 7.0;
  }
  for (size_t first = 0; first < MOST_BINS; first++) {
    for (size_t end = first + 1; end <= MOST_BINS; end++) {
      bool is_same = is_like_step_by_step(least_expected, &observed[first], &expected[first], end - first);
      mismatches += is_same ? 0 : 1;
    }
  }
  char name[NAME_SIZE];
  snprintf(name, sizeof(name), "a least count of %g gives what the three steps give (%zu mismatches)", least_expected, mismatches);
  return unit_test_report("stats_chi_square_pooled()", mismatches == 0, name);
}

/**
 * Check sums that only the rounding keeps below the least count, and a pool that expects nothing.
 *
 * @return int
 *   The number of failed checks.
 */
static int check_rounded_sums(void) {
  static const double observed[] = {1.0, 2.0, 3.0, 4.0, 5.0};
  static const double at_start[] = {0.1, 0.2, 4.1, 0.6, 6.0};
  static const double at_end[] = {6.0, 0.1, 0.2, 4.1, 0.6};
  static const double next_at_end[] = {1.0, 1.0, 1.0, 2.0, 5.0 - 4 * DBL_EPSILON};
  static const double next_in_middle[] = {1.0, 1.0, 3.0, 5.0 - 4 * DBL_EPSILON, 6.0};
  static const double nothing[] = {0.0, 0.0, 0.0, 0.0, 0.0};
  bool is_start_same = is_like_step_by_step(5.0, observed, at_start, 5);
  bool is_end_same = is_like_step_by_step(5.0, observed, at_end, 5);
  bool is_next_end_same = is_like_step_by_step(5.0, observed, next_at_end, 5);
  bool is_next_middle_same = is_like_step_by_step(5.0, observed, next_in_middle, 5);
  bool is_infinite_same = is_like_step_by_step(5.0, observed, nothing, 5);
  double statistic = UNTOUCHED;
  enum stats_status status = stats_chi_square_pooled(5.0, observed, nothing, 5, &statistic, NULL);
  int failures = unit_test_report("stats_chi_square_pooled()", is_start_same && is_end_same, "a sum that only the rounding keeps below the least count is enough here too");
  failures += unit_test_report("stats_chi_square_pooled()", is_next_end_same && is_next_middle_same, "the additions of one pool don't count for the next one here either");
  failures += unit_test_report("stats_chi_square_pooled()", status == STATS_OK && is_infinite_same, "a pool that expects nothing is accepted");
  return failures + unit_test_value("something observed where nothing is expected", statistic, INFINITY, 0.0);
}

/**
 * Check one call that is refused: the statistic is NaN then, and the number of pools 0.
 *
 * @param double least_expected
 *   The least count.
 * @param const double *observed
 *   The observed counts.
 * @param const double *expected
 *   The expected counts.
 * @param size_t bin_count
 *   The number of bins.
 * @param enum stats_status expected_status
 *   The status.
 * @param const char *name
 *   What is refused.
 *
 * @return int
 *   0 when the check passed, otherwise 1.
 */
static int check_refused(double least_expected, const double *observed, const double *expected, size_t bin_count, enum stats_status expected_status, const char *name) {
  double statistic = UNTOUCHED;
  size_t pool_count = 7;
  enum stats_status status = stats_chi_square_pooled(least_expected, observed, expected, bin_count, &statistic, &pool_count);
  bool is_nan = isnan(statistic);
  return unit_test_report("stats_chi_square_pooled()", status == expected_status && is_nan && pool_count == 0, name);
}

/**
 * Check the calls that are refused.
 *
 * @return int
 *   The number of failed checks.
 */
static int check_refusals(void) {
  static const double right[] = {6.0, 6.0};
  static const double negative[] = {6.0, -1.0};
  static const double no_number[] = {6.0, NAN};
  static const double too_much[] = {DBL_MAX / 2, DBL_MAX / 4};
  int failures = check_refused(5.0, NULL, right, 2, STATS_BAD_ARGUMENT, "no observed counts are refused");
  failures += check_refused(5.0, right, NULL, 2, STATS_BAD_ARGUMENT, "no expected counts are refused");
  failures += check_refused(5.0, right, right, 0, STATS_BAD_ARGUMENT, "no bins are refused");
  failures += check_refused(-5.0, right, right, 2, STATS_BAD_ARGUMENT, "a negative least count is refused");
  failures += check_refused(INFINITY, right, right, 2, STATS_NOT_FINITE, "an infinite least count is refused");
  failures += check_refused(5.0, negative, right, 2, STATS_BAD_ARGUMENT, "a negative observed count is refused");
  failures += check_refused(5.0, no_number, right, 2, STATS_NOT_FINITE, "an observed count that is NaN is refused");
  failures += check_refused(5.0, right, negative, 2, STATS_BAD_ARGUMENT, "a negative expected count is refused");
  failures += check_refused(5.0, right, no_number, 2, STATS_NOT_FINITE, "an expected count that is NaN is refused");
  failures += check_refused(5.0, right, too_much, 2, STATS_TOO_LARGE, "bins that expect too much together are refused");
  size_t pool_count = 7;
  enum stats_status without_place = stats_chi_square_pooled(5.0, right, right, 2, NULL, &pool_count);
  return failures + unit_test_report("stats_chi_square_pooled()", without_place == STATS_BAD_ARGUMENT && pool_count == 0, "no place for the statistic is refused");
}

/** {@inheritdoc} */
int run_chi_square_pooled_unit_tests(void) {
  int failures = check_known_answer();
  failures += check_every_number_of_bins(0.0);
  failures += check_every_number_of_bins(0.75);
  failures += check_every_number_of_bins(2.0);
  failures += check_every_number_of_bins(5.0);
  failures += check_every_number_of_bins(1000.0);
  failures += check_rounded_sums();
  failures += check_refusals();
  return (failures == 0) ? EXIT_SUCCESS : EXIT_FAILURE;
}
