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
 * @file percentile_unit_tests.c
 * @brief The unit tests of stats_percentile().
 *
 * The arrays of the known answers hold the numbers from 1 to their count, so the k-th
 * smallest value is k, and each expected value is a rank worked out by hand. The other
 * arrays hold values that are hard to order.
 */

#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdio.h>
#include <string.h>
#include <test.h>
#include "../include/stats.h"
#include "percentile_unit_tests.h"

/**
 * The most values in one array.
 */
#define LARGEST_COUNT 1000

/**
 * The number of values in the array whose ranks need more than 100,000 of them.
 */
#define MANY_VALUES 250000

/**
 * How many values the arrays have that are hard to order.
 */
#define ORDERED_COUNT 5

/**
 * The step from one place of an array to the next one, for the mixed order. It is a
 * prime number that divides none of the counts, so each place is visited once.
 */
#define MIXING_STEP 103

/**
 * Room for the name of a check.
 */
#define NAME_SIZE 256

/**
 * A result that no case expects: a refused call must leave it.
 */
#define UNTOUCHED (-77.0)

/**
 * One percentile of the numbers from 1 to count.
 */
struct percentile_answer {

  /**
   * The number of values.
   *
   * @var size_t count.
   */
  size_t count;

  /**
   * The percentile, from 0.001 to 100.
   *
   * @var double percent.
   */
  double percent;

  /**
   * The rank, and so the value: percent * count / 100, rounded up.
   *
   * @var double expected.
   */
  double expected;
};

/**
 * The known answers. In the last three rows, a rank that is calculated in doubles is
 * wrong: 0.07 * 100, 0.55 * 180 and 16.1 * 1000 / 100 are a little more than 7, 99 and
 * 161.
 */
static const struct percentile_answer percentile_answers[] = {
  {1, 1, 1.0}, {1, 50, 1.0}, {1, 95, 1.0}, {1, 100, 1.0},
  {19, 1, 1.0}, {19, 50, 10.0}, {19, 95, 19.0}, {19, 100, 19.0},
  {20, 1, 1.0}, {20, 50, 10.0}, {20, 95, 19.0}, {20, 100, 20.0},
  {21, 1, 1.0}, {21, 50, 11.0}, {21, 95, 20.0}, {21, 100, 21.0},
  {100, 1, 1.0}, {100, 50, 50.0}, {100, 95, 95.0}, {100, 100, 100.0},
  {1000, 2.5, 25.0}, {1000, 97.5, 975.0}, {1000, 97.499, 975.0}, {1000, 97.501, 976.0},
  {1000, 0.001, 1.0}, {1000, 0.1, 1.0}, {1000, 0.101, 2.0}, {1000, 99.9, 999.0}, {1000, 99.999, 1000.0},
  {100, 7, 7.0},
  {180, 55, 99.0},
  {1000, 16.1, 161.0},
};

/**
 * Known answers for MANY_VALUES values. Each full part of 100,000 values and the rest have
 * their share of the rank.
 */
static const struct percentile_answer many_values_answers[] = {
  {MANY_VALUES, 0.001, 3.0},
  {MANY_VALUES, 2.5, 6250.0},
  {MANY_VALUES, 50, 125000.0},
  {MANY_VALUES, 97.5, 243750.0},
  {MANY_VALUES, 99.999, 249998.0},
  {MANY_VALUES, 100, 250000.0},
};

/**
 * One array with values that are hard to order.
 */
struct percentile_order_case {

  /**
   * What the case is, for the pass or fail line.
   *
   * @var const char *name.
   */
  const char *name;

  /**
   * The values.
   *
   * @var double values[ORDERED_COUNT].
   */
  double values[ORDERED_COUNT];

  /**
   * The values from the smallest to the largest.
   *
   * @var double sorted[ORDERED_COUNT].
   */
  double sorted[ORDERED_COUNT];
};

/**
 * Negative numbers, equal ones, neighbors, and the smallest and largest doubles.
 */
static const struct percentile_order_case percentile_order_cases[] = {
  {"negative and positive values", {2.5, -3.0, 0.0, -0.5, 7.0}, {-3.0, -0.5, 0.0, 2.5, 7.0}},
  {"equal values", {4.0, 1.0, 4.0, 1.0, 4.0}, {1.0, 1.0, 4.0, 4.0, 4.0}},
  {"one value five times", {-2.0, -2.0, -2.0, -2.0, -2.0}, {-2.0, -2.0, -2.0, -2.0, -2.0}},
  {"neighbors", {1.0 + DBL_EPSILON, 1.0, 1.0 - DBL_EPSILON, 1.0 + 2.0 * DBL_EPSILON, 0.5}, {0.5, 1.0 - DBL_EPSILON, 1.0, 1.0 + DBL_EPSILON, 1.0 + 2.0 * DBL_EPSILON}},
  {"the ends of the range", {DBL_MAX, -DBL_TRUE_MIN, DBL_TRUE_MIN, -DBL_MAX, 0.0}, {-DBL_MAX, -DBL_TRUE_MIN, 0.0, DBL_TRUE_MIN, DBL_MAX}},
};

/**
 * Tell whether a percentile of an array is right, and the array stays as it was.
 *
 * @param const double *values
 *   The values, at most LARGEST_COUNT.
 * @param const struct percentile_answer *answer
 *   The number of values, the percentile and the expected value.
 *
 * @return bool
 *   true when both are right; otherwise false.
 */
static bool is_percentile_right(const double *values, const struct percentile_answer *answer) {
  double before[LARGEST_COUNT];
  size_t size = answer->count * sizeof(double);
  memcpy(before, values, size);
  double percentile = UNTOUCHED;
  enum stats_status status = stats_percentile(answer->percent, values, answer->count, &percentile);
  int difference = memcmp(before, values, size);
  return status == STATS_OK && percentile == answer->expected && difference == 0;
}

/**
 * Check one percentile of an array.
 *
 * @param const char *order
 *   How the values stand in the array.
 * @param const double *values
 *   The values, at most LARGEST_COUNT.
 * @param const struct percentile_answer *answer
 *   The number of values, the percentile and the expected value.
 *
 * @return size_t
 *   0 when the check passed, otherwise 1.
 */
static size_t check_percentile(const char *order, const double *values, const struct percentile_answer *answer) {
  bool is_right = is_percentile_right(values, answer);
  char name[NAME_SIZE];
  snprintf(name, sizeof(name), "%g percent of %zu %s values is %g", answer->percent, answer->count, order, answer->expected);
  return unit_test_report("stats_percentile()", name, is_right);
}

/**
 * Check one known answer with the numbers in rising, in falling and in mixed order.
 *
 * @param const struct percentile_answer *answer
 *   The number of values, the percentile and the expected value.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_known_answer(const struct percentile_answer *answer) {
  double rising[LARGEST_COUNT];
  double falling[LARGEST_COUNT];
  double mixed[LARGEST_COUNT];
  for (size_t i = 0; i < answer->count; i++) {
    double value = (double)(i + 1);
    rising[i] = value;
    falling[answer->count - 1 - i] = value;
    mixed[(i * MIXING_STEP) % answer->count] = value;
  }
  size_t failures = check_percentile("rising", rising, answer);
  failures += check_percentile("falling", falling, answer);
  failures += check_percentile("mixed", mixed, answer);
  return failures;
}

/**
 * Check every rank of an array that is hard to order.
 *
 * @param const struct percentile_order_case *values
 *   The array.
 *
 * @return size_t
 *   0 when the check passed, otherwise 1.
 */
static size_t check_order(const struct percentile_order_case *values) {
  bool is_right = true;
  for (size_t rank = 1; rank <= ORDERED_COUNT; rank++) {
    // Of five values, 20 percent is the smallest, and 100 percent the largest.
    struct percentile_answer answer = {.count = ORDERED_COUNT, .percent = 20.0 * (double)rank, .expected = values->sorted[rank - 1]};
    is_right = is_right && is_percentile_right(values->values, &answer);
  }
  return unit_test_report("stats_percentile()", values->name, is_right);
}

/**
 * Check one refused call: it says why, and the result is NaN.
 *
 * @param double percent
 *   The percentile.
 * @param const double *values
 *   The values.
 * @param size_t count
 *   Their number.
 * @param enum stats_status expected
 *   The status.
 * @param const char *name
 *   What is refused.
 *
 * @return size_t
 *   0 when the check passed, otherwise 1.
 */
static size_t check_refused(double percent, const double *values, size_t count, enum stats_status expected, const char *name) {
  double percentile = UNTOUCHED;
  enum stats_status status = stats_percentile(percent, values, count, &percentile);
  bool is_nan = isnan(percentile);
  return unit_test_report("stats_percentile()", name, status == expected && is_nan);
}

/**
 * Check every call that must be refused.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_refusals(void) {
  const double values[] = {1.0, 2.0, 3.0};
  const double with_nan[] = {1.0, 2.0, NAN};
  const double with_infinity[] = {INFINITY, 2.0, 3.0};
  const double with_negative_infinity[] = {1.0, -INFINITY, 3.0};
  size_t failures = check_refused(50, NULL, 3, STATS_BAD_ARGUMENT, "no array is refused");
  failures += check_refused(50, values, 0, STATS_BAD_ARGUMENT, "no values are refused");
  failures += check_refused(0.0, values, 3, STATS_BAD_ARGUMENT, "0 percent is refused");
  failures += check_refused(0.0004, values, 3, STATS_BAD_ARGUMENT, "a percentile that is rounded to 0 is refused");
  failures += check_refused(-1.0, values, 3, STATS_BAD_ARGUMENT, "a negative percentile is refused");
  failures += check_refused(100.001, values, 3, STATS_BAD_ARGUMENT, "100.001 percent is refused");
  failures += check_refused(97.4999, values, 3, STATS_BAD_ARGUMENT, "a percentile with four decimals is refused");
  failures += check_refused(100.0 * 0.07, values, 3, STATS_BAD_ARGUMENT, "a percentile that a calculation left beside 7 is refused");
  failures += check_refused(NAN, values, 3, STATS_BAD_ARGUMENT, "a percentile of NaN is refused");
  failures += check_refused(INFINITY, values, 3, STATS_BAD_ARGUMENT, "an infinite percentile is refused");
  failures += check_refused(50, with_nan, 3, STATS_NOT_FINITE, "NaN is refused");
  failures += check_refused(50, with_infinity, 3, STATS_NOT_FINITE, "+infinity is refused");
  failures += check_refused(50, with_negative_infinity, 3, STATS_NOT_FINITE, "-infinity is refused");
  enum stats_status status = stats_percentile(50, values, 3, NULL);
  failures += unit_test_report("stats_percentile()", "no place for the result is refused", status == STATS_BAD_ARGUMENT);
  return failures;
}

/**
 * Check that the result may be written into the array, over the very value that it is: a
 * smaller or a larger one that is written before the search is over changes the answer.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_output_in_array(void) {
  double largest_first[] = {3.0, 1.0, 2.0};
  double smallest_first[] = {1.0, 3.0, 2.0};
  enum stats_status largest_status = stats_percentile(100, largest_first, 3, &largest_first[0]);
  enum stats_status smallest_status = stats_percentile(1, smallest_first, 3, &smallest_first[0]);
  bool is_largest_right = (largest_status == STATS_OK && largest_first[0] == 3.0);
  bool is_smallest_right = (smallest_status == STATS_OK && smallest_first[0] == 1.0);
  size_t failures = unit_test_report("stats_percentile()", "the largest value may be written over itself", is_largest_right);
  failures += unit_test_report("stats_percentile()", "the smallest value may be written over itself", is_smallest_right);
  return failures;
}

/**
 * Check that every percentile with three decimals is accepted, from 0.001 to 100.
 *
 * @return size_t
 *   0 when the check passed, otherwise 1.
 */
static size_t check_every_percentile(void) {
  static const double value = 5.0;
  size_t mismatches = 0;
  for (int thousandths = 1; thousandths <= 100000; thousandths++) {
    double percentile = UNTOUCHED;
    enum stats_status status = stats_percentile(thousandths / 1000.0, &value, 1, &percentile);
    mismatches += (status == STATS_OK && percentile == value) ? 0 : 1;
  }
  char name[NAME_SIZE];
  snprintf(name, sizeof(name), "every percentile with three decimals is accepted (%zu mismatches)", mismatches);
  return unit_test_report("stats_percentile()", name, mismatches == 0);
}

/**
 * Check the known answers for an array with more than 100,000 values.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_many_values(void) {
  static double values[MANY_VALUES];
  for (size_t i = 0; i < MANY_VALUES; i++) {
    values[i] = (double)(i + 1);
  }
  size_t failures = 0;
  for (size_t i = 0; i < sizeof(many_values_answers) / sizeof(many_values_answers[0]); i++) {
    const struct percentile_answer *answer = &many_values_answers[i];
    double percentile = UNTOUCHED;
    enum stats_status status = stats_percentile(answer->percent, values, answer->count, &percentile);
    char name[NAME_SIZE];
    snprintf(name, sizeof(name), "%g percent of %zu values is %g (%g)", answer->percent, answer->count, answer->expected, percentile);
    failures += unit_test_report("stats_percentile()", name, status == STATS_OK && percentile == answer->expected);
  }
  return failures;
}

/** {@inheritdoc} */
size_t run_percentile_unit_tests(void) {
  size_t failures = 0;
  for (size_t i = 0; i < sizeof(percentile_answers) / sizeof(percentile_answers[0]); i++) {
    failures += check_known_answer(&percentile_answers[i]);
  }
  for (size_t i = 0; i < sizeof(percentile_order_cases) / sizeof(percentile_order_cases[0]); i++) {
    failures += check_order(&percentile_order_cases[i]);
  }
  failures += check_every_percentile();
  failures += check_many_values();
  failures += check_refusals();
  failures += check_output_in_array();
  return failures;
}
