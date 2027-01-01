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
 * @file holm_unit_tests.c
 * @brief The unit tests of stats_holm_adjust().
 */

#include <math.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <test.h>
#include "../include/stats.h"
#include "holm_unit_tests.h"

/**
 * Room for the name of a check.
 */
#define NAME_SIZE 256

/**
 * The largest number of tests in a case of the table.
 */
#define MOST_TESTS 6

/**
 * The largest number of tests that are compared with the definition.
 */
#define LARGEST_FAMILY 40

/**
 * What an output holds before a call that must not write it.
 */
#define UNTOUCHED (-77.0)

/**
 * The p-values of some tests, and what the procedure makes of them.
 */
struct holm_case {

  /**
   * What the case is, for the line of the check.
   *
   * @var const char *name.
   */
  const char *name;

  /**
   * The number of tests.
   *
   * @var size_t count.
   */
  size_t count;

  /**
   * The p-value of each test.
   *
   * @var double p_values[MOST_TESTS].
   */
  double p_values[MOST_TESTS];

  /**
   * The adjusted p-value of each test.
   *
   * @var double adjusted[MOST_TESTS].
   */
  double adjusted[MOST_TESTS];
};

/**
 * The cases, worked out by hand. Every number is a fraction whose denominator is a power
 * of 2, so all products are exact, and the checks have no tolerance.
 */
static const struct holm_case holm_cases[] = {
  {"a single test", 1, {0.25}, {0.25}},
  {"two tests", 2, {0.0625, 0.5}, {0.125, 0.5}},
  {"two tests that meet", 2, {0.125, 0.25}, {0.25, 0.25}},
  {"the larger term of an earlier test", 3, {0.125, 0.25, 0.375}, {0.375, 0.5, 0.5}},
  {"three equal p-values", 3, {0.25, 0.25, 0.25}, {0.75, 0.75, 0.75}},
  {"a tie of the smallest two", 3, {0.5, 0.25, 0.25}, {0.75, 0.75, 0.75}},
  {"nothing above 1", 3, {0.5, 0.5, 0.5}, {1.0, 1.0, 1.0}},
  {"sorted p-values", 3, {0.015625, 0.03125, 0.0625}, {0.046875, 0.0625, 0.0625}},
  {"the same ones reversed", 3, {0.0625, 0.03125, 0.015625}, {0.0625, 0.0625, 0.046875}},
  {"six tests", 6, {0.03125, 0.5, 0.125, 0.0625, 0.25, 0.375}, {0.1875, 0.75, 0.5, 0.3125, 0.75, 0.75}},
  {"a p-value of 0", 2, {0.0, 0.5}, {0.0, 0.5}},
  {"a p-value of 1", 2, {1.0, 0.25}, {1.0, 0.5}},
};

/**
 * Check one adjustment.
 *
 * @param const char *name
 *   What it is.
 * @param const double *p_values
 *   The p-values, at most LARGEST_FAMILY.
 * @param size_t count
 *   Their number.
 * @param const double *expected
 *   The adjusted p-values that must come out.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_adjustment(const char *name, const double *p_values, size_t count, const double *expected) {
  double adjusted[LARGEST_FAMILY] = {0.0};
  size_t order[LARGEST_FAMILY];
  size_t expected_order[LARGEST_FAMILY];
  enum stats_status status = stats_holm_adjust(p_values, adjusted, order, count);
  enum stats_status order_status = stats_order_from_smallest(p_values, expected_order, count);
  int difference = memcmp(order, expected_order, count * sizeof(order[0]));
  size_t failures = unit_test_report(name, "it is accepted", status == STATS_OK);
  failures += unit_test_report(name, "the order goes from the smallest p-value to the largest one", order_status == STATS_OK && difference == 0);
  failures += unit_test_array(name, adjusted, expected, count);
  return failures;
}

/**
 * Check every case of the table.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_cases(void) {
  size_t failures = 0;
  for (size_t i = 0; i < sizeof(holm_cases) / sizeof(holm_cases[0]); i++) {
    const struct holm_case *family = &holm_cases[i];
    failures += check_adjustment(family->name, family->p_values, family->count, family->adjusted);
  }
  return failures;
}

/**
 * Adjust sorted p-values as Holm defines it: step by step from the smallest one, with
 * the largest term so far.
 *
 * @param const double *sorted
 *   The p-values, the smallest one first.
 * @param size_t count
 *   Their number.
 * @param double *adjusted_out
 *   Receives the adjusted p-values.
 */
static void step_down(const double *sorted, size_t count, double *adjusted_out) {
  double largest_term = 0.0;
  for (size_t i = 0; i < count; i++) {
    double term = (double)(count - i) * sorted[i];
    largest_term = fmax(largest_term, term);
    adjusted_out[i] = fmin(largest_term, 1.0);
  }
}

/**
 * Turn an array round.
 *
 * @param const double *values
 *   The values.
 * @param size_t count
 *   Their number.
 * @param double *reversed_out
 *   Receives them, the last one first.
 */
static void reverse(const double *values, size_t count, double *reversed_out) {
  for (size_t i = 0; i < count; i++) {
    reversed_out[i] = values[count - 1 - i];
  }
}

/**
 * Make sorted p-values: three equal ones each time, and in a large family some whose term
 * is above 1.
 *
 * @param size_t count
 *   How many to make.
 * @param double *sorted_out
 *   Receives them, the smallest one first.
 */
static void make_sorted_p_values(size_t count, double *sorted_out) {
  for (size_t i = 0; i < count; i++) {
    size_t step = i / 3;
    sorted_out[i] = (double)(step * step) / 700.0;
  }
}

/**
 * Compare the function, which doesn't sort, with the definition, which does: for sorted
 * p-values, and for the same ones reversed.
 *
 * @param size_t count
 *   The number of tests, at most LARGEST_FAMILY.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_definition(size_t count) {
  double sorted[LARGEST_FAMILY];
  double expected[LARGEST_FAMILY];
  double reversed[LARGEST_FAMILY];
  double expected_reversed[LARGEST_FAMILY];
  make_sorted_p_values(count, sorted);
  step_down(sorted, count, expected);
  reverse(sorted, count, reversed);
  reverse(expected, count, expected_reversed);

  char name[NAME_SIZE];
  snprintf(name, sizeof(name), "stats_holm_adjust(), %zu tests as the definition has them", count);
  size_t failures = check_adjustment(name, sorted, count, expected);
  snprintf(name, sizeof(name), "stats_holm_adjust(), %zu tests in the opposite order", count);
  failures += check_adjustment(name, reversed, count, expected_reversed);
  return failures;
}

/**
 * Check that a call is refused and writes nothing.
 *
 * @param const char *name
 *   What is refused.
 * @param double p_value
 *   The second one of two p-values; the first one is right.
 *
 * @return size_t
 *   0 when the check passed, otherwise 1.
 */
static size_t check_refused_p_value(const char *name, double p_value) {
  const double p_values[] = {0.25, p_value};
  double adjusted[] = {UNTOUCHED, UNTOUCHED};
  size_t order[] = {7, 7};
  enum stats_status status = stats_holm_adjust(p_values, adjusted, order, 2);
  bool is_untouched = (adjusted[0] == UNTOUCHED && adjusted[1] == UNTOUCHED);
  bool is_order_untouched = (order[0] == 7 && order[1] == 7);
  return unit_test_report("stats_holm_adjust()", name, status == STATS_NO_PROBABILITY && is_untouched && is_order_untouched);
}

/**
 * Check a NULL for each array: with a test to adjust, it is refused, and without, there
 * is nothing to do.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_missing_arrays(void) {
  double p_value = 0.25;
  double adjusted = UNTOUCHED;
  size_t order = 7;
  enum stats_status without_input = stats_holm_adjust(NULL, &adjusted, &order, 1);
  enum stats_status without_output = stats_holm_adjust(&p_value, NULL, &order, 1);
  enum stats_status without_order = stats_holm_adjust(&p_value, &adjusted, NULL, 1);
  enum stats_status without_tests = stats_holm_adjust(NULL, NULL, NULL, 0);
  size_t failures = unit_test_report("stats_holm_adjust()", "no p-values are refused", without_input == STATS_BAD_ARGUMENT);
  failures += unit_test_report("stats_holm_adjust()", "no place for the result is refused", without_output == STATS_BAD_ARGUMENT);
  failures += unit_test_report("stats_holm_adjust()", "no place for the order is refused", without_order == STATS_BAD_ARGUMENT);
  failures += unit_test_report("stats_holm_adjust()", "a refused NULL writes nothing", adjusted == UNTOUCHED && order == 7);
  failures += unit_test_report("stats_holm_adjust()", "no arrays and no tests are accepted", without_tests == STATS_OK);
  return failures;
}

/**
 * Check that the input and the output must not overlap. Two arrays that only touch are
 * fine.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_overlap(void) {
  double values[] = {0.25, 0.25, 0.25, 0.25};
  size_t order[] = {7, 7};
  enum stats_status same = stats_holm_adjust(values, values, order, 2);
  enum stats_status behind = stats_holm_adjust(values, &values[1], order, 2);
  enum stats_status before = stats_holm_adjust(&values[1], values, order, 2);
  bool is_untouched = (values[0] == 0.25 && values[1] == 0.25 && values[2] == 0.25);
  bool is_order_untouched = (order[0] == 7 && order[1] == 7);
  enum stats_status touching_after = stats_holm_adjust(values, &values[2], order, 2);
  enum stats_status touching_before = stats_holm_adjust(&values[2], values, order, 2);
  size_t failures = unit_test_report("stats_holm_adjust()", "one array for the input and the output is refused", same == STATS_BAD_ARGUMENT);
  failures += unit_test_report("stats_holm_adjust()", "an output that starts inside the input is refused", behind == STATS_BAD_ARGUMENT);
  failures += unit_test_report("stats_holm_adjust()", "an input that starts inside the output is refused", before == STATS_BAD_ARGUMENT);
  failures += unit_test_report("stats_holm_adjust()", "a refused overlap writes nothing", is_untouched && is_order_untouched);
  failures += unit_test_report("stats_holm_adjust()", "an output right after the input is accepted", touching_after == STATS_OK);
  failures += unit_test_report("stats_holm_adjust()", "an output right before the input is accepted", touching_before == STATS_OK);
  return failures;
}

/**
 * The most numbers of a block for an input or the results of two tests, and an order, at each place
 * around them.
 */
#define ORDER_BLOCK_COUNT 6

/**
 * Where the numbers of the two tests stand in the block.
 */
#define NUMBER_PLACE 2

/**
 * Adjust two tests, with an order that stands in one block with the p-values or with the results.
 *
 * @param size_t start
 *   The place of the block where the order begins.
 * @param bool are_results_shared
 *   Whether the results stand in the block; otherwise it is the p-values.
 *
 * @return bool
 *   true when an order that shares a part with the numbers is refused and changes nothing, and any
 *   other one is written; otherwise false.
 */
static bool is_place_of_order_right(size_t start, bool are_results_shared) {
  _Static_assert(sizeof(size_t) == sizeof(double), "the block needs a size_t as large as a double");
  double block[ORDER_BLOCK_COUNT] = {0.25, 0.25, 0.25, 0.25, 0.25, 0.25};
  static const double p_values[] = {0.25, 0.25};
  double adjusted[] = {UNTOUCHED, UNTOUCHED};
  double *numbers = &block[NUMBER_PLACE];
  const double *input = are_results_shared ? p_values : numbers;
  double *results = are_results_shared ? numbers : adjusted;
  void *order = &block[start];
  enum stats_status status = stats_holm_adjust(input, results, order, 2);
  bool is_apart = (start + 2 <= NUMBER_PLACE || start >= NUMBER_PLACE + 2);
  double kept = (is_apart && are_results_shared) ? 0.5 : 0.25;
  enum stats_status expected_status = is_apart ? STATS_OK : STATS_BAD_ARGUMENT;
  return status == expected_status && numbers[0] == kept && numbers[1] == kept;
}

/**
 * Check the order at each place around the p-values, and around the results.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_places_of_order(void) {
  bool is_right_for_input = true;
  bool is_right_for_results = true;
  for (size_t start = 0; start + 2 <= ORDER_BLOCK_COUNT; start++) {
    is_right_for_input = is_right_for_input && is_place_of_order_right(start, false);
    is_right_for_results = is_right_for_results && is_place_of_order_right(start, true);
  }
  size_t failures = unit_test_report("stats_holm_adjust()", "an order is refused exactly when it overlaps the p-values", is_right_for_input);
  return failures + unit_test_report("stats_holm_adjust()", "an order is refused exactly when it overlaps the results", is_right_for_results);
}

/**
 * The number of tests of a large family.
 */
#define MANY_TESTS 40000

/**
 * Check a large family. With a look at all p-values for each test, it would take seconds.
 *
 * @return size_t
 *   0 when the check passed, otherwise 1.
 */
static size_t check_many_tests(void) {
  static double p_values[MANY_TESTS];
  static double adjusted[MANY_TESTS];
  static size_t order[MANY_TESTS];
  for (size_t i = 0; i < MANY_TESTS; i++) {
    // 7919 and 40000 have no divisor in common, so each number comes once.
    p_values[i] = (double)((i * 7919) % MANY_TESTS) / (2.0 * MANY_TESTS * MANY_TESTS);
  }
  enum stats_status status = stats_holm_adjust(p_values, adjusted, order, MANY_TESTS);
  double largest_term = 0.0;
  size_t wrong_count = 0;
  for (size_t i = 0; i < MANY_TESTS; i++) {
    double p_value = (double)i / (2.0 * MANY_TESTS * MANY_TESTS);
    largest_term = fmax(largest_term, (double)(MANY_TESTS - i) * p_value);
    bool is_right = (p_values[order[i]] == p_value && adjusted[order[i]] == largest_term);
    wrong_count += is_right ? 0 : 1;
  }
  return unit_test_report("stats_holm_adjust()", "40,000 tests get their p-values and their order", status == STATS_OK && wrong_count == 0);
}

/**
 * Check a number of tests whose p-values have more bytes than fit in a size_t. Such a number
 * comes from a call that failed.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_too_many_tests(void) {
  const double p_values[] = {0.25, 0.25};
  double adjusted[] = {UNTOUCHED, UNTOUCHED};
  size_t order[] = {7, 7};
  enum stats_status status = stats_holm_adjust(p_values, adjusted, order, SIZE_MAX / 8 + 2);
  bool is_untouched = (adjusted[0] == UNTOUCHED && adjusted[1] == UNTOUCHED);
  bool is_order_untouched = (order[0] == 7 && order[1] == 7);
  return unit_test_report("stats_holm_adjust()", "more tests than a size_t has bytes for are refused", status == STATS_BAD_ARGUMENT && is_untouched && is_order_untouched);
}

/** {@inheritdoc} */
size_t run_holm_unit_tests(void) {
  size_t failures = check_cases();
  for (size_t count = 1; count <= LARGEST_FAMILY; count++) {
    failures += check_definition(count);
  }
  failures += check_refused_p_value("a p-value below 0 is refused", -0.125);
  failures += check_refused_p_value("a p-value above 1 is refused", 1.125);
  failures += check_refused_p_value("a p-value that is NaN is refused", NAN);
  failures += check_refused_p_value("an infinite p-value is refused", INFINITY);
  failures += check_missing_arrays();
  failures += check_overlap();
  failures += check_places_of_order();
  failures += check_many_tests();
  failures += check_too_many_tests();
  return failures;
}
