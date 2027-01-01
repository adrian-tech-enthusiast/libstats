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
 * @file holm_chosen_unit_tests.c
 * @brief The unit tests of stats_holm_adjust_chosen().
 */

#include <math.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <test.h>
#include "../include/stats.h"
#include "holm_chosen_unit_tests.h"

/**
 * Room for the name of a check.
 */
#define NAME_SIZE 256

/**
 * The number of tests in each case of the table.
 */
#define TEST_COUNT 5

/**
 * The number of tests whose every choice is compared, and the number of these choices.
 */
#define COMPARED_COUNT 8
#define CHOICE_COUNT 256

/**
 * What an output holds before the call. Where no chosen test is, it must hold it afterwards.
 */
#define UNTOUCHED 99.0

/**
 * Some tests, the chosen ones among them, and what the procedure makes of those.
 */
struct chosen_case {

  /**
   * What the case is, for the line of the check.
   *
   * @var const char *name.
   */
  const char *name;

  /**
   * The p-value of each test.
   *
   * @var double p_values[TEST_COUNT].
   */
  double p_values[TEST_COUNT];

  /**
   * Which tests are chosen.
   *
   * @var bool is_chosen[TEST_COUNT].
   */
  bool is_chosen[TEST_COUNT];

  /**
   * The results: the adjusted p-value of a chosen test, and UNTOUCHED for the others.
   *
   * @var double adjusted[TEST_COUNT].
   */
  double adjusted[TEST_COUNT];
};

/**
 * The cases, worked out by hand. Every number is a fraction whose denominator is a power of
 * 2, so all products are exact, and the checks have no tolerance.
 *
 * With three chosen tests, for example, the smallest p-value counts three times, the next one
 * twice, and the largest one once: 0.125, 0.25 and 0.375 give 0.375, 0.5 and 0.375, and the
 * last one gets the 0.5 before it.
 */
static const struct chosen_case chosen_cases[] = {
  {"the first, the middle and the last test", {0.125, NAN, 0.25, 2.0, 0.375}, {true, false, true, false, true}, {0.375, UNTOUCHED, 0.5, UNTOUCHED, 0.5}},
  {"the same p-values in the opposite order", {0.375, 2.0, 0.25, NAN, 0.125}, {true, false, true, false, true}, {0.5, UNTOUCHED, 0.5, UNTOUCHED, 0.375}},
  {"the tests between the first and the last one", {NAN, 0.0625, 0.5, 0.125, 2.0}, {false, true, true, true, false}, {UNTOUCHED, 0.1875, 0.5, 0.25, UNTOUCHED}},
  {"only the first test", {0.25, NAN, 2.0, 0.0, 0.5}, {true, false, false, false, false}, {0.25, UNTOUCHED, UNTOUCHED, UNTOUCHED, UNTOUCHED}},
  {"only the middle test", {0.0, NAN, 0.25, 2.0, 0.5}, {false, false, true, false, false}, {UNTOUCHED, UNTOUCHED, 0.25, UNTOUCHED, UNTOUCHED}},
  {"only the last test", {0.0, NAN, 2.0, 0.5, 0.25}, {false, false, false, false, true}, {UNTOUCHED, UNTOUCHED, UNTOUCHED, UNTOUCHED, 0.25}},
  {"a smaller, an equal and a larger p-value that don't count", {0.0625, 0.25, 0.25, 0.5, 0.75}, {false, true, false, true, false}, {UNTOUCHED, 0.5, UNTOUCHED, 0.5, UNTOUCHED}},
  {"two equal p-values beside a third one that doesn't count", {0.25, 0.25, 0.25, NAN, NAN}, {true, false, true, false, false}, {0.5, UNTOUCHED, 0.5, UNTOUCHED, UNTOUCHED}},
  {"all tests", {0.03125, 0.5, 0.125, 0.0625, 0.25}, {true, true, true, true, true}, {0.15625, 0.5, 0.375, 0.25, 0.5}},
  {"no test", {0.25, NAN, 2.0, 0.0, 0.5}, {false, false, false, false, false}, {UNTOUCHED, UNTOUCHED, UNTOUCHED, UNTOUCHED, UNTOUCHED}},
};

/**
 * Check the order of the chosen tests: each one is there once, equal p-values stay as they stand,
 * and the places behind them stay as they were.
 *
 * @param const char *name
 *   What the case is.
 * @param const struct chosen_case *family
 *   The case.
 * @param const size_t *order
 *   The order, with 77 at each place before the call.
 *
 * @return size_t
 *   0 when the check passed, otherwise 1.
 */
static size_t check_order(const char *name, const struct chosen_case *family, const size_t *order) {
  size_t chosen_count = 0;
  bool is_right = true;
  for (size_t i = 0; i < TEST_COUNT; i++) {
    chosen_count += family->is_chosen[i] ? 1 : 0;
  }
  for (size_t i = 0; i < TEST_COUNT; i++) {
    bool is_test = (order[i] < TEST_COUNT);
    bool is_expected = (order[i] == 77);
    if (i < chosen_count) {
      is_expected = is_test && family->is_chosen[order[i]];
    }
    is_right = is_right && is_expected;
  }
  for (size_t i = 1; is_right && i < chosen_count; i++) {
    double smaller = family->p_values[order[i - 1]];
    double larger = family->p_values[order[i]];
    is_right = (smaller < larger || (smaller == larger && order[i - 1] < order[i]));
  }
  return unit_test_report(name, "the chosen tests are in the order of their p-values", is_right);
}

/**
 * Check every case of the table.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_cases(void) {
  size_t failures = 0;
  for (size_t i = 0; i < sizeof(chosen_cases) / sizeof(chosen_cases[0]); i++) {
    const struct chosen_case *family = &chosen_cases[i];
    double adjusted[TEST_COUNT] = {UNTOUCHED, UNTOUCHED, UNTOUCHED, UNTOUCHED, UNTOUCHED};
    size_t order[TEST_COUNT] = {77, 77, 77, 77, 77};
    enum stats_status status = stats_holm_adjust_chosen(family->p_values, family->is_chosen, adjusted, order, TEST_COUNT);
    char name[NAME_SIZE];
    snprintf(name, sizeof(name), "stats_holm_adjust_chosen(), %s", family->name);
    failures += unit_test_report(name, "it is accepted", status == STATS_OK);
    failures += unit_test_array(name, adjusted, family->adjusted, TEST_COUNT);
    failures += check_order(name, family, order);
  }
  return failures;
}

/**
 * Adjust the chosen tests by hand: collect their p-values, adjust them alone, and put each
 * result back at the place of its test.
 *
 * @param const double p_values[COMPARED_COUNT]
 *   The p-values of all tests.
 * @param const bool is_chosen[COMPARED_COUNT]
 *   Which tests are chosen.
 * @param double adjusted_out[COMPARED_COUNT]
 *   Receives the results at the places of the chosen tests.
 *
 * @return enum stats_status
 *   The answer of stats_holm_adjust().
 */
static enum stats_status adjust_collected(const double p_values[COMPARED_COUNT], const bool is_chosen[COMPARED_COUNT], double adjusted_out[COMPARED_COUNT]) {
  size_t places[COMPARED_COUNT] = {0};
  double collected[COMPARED_COUNT] = {0.0};
  double adjusted[COMPARED_COUNT] = {0.0};
  size_t order[COMPARED_COUNT];
  size_t collected_count = 0;
  for (size_t i = 0; i < COMPARED_COUNT; i++) {
    if (is_chosen[i]) {
      places[collected_count] = i;
      collected[collected_count] = p_values[i];
      collected_count++;
    }
  }
  enum stats_status status = stats_holm_adjust(collected, adjusted, order, collected_count);
  for (size_t i = 0; i < collected_count; i++) {
    adjusted_out[places[i]] = adjusted[i];
  }
  return status;
}

/**
 * Compare one choice with the same tests collected, bit for bit.
 *
 * @param unsigned int choice
 *   The choice: test i is chosen when bit i is set.
 *
 * @return bool
 *   true when both ways give the same; otherwise false.
 */
static bool is_same_as_collected(unsigned int choice) {
  static const double p_values[COMPARED_COUNT] = {0.3, 0.01, 0.07, 0.07, 1.0, 0.0, 0.1, 0.013};
  bool is_chosen[COMPARED_COUNT];
  double adjusted[COMPARED_COUNT];
  double expected[COMPARED_COUNT];
  size_t order[COMPARED_COUNT];
  for (size_t i = 0; i < COMPARED_COUNT; i++) {
    is_chosen[i] = (((choice >> i) & 1U) != 0);
    adjusted[i] = UNTOUCHED;
    expected[i] = UNTOUCHED;
  }
  enum stats_status expected_status = adjust_collected(p_values, is_chosen, expected);
  enum stats_status status = stats_holm_adjust_chosen(p_values, is_chosen, adjusted, order, COMPARED_COUNT);
  bool is_same = unit_test_are_same_numbers(adjusted, expected, COMPARED_COUNT);
  return status == STATS_OK && expected_status == STATS_OK && is_same;
}

/**
 * Compare every choice of 8 tests with the same tests collected.
 *
 * @return size_t
 *   0 when the check passed, otherwise 1.
 */
static size_t check_every_choice(void) {
  size_t mismatches = 0;
  for (unsigned int choice = 0; choice < CHOICE_COUNT; choice++) {
    bool is_same = is_same_as_collected(choice);
    mismatches += is_same ? 0 : 1;
  }
  char name[NAME_SIZE];
  snprintf(name, sizeof(name), "every choice of 8 tests gives what these tests give alone (%zu mismatches)", mismatches);
  return unit_test_report("stats_holm_adjust_chosen()", name, mismatches == 0);
}

/**
 * Check that a call is refused and writes nothing.
 *
 * @param const char *name
 *   What is refused.
 * @param double p_value
 *   The p-value of the last test; the one of the first test is right.
 *
 * @return size_t
 *   0 when the check passed, otherwise 1.
 */
static size_t check_refused_p_value(const char *name, double p_value) {
  static const bool is_chosen[] = {true, false, true};
  const double p_values[] = {0.25, 0.25, p_value};
  double adjusted[] = {UNTOUCHED, UNTOUCHED, UNTOUCHED};
  size_t order[] = {7, 7, 7};
  enum stats_status status = stats_holm_adjust_chosen(p_values, is_chosen, adjusted, order, 3);
  bool is_untouched = (adjusted[0] == UNTOUCHED && adjusted[1] == UNTOUCHED && adjusted[2] == UNTOUCHED);
  bool is_order_untouched = (order[0] == 7 && order[1] == 7 && order[2] == 7);
  return unit_test_report("stats_holm_adjust_chosen()", name, status == STATS_NO_PROBABILITY && is_untouched && is_order_untouched);
}

/**
 * Check a NULL for each array: with a test, it is refused, also when that test isn't chosen.
 * Without a test, there is nothing to do.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_missing_arrays(void) {
  double p_value = 0.25;
  bool is_chosen = true;
  bool is_left_out = false;
  double adjusted = UNTOUCHED;
  size_t order = 7;
  enum stats_status without_input = stats_holm_adjust_chosen(NULL, &is_chosen, &adjusted, &order, 1);
  enum stats_status without_choice = stats_holm_adjust_chosen(&p_value, NULL, &adjusted, &order, 1);
  enum stats_status without_output = stats_holm_adjust_chosen(&p_value, &is_chosen, NULL, &order, 1);
  enum stats_status without_order = stats_holm_adjust_chosen(&p_value, &is_chosen, &adjusted, NULL, 1);
  enum stats_status without_need = stats_holm_adjust_chosen(NULL, &is_left_out, &adjusted, &order, 1);
  enum stats_status without_tests = stats_holm_adjust_chosen(NULL, NULL, NULL, NULL, 0);
  size_t failures = unit_test_report("stats_holm_adjust_chosen()", "no p-values are refused", without_input == STATS_BAD_ARGUMENT);
  failures += unit_test_report("stats_holm_adjust_chosen()", "no choice is refused, and isn't taken for all tests", without_choice == STATS_BAD_ARGUMENT);
  failures += unit_test_report("stats_holm_adjust_chosen()", "no place for the result is refused", without_output == STATS_BAD_ARGUMENT);
  failures += unit_test_report("stats_holm_adjust_chosen()", "no place for the order is refused", without_order == STATS_BAD_ARGUMENT);
  failures += unit_test_report("stats_holm_adjust_chosen()", "no p-values are refused, also when no test is chosen", without_need == STATS_BAD_ARGUMENT);
  failures += unit_test_report("stats_holm_adjust_chosen()", "a refused NULL writes nothing", adjusted == UNTOUCHED && order == 7);
  failures += unit_test_report("stats_holm_adjust_chosen()", "no arrays and no tests are accepted", without_tests == STATS_OK);
  return failures;
}

/**
 * A block for the choice and the results: the choice of 8 tests is as large as one double, and the
 * results of 8 tests as large as 8 of them.
 */
#define BLOCK_COUNT 17

/**
 * The place of the choice in the block, in the middle.
 */
#define CHOICE_PLACE 8

/**
 * Adjust 8 chosen tests, with the choice and the results in one block.
 *
 * @param size_t start
 *   The place of the block where the results begin.
 *
 * @return bool
 *   true when results that share a byte with the choice are refused and change nothing, and any
 *   others are written; otherwise false.
 */
static bool is_place_of_results_right(size_t start) {
  static const double p_values[COMPARED_COUNT] = {0.25, 0.25, 0.25, 0.25, 0.25, 0.25, 0.25, 0.25};
  static const bool every_test[COMPARED_COUNT] = {true, true, true, true, true, true, true, true};
  double block[BLOCK_COUNT] = {0.0};
  size_t order[COMPARED_COUNT];
  void *choice = &block[CHOICE_PLACE];
  memcpy(choice, every_test, sizeof(every_test));
  enum stats_status status = stats_holm_adjust_chosen(p_values, choice, &block[start], order, COMPARED_COUNT);
  bool is_apart = (start + COMPARED_COUNT <= CHOICE_PLACE || start > CHOICE_PLACE);
  enum stats_status expected_status = is_apart ? STATS_OK : STATS_BAD_ARGUMENT;
  int difference = memcmp(choice, every_test, sizeof(every_test));
  return status == expected_status && difference == 0;
}

/**
 * Check results at each place around the choice: right in front of it, over it, and right behind
 * it.
 *
 * @return size_t
 *   0 when the check passed, otherwise 1.
 */
static size_t check_places_of_results(void) {
  int wrong_count = 0;
  for (size_t start = 0; start + COMPARED_COUNT <= BLOCK_COUNT; start++) {
    if (!is_place_of_results_right(start)) {
      wrong_count++;
    }
  }
  return unit_test_report("stats_holm_adjust_chosen()", "an output is refused exactly when it overlaps the choice", wrong_count == 0);
}

/**
 * Check that the output must not overlap an input.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_overlap(void) {
  static const bool is_chosen[] = {true, true};
  static const double p_values[] = {0.25, 0.25};
  double values[] = {0.25, 0.25, UNTOUCHED};
  size_t order[] = {7, 7};

  // The choice is read from the bytes of the results.
  double results[] = {UNTOUCHED, UNTOUCHED};
  const void *result_bytes = results;
  const bool *choice_in_results = result_bytes;
  enum stats_status same = stats_holm_adjust_chosen(values, is_chosen, values, order, 2);
  enum stats_status behind = stats_holm_adjust_chosen(values, is_chosen, &values[1], order, 2);
  enum stats_status over_choice = stats_holm_adjust_chosen(p_values, choice_in_results, results, order, 2);
  bool is_untouched = (values[0] == 0.25 && values[1] == 0.25 && values[2] == UNTOUCHED);
  bool is_order_untouched = (order[0] == 7 && order[1] == 7);
  size_t failures = unit_test_report("stats_holm_adjust_chosen()", "one array for the p-values and the output is refused", same == STATS_BAD_ARGUMENT);
  failures += unit_test_report("stats_holm_adjust_chosen()", "an output that starts inside the p-values is refused", behind == STATS_BAD_ARGUMENT);
  failures += unit_test_report("stats_holm_adjust_chosen()", "a refused overlap with the p-values writes nothing", is_untouched && is_order_untouched);
  failures += unit_test_report("stats_holm_adjust_chosen()", "an output over the choice is refused", over_choice == STATS_BAD_ARGUMENT);
  failures += unit_test_report("stats_holm_adjust_chosen()", "a refused overlap with the choice writes nothing", results[0] == UNTOUCHED && results[1] == UNTOUCHED);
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
  static const bool is_chosen[] = {true, true};
  double adjusted[] = {UNTOUCHED, UNTOUCHED};
  double *numbers = &block[NUMBER_PLACE];
  const double *input = are_results_shared ? p_values : numbers;
  double *results = are_results_shared ? numbers : adjusted;
  void *order = &block[start];
  enum stats_status status = stats_holm_adjust_chosen(input, is_chosen, results, order, 2);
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
  size_t failures = unit_test_report("stats_holm_adjust_chosen()", "an order is refused exactly when it overlaps the p-values", is_right_for_input);
  return failures + unit_test_report("stats_holm_adjust_chosen()", "an order is refused exactly when it overlaps the results", is_right_for_results);
}

/**
 * Check an order over the choice, which is read from the bytes of the order.
 *
 * @return size_t
 *   0 when the check passed, otherwise 1.
 */
static size_t check_order_over_choice(void) {
  static const double p_values[] = {0.25, 0.25};
  double adjusted[] = {UNTOUCHED, UNTOUCHED};
  size_t order[] = {0, 0};
  const void *order_bytes = order;
  const bool *choice_in_order = order_bytes;
  enum stats_status status = stats_holm_adjust_chosen(p_values, choice_in_order, adjusted, order, 2);
  bool is_untouched = (adjusted[0] == UNTOUCHED && order[0] == 0 && order[1] == 0);
  return unit_test_report("stats_holm_adjust_chosen()", "an order over the choice is refused", status == STATS_BAD_ARGUMENT && is_untouched);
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
  const bool is_chosen[] = {true, true};
  double adjusted[] = {UNTOUCHED, UNTOUCHED};
  size_t order[] = {7, 7};
  enum stats_status status = stats_holm_adjust_chosen(p_values, is_chosen, adjusted, order, SIZE_MAX / 8 + 2);
  bool is_untouched = (adjusted[0] == UNTOUCHED && adjusted[1] == UNTOUCHED);
  bool is_order_untouched = (order[0] == 7 && order[1] == 7);
  return unit_test_report("stats_holm_adjust_chosen()", "more tests than a size_t has bytes for are refused", status == STATS_BAD_ARGUMENT && is_untouched && is_order_untouched);
}

/** {@inheritdoc} */
size_t run_holm_chosen_unit_tests(void) {
  size_t failures = check_cases();
  failures += check_every_choice();
  failures += check_refused_p_value("a chosen p-value below 0 is refused", -0.125);
  failures += check_refused_p_value("a chosen p-value above 1 is refused", 1.125);
  failures += check_refused_p_value("a chosen p-value that is NaN is refused", NAN);
  failures += check_refused_p_value("a chosen p-value that is infinite is refused", INFINITY);
  failures += check_missing_arrays();
  failures += check_overlap();
  failures += check_places_of_results();
  failures += check_places_of_order();
  failures += check_order_over_choice();
  failures += check_too_many_tests();
  return failures;
}
