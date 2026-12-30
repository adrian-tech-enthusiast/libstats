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
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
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
   * @var int is_chosen[TEST_COUNT].
   */
  int is_chosen[TEST_COUNT];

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
  {"the first, the middle and the last test", {0.125, NAN, 0.25, 2.0, 0.375}, {1, 0, 1, 0, 1}, {0.375, UNTOUCHED, 0.5, UNTOUCHED, 0.5}},
  {"the same p-values in the opposite order", {0.375, 2.0, 0.25, NAN, 0.125}, {1, 0, 1, 0, 1}, {0.5, UNTOUCHED, 0.5, UNTOUCHED, 0.375}},
  {"the tests between the first and the last one", {NAN, 0.0625, 0.5, 0.125, 2.0}, {0, 1, 1, 1, 0}, {UNTOUCHED, 0.1875, 0.5, 0.25, UNTOUCHED}},
  {"only the first test", {0.25, NAN, 2.0, 0.0, 0.5}, {1, 0, 0, 0, 0}, {0.25, UNTOUCHED, UNTOUCHED, UNTOUCHED, UNTOUCHED}},
  {"only the middle test", {0.0, NAN, 0.25, 2.0, 0.5}, {0, 0, 1, 0, 0}, {UNTOUCHED, UNTOUCHED, 0.25, UNTOUCHED, UNTOUCHED}},
  {"only the last test", {0.0, NAN, 2.0, 0.5, 0.25}, {0, 0, 0, 0, 1}, {UNTOUCHED, UNTOUCHED, UNTOUCHED, UNTOUCHED, 0.25}},
  {"a smaller, an equal and a larger p-value that don't count", {0.0625, 0.25, 0.25, 0.5, 0.75}, {0, 1, 0, 1, 0}, {UNTOUCHED, 0.5, UNTOUCHED, 0.5, UNTOUCHED}},
  {"two equal p-values beside a third one that doesn't count", {0.25, 0.25, 0.25, NAN, NAN}, {1, 0, 1, 0, 0}, {0.5, UNTOUCHED, 0.5, UNTOUCHED, UNTOUCHED}},
  {"all tests", {0.03125, 0.5, 0.125, 0.0625, 0.25}, {1, 1, 1, 1, 1}, {0.15625, 0.5, 0.375, 0.25, 0.5}},
  {"any number but 0 as a yes", {0.125, 0.25, 0.375, 2.0, NAN}, {2, -1, 256, 0, 0}, {0.375, 0.5, 0.5, UNTOUCHED, UNTOUCHED}},
  {"no test", {0.25, NAN, 2.0, 0.0, 0.5}, {0, 0, 0, 0, 0}, {UNTOUCHED, UNTOUCHED, UNTOUCHED, UNTOUCHED, UNTOUCHED}},
};

/**
 * Check every case of the table.
 *
 * @return int
 *   The number of failed checks.
 */
static int check_cases(void) {
  int failures = 0;
  for (size_t i = 0; i < sizeof(chosen_cases) / sizeof(chosen_cases[0]); i++) {
    const struct chosen_case *family = &chosen_cases[i];
    double adjusted[TEST_COUNT] = {UNTOUCHED, UNTOUCHED, UNTOUCHED, UNTOUCHED, UNTOUCHED};
    int status = stats_holm_adjust_chosen(family->p_values, family->is_chosen, TEST_COUNT, adjusted);
    char name[NAME_SIZE];
    snprintf(name, sizeof(name), "stats_holm_adjust_chosen(), %s", family->name);
    failures += unit_test_report(name, status == 0, "it is accepted");
    failures += unit_test_array(name, adjusted, family->adjusted, TEST_COUNT, 0.0);
  }
  return failures;
}

/**
 * Adjust the chosen tests by hand: collect their p-values, adjust them alone, and put each
 * result back at the place of its test.
 *
 * @param const double p_values[COMPARED_COUNT]
 *   The p-values of all tests.
 * @param const int is_chosen[COMPARED_COUNT]
 *   Which tests are chosen.
 * @param double adjusted_out[COMPARED_COUNT]
 *   Receives the results at the places of the chosen tests.
 *
 * @return int
 *   The status of stats_holm_adjust().
 */
static int adjust_collected(const double p_values[COMPARED_COUNT], const int is_chosen[COMPARED_COUNT], double adjusted_out[COMPARED_COUNT]) {
  size_t places[COMPARED_COUNT] = {0};
  double collected[COMPARED_COUNT] = {0.0};
  double adjusted[COMPARED_COUNT] = {0.0};
  size_t collected_count = 0;
  for (size_t i = 0; i < COMPARED_COUNT; i++) {
    if (is_chosen[i] != 0) {
      places[collected_count] = i;
      collected[collected_count] = p_values[i];
      collected_count++;
    }
  }
  int status = stats_holm_adjust(collected, collected_count, adjusted);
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
 * @return int
 *   1 when both ways give the same, otherwise 0.
 */
static int is_same_as_collected(unsigned int choice) {
  static const double p_values[COMPARED_COUNT] = {0.3, 0.01, 0.07, 0.07, 1.0, 0.0, 0.1, 0.013};
  int is_chosen[COMPARED_COUNT];
  double adjusted[COMPARED_COUNT];
  double expected[COMPARED_COUNT];
  for (size_t i = 0; i < COMPARED_COUNT; i++) {
    is_chosen[i] = (int)((choice >> i) & 1U);
    adjusted[i] = UNTOUCHED;
    expected[i] = UNTOUCHED;
  }
  int expected_status = adjust_collected(p_values, is_chosen, expected);
  int status = stats_holm_adjust_chosen(p_values, is_chosen, COMPARED_COUNT, adjusted);
  int is_same = unit_test_are_same_numbers(adjusted, expected, COMPARED_COUNT);
  return status == 0 && expected_status == 0 && is_same != 0;
}

/**
 * Compare every choice of 8 tests with the same tests collected.
 *
 * @return int
 *   0 when the check passed, otherwise 1.
 */
static int check_every_choice(void) {
  size_t mismatches = 0;
  for (unsigned int choice = 0; choice < CHOICE_COUNT; choice++) {
    int is_same = is_same_as_collected(choice);
    mismatches += (is_same != 0) ? 0 : 1;
  }
  char name[NAME_SIZE];
  snprintf(name, sizeof(name), "every choice of 8 tests gives what these tests give alone (%zu mismatches)", mismatches);
  return unit_test_report("stats_holm_adjust_chosen()", mismatches == 0, name);
}

/**
 * Check that a call is refused and writes nothing.
 *
 * @param const char *name
 *   What is refused.
 * @param double p_value
 *   The p-value of the last test; the one of the first test is right.
 *
 * @return int
 *   0 when the check passed, otherwise 1.
 */
static int check_refused_p_value(const char *name, double p_value) {
  static const int is_chosen[] = {1, 0, 1};
  const double p_values[] = {0.25, 0.25, p_value};
  double adjusted[] = {UNTOUCHED, UNTOUCHED, UNTOUCHED};
  int status = stats_holm_adjust_chosen(p_values, is_chosen, 3, adjusted);
  int is_untouched = adjusted[0] == UNTOUCHED && adjusted[1] == UNTOUCHED && adjusted[2] == UNTOUCHED;
  return unit_test_report("stats_holm_adjust_chosen()", status == 1 && is_untouched != 0, name);
}

/**
 * Check a NULL for each array: with a test, it is refused, also when that test isn't chosen.
 * Without a test, there is nothing to do.
 *
 * @return int
 *   The number of failed checks.
 */
static int check_missing_arrays(void) {
  double p_value = 0.25;
  int is_chosen = 1;
  int is_left_out = 0;
  double adjusted = UNTOUCHED;
  int without_input = stats_holm_adjust_chosen(NULL, &is_chosen, 1, &adjusted);
  int without_choice = stats_holm_adjust_chosen(&p_value, NULL, 1, &adjusted);
  int without_output = stats_holm_adjust_chosen(&p_value, &is_chosen, 1, NULL);
  int without_need = stats_holm_adjust_chosen(NULL, &is_left_out, 1, &adjusted);
  int without_tests = stats_holm_adjust_chosen(NULL, NULL, 0, NULL);
  int failures = unit_test_report("stats_holm_adjust_chosen()", without_input == 1, "no p-values are refused");
  failures += unit_test_report("stats_holm_adjust_chosen()", without_choice == 1, "no choice is refused, and isn't taken for all tests");
  failures += unit_test_report("stats_holm_adjust_chosen()", without_output == 1, "no place for the result is refused");
  failures += unit_test_report("stats_holm_adjust_chosen()", without_need == 1, "no p-values are refused, also when no test is chosen");
  failures += unit_test_report("stats_holm_adjust_chosen()", adjusted == UNTOUCHED, "a refused NULL writes nothing");
  failures += unit_test_report("stats_holm_adjust_chosen()", without_tests == 0, "no arrays and no tests are accepted");
  return failures;
}

/**
 * The places of the block below, and the first byte of the choice in it: the choice begins in
 * the middle of one place and ends in the middle of the next one.
 */
#define BLOCK_COUNT 8
#define CHOICE_START 28

/**
 * Adjust two chosen tests, with the choice and the results in one block.
 *
 * @param size_t start
 *   The place of the block where the results begin.
 *
 * @return int
 *   1 when results that share a byte with the choice are refused and change nothing, and any
 *   others are written; otherwise 0.
 */
static int is_place_of_results_right(size_t start) {
  static const double p_values[] = {0.25, 0.25};
  static const int both[] = {1, 1};
  double block[BLOCK_COUNT] = {0.0};
  unsigned char *bytes = (unsigned char *)block;
  void *choice = &bytes[CHOICE_START];
  memcpy(choice, both, sizeof(both));
  int status = stats_holm_adjust_chosen(p_values, choice, 2, &block[start]);
  size_t first_byte = start * sizeof(double);
  int is_apart = first_byte + sizeof(p_values) <= CHOICE_START || first_byte >= CHOICE_START + sizeof(both);
  int expected_status = (is_apart != 0) ? 0 : 1;
  int difference = memcmp(choice, both, sizeof(both));
  return status == expected_status && difference == 0;
}

/**
 * Check results at each place around the choice: before it, over the first test only, over the
 * last one only, and behind it.
 *
 * @return int
 *   0 when the check passed, otherwise 1.
 */
static int check_places_of_results(void) {
  int wrong_count = 0;
  for (size_t start = 0; start + 2 <= BLOCK_COUNT; start++) {
    if (!is_place_of_results_right(start)) {
      wrong_count++;
    }
  }
  return unit_test_report("stats_holm_adjust_chosen()", wrong_count == 0, "an output is refused exactly when it overlaps the choice");
}

/**
 * Check that the output must not overlap an input.
 *
 * @return int
 *   The number of failed checks.
 */
static int check_overlap(void) {
  static const int is_chosen[] = {1, 1};
  static const double p_values[] = {0.25, 0.25};
  double values[] = {0.25, 0.25, UNTOUCHED};

  // The choice is read from the bytes of the results.
  double results[] = {UNTOUCHED, UNTOUCHED};
  const void *result_bytes = results;
  const int *choice_in_results = result_bytes;
  int same = stats_holm_adjust_chosen(values, is_chosen, 2, values);
  int behind = stats_holm_adjust_chosen(values, is_chosen, 2, &values[1]);
  int over_choice = stats_holm_adjust_chosen(p_values, choice_in_results, 2, results);
  int is_untouched = values[0] == 0.25 && values[1] == 0.25 && values[2] == UNTOUCHED;
  int failures = unit_test_report("stats_holm_adjust_chosen()", same == 1, "one array for the p-values and the output is refused");
  failures += unit_test_report("stats_holm_adjust_chosen()", behind == 1, "an output that starts inside the p-values is refused");
  failures += unit_test_report("stats_holm_adjust_chosen()", is_untouched != 0, "a refused overlap with the p-values writes nothing");
  failures += unit_test_report("stats_holm_adjust_chosen()", over_choice == 1, "an output over the choice is refused");
  failures += unit_test_report("stats_holm_adjust_chosen()", results[0] == UNTOUCHED && results[1] == UNTOUCHED, "a refused overlap with the choice writes nothing");
  return failures;
}

/**
 * Check a number of tests whose p-values have more bytes than fit in a size_t. Such a number
 * comes from a call that failed.
 *
 * @return int
 *   The number of failed checks.
 */
static int check_too_many_tests(void) {
  const double p_values[] = {0.25, 0.25};
  const int is_chosen[] = {1, 1};
  double adjusted[] = {UNTOUCHED, UNTOUCHED};
  int status = stats_holm_adjust_chosen(p_values, is_chosen, SIZE_MAX / 8 + 2, adjusted);
  int is_untouched = adjusted[0] == UNTOUCHED && adjusted[1] == UNTOUCHED;
  return unit_test_report("stats_holm_adjust_chosen()", status == 1 && is_untouched != 0, "more tests than a size_t has bytes for are refused");
}

/** {@inheritdoc} */
int run_holm_chosen_unit_tests(void) {
  int failures = check_cases();
  failures += check_every_choice();
  failures += check_refused_p_value("a chosen p-value below 0 is refused", -0.125);
  failures += check_refused_p_value("a chosen p-value above 1 is refused", 1.125);
  failures += check_refused_p_value("a chosen p-value that is NaN is refused", NAN);
  failures += check_refused_p_value("a chosen p-value that is infinite is refused", INFINITY);
  failures += check_missing_arrays();
  failures += check_overlap();
  failures += check_places_of_results();
  failures += check_too_many_tests();
  return (failures == 0) ? EXIT_SUCCESS : EXIT_FAILURE;
}
