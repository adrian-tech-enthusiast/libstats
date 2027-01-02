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
 * @file p_values_unit_tests.c
 * @brief The unit tests of stats_monte_carlo_p_values().
 *
 * Each expected value is a fraction worked out by hand: 1 and the simulated values at or
 * above the observed one, over 1 and their number.
 */

#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <test.h>
#include "../include/stats.h"
#include "p_values_unit_tests.h"

/**
 * The number of tests, and of the simulations of each one. They differ, so a mix-up of the
 * two is seen.
 */
#define TEST_COUNT 5
#define SIMULATION_COUNT 3

/**
 * A tolerance that is exact in a double.
 */
#define TOLERANCE 0x1.0p-10

/**
 * What an output holds before a call that must not write it.
 */
#define UNTOUCHED 99.0

/**
 * The observed values. The second test has none.
 */
static const double observed_values[TEST_COUNT] = {2.0, NAN, 2.0, 4.0, 1.0};

/**
 * The simulated values, a row for each test: none at or above the observed one, a test
 * without an observed value, three above, a tie at the tolerance, and a simulation without a
 * result.
 */
static const double simulated_values[TEST_COUNT * SIMULATION_COUNT] = {
  1.0, 0.0, -5.0,
  1.0, 2.0, 3.0,
  3.0, 4.0, 5.0,
  1.0, 4.0 - 4.0 * TOLERANCE, 0.0,
  2.0, 3.0, NAN,
};

/**
 * The simulated values with their two sizes.
 */
static const struct stats_simulations five_tests = {.values = simulated_values, .test_count = TEST_COUNT, .simulation_count = SIMULATION_COUNT};

/**
 * Check the p-values of five tests, with a test without one between two others that get
 * theirs.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_known_answers(void) {
  static const double with_tie[TEST_COUNT] = {0.25, NAN, 1.0, 0.5, NAN};
  static const double without_tie[TEST_COUNT] = {0.25, NAN, 1.0, 0.25, NAN};

  // 2 times the largest number, and 4 times, fit in no double; 1 time does, but the last test
  // has a simulated NaN.
  static const double too_wide[TEST_COUNT] = {NAN, NAN, NAN, NAN, NAN};
  double p_values[TEST_COUNT] = {UNTOUCHED, UNTOUCHED, UNTOUCHED, UNTOUCHED, UNTOUCHED};
  enum stats_status status = stats_monte_carlo_p_values(observed_values, &five_tests, TOLERANCE, p_values);
  size_t failures = unit_test_report("stats_monte_carlo_p_values()", "five tests are accepted, also when two get no p-value", status == STATS_OK);
  failures += unit_test_array("five tests with a tolerance", p_values, with_tie, TEST_COUNT);
  status = stats_monte_carlo_p_values(observed_values, &five_tests, 0.0, p_values);
  failures += unit_test_report("stats_monte_carlo_p_values()", "a tolerance of 0 is accepted", status == STATS_OK);
  failures += unit_test_array("five tests without a tolerance", p_values, without_tie, TEST_COUNT);
  status = stats_monte_carlo_p_values(observed_values, &five_tests, DBL_MAX, p_values);
  failures += unit_test_report("stats_monte_carlo_p_values()", "a tolerance that is too large for a value is accepted", status == STATS_OK);
  failures += unit_test_array("five tests with the largest tolerance", p_values, too_wide, TEST_COUNT);
  return failures;
}

/**
 * Check calls with nothing to read: tests without a simulation, and no test at all.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_nothing_to_read(void) {
  static const double expected[TEST_COUNT] = {1.0, NAN, 1.0, 1.0, 1.0};
  const struct stats_simulations no_simulations = {.values = NULL, .test_count = TEST_COUNT, .simulation_count = 0};
  const struct stats_simulations no_tests = {.values = NULL, .test_count = 0, .simulation_count = SIMULATION_COUNT};
  double p_values[TEST_COUNT] = {UNTOUCHED, UNTOUCHED, UNTOUCHED, UNTOUCHED, UNTOUCHED};
  enum stats_status without_simulations = stats_monte_carlo_p_values(observed_values, &no_simulations, TOLERANCE, p_values);
  enum stats_status without_tests = stats_monte_carlo_p_values(NULL, &no_tests, TOLERANCE, NULL);
  enum stats_status with_wrong_tolerance = stats_monte_carlo_p_values(NULL, &no_tests, -TOLERANCE, NULL);
  size_t failures = unit_test_report("stats_monte_carlo_p_values()", "tests without a simulation are accepted, also without an array", without_simulations == STATS_OK);
  failures += unit_test_array("five tests without a simulation", p_values, expected, TEST_COUNT);
  failures += unit_test_report("stats_monte_carlo_p_values()", "no arrays and no tests are accepted", without_tests == STATS_OK);
  failures += unit_test_report("stats_monte_carlo_p_values()", "a negative tolerance is refused, also without a test", with_wrong_tolerance == STATS_BAD_ARGUMENT);
  return failures;
}

/**
 * Check that a call is refused and writes nothing.
 *
 * @param const char *name
 *   What is refused.
 * @param const double *observed
 *   The observed values.
 * @param const struct stats_simulations *simulations
 *   The simulated values.
 * @param double tie_tolerance
 *   The tolerance.
 * @param enum stats_status expected
 *   The status.
 *
 * @return size_t
 *   0 when the check passed, otherwise 1.
 */
static size_t check_refused(const char *name, const double *observed, const struct stats_simulations *simulations, double tie_tolerance, enum stats_status expected) {
  static const double untouched[TEST_COUNT] = {UNTOUCHED, UNTOUCHED, UNTOUCHED, UNTOUCHED, UNTOUCHED};
  double p_values[TEST_COUNT] = {UNTOUCHED, UNTOUCHED, UNTOUCHED, UNTOUCHED, UNTOUCHED};
  enum stats_status status = stats_monte_carlo_p_values(observed, simulations, tie_tolerance, p_values);
  bool is_untouched = unit_test_are_same_numbers(p_values, untouched, TEST_COUNT);
  return unit_test_report("stats_monte_carlo_p_values()", name, status == expected && is_untouched);
}

/**
 * Check every refusal but that of an overlap.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_refusals(void) {
  const struct stats_simulations without_values = {.values = NULL, .test_count = TEST_COUNT, .simulation_count = SIMULATION_COUNT};
  const struct stats_simulations too_many_tests = {.values = simulated_values, .test_count = SIZE_MAX / 4, .simulation_count = 0};
  const struct stats_simulations too_many_values = {.values = simulated_values, .test_count = TEST_COUNT, .simulation_count = SIZE_MAX / 8};
  size_t failures = check_refused("no observed values are refused", NULL, &five_tests, TOLERANCE, STATS_BAD_ARGUMENT);
  failures += check_refused("no simulations are refused", observed_values, NULL, TOLERANCE, STATS_BAD_ARGUMENT);
  failures += check_refused("no simulated values are refused", observed_values, &without_values, TOLERANCE, STATS_BAD_ARGUMENT);
  failures += check_refused("a negative tolerance is refused", observed_values, &five_tests, -TOLERANCE, STATS_BAD_ARGUMENT);
  failures += check_refused("a tolerance of NaN is refused", observed_values, &five_tests, NAN, STATS_BAD_ARGUMENT);
  failures += check_refused("an infinite tolerance is refused", observed_values, &five_tests, INFINITY, STATS_BAD_ARGUMENT);
  failures += check_refused("more tests than a size_t has bytes for are refused", observed_values, &too_many_tests, TOLERANCE, STATS_TOO_LARGE);
  failures += check_refused("more values than a size_t has bytes for are refused", observed_values, &too_many_values, TOLERANCE, STATS_TOO_LARGE);
  enum stats_status without_output = stats_monte_carlo_p_values(observed_values, &five_tests, TOLERANCE, NULL);
  failures += unit_test_report("stats_monte_carlo_p_values()", "no place for the p-values is refused", without_output == STATS_BAD_ARGUMENT);
  return failures;
}

/**
 * Check that a number of simulations is refused whose values have more bytes than fit in a
 * size_t, also when the values stand behind the output, and the two share no byte.
 *
 * @return size_t
 *   0 when the check passed, otherwise 1.
 */
static size_t check_size_behind_output(void) {
  double values[] = {UNTOUCHED, 1.0};
  const struct stats_simulations too_many_values = {.values = &values[1], .test_count = 1, .simulation_count = SIZE_MAX / 4};
  enum stats_status status = stats_monte_carlo_p_values(observed_values, &too_many_values, TOLERANCE, values);
  return unit_test_report("stats_monte_carlo_p_values()", "too many values behind the output are refused", status == STATS_TOO_LARGE && values[0] == UNTOUCHED);
}

/**
 * Check that the output must not overlap an input. An output right behind one is fine.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_overlap(void) {
  // Two observed values, then two tests with two simulated values, then room for two p-values.
  static const double before[] = {2.0, 1.0, 3.0, 0.0, 0.5, 0.25, UNTOUCHED, UNTOUCHED};
  static const double expected[] = {2.0 / 3.0, 1.0 / 3.0};
  double values[] = {2.0, 1.0, 3.0, 0.0, 0.5, 0.25, UNTOUCHED, UNTOUCHED};
  const struct stats_simulations two_tests = {.values = &values[2], .test_count = 2, .simulation_count = 2};
  enum stats_status over_observed = stats_monte_carlo_p_values(values, &two_tests, 0.0, values);
  enum stats_status over_first = stats_monte_carlo_p_values(before, &two_tests, 0.0, &values[1]);
  enum stats_status over_last = stats_monte_carlo_p_values(values, &two_tests, 0.0, &values[5]);
  bool is_untouched = unit_test_are_same_numbers(values, before, 8);
  enum stats_status behind = stats_monte_carlo_p_values(values, &two_tests, 0.0, &values[6]);
  size_t failures = unit_test_report("stats_monte_carlo_p_values()", "an output over the observed values is refused", over_observed == STATS_BAD_ARGUMENT);
  failures += unit_test_report("stats_monte_carlo_p_values()", "an output over the first simulated value is refused", over_first == STATS_BAD_ARGUMENT);
  failures += unit_test_report("stats_monte_carlo_p_values()", "an output over the last simulated value is refused", over_last == STATS_BAD_ARGUMENT);
  failures += unit_test_report("stats_monte_carlo_p_values()", "a refused overlap writes nothing", is_untouched);
  failures += unit_test_report("stats_monte_carlo_p_values()", "an output right behind the simulated values is accepted", behind == STATS_OK);
  failures += unit_test_array("two tests with the output behind the input", &values[6], expected, 2);
  return failures;
}

/** {@inheritdoc} */
size_t run_p_values_unit_tests(void) {
  size_t failures = check_known_answers();
  failures += check_nothing_to_read();
  failures += check_refusals();
  failures += check_size_behind_output();
  failures += check_overlap();
  return failures;
}
