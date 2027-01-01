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
 * @file p_value_unit_tests.c
 * @brief The unit tests of stats_monte_carlo_p_value().
 *
 * Each expected value is a fraction worked out by hand: 1 and the simulated
 * values at or above the observed one, over 1 and their number.
 */

#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdlib.h>
#include <test.h>
#include "../include/stats.h"
#include "p_value_unit_tests.h"

/**
 * The number of simulated values in each case.
 */
#define SIMULATED_COUNT 3

/**
 * What a result holds before a call.
 */
#define UNTOUCHED (-77.0)

/**
 * A tolerance that is exact in a double, and a much smaller step.
 */
#define TOLERANCE 0x1.0p-10
#define SMALL_STEP 0x1.0p-30

/**
 * One observed value with its simulated ones.
 */
struct p_value_answer {

  /**
   * What the case is, for the pass or fail line.
   *
   * @var const char *name.
   */
  const char *name;

  /**
   * The observed value.
   *
   * @var double observed.
   */
  double observed;

  /**
   * The simulated values.
   *
   * @var double simulated[SIMULATED_COUNT].
   */
  double simulated[SIMULATED_COUNT];

  /**
   * The tolerance for a tie.
   *
   * @var double tie_tolerance.
   */
  double tie_tolerance;

  /**
   * The p-value: 0.25, 0.5, 0.75 or 1 for none, one, two or three values at or
   * above the observed one.
   *
   * @var double expected.
   */
  double expected;
};

/**
 * The known answers. The tolerance is for numbers around 1, so it is 4 times as
 * wide for 4 and -4, and as wide as it is for 0.5 and 0. A tolerance of three quarters of
 * a last bit makes no tie, but 1 minus this tolerance is rounded to the value below 1.
 */
static const struct p_value_answer p_value_answers[] = {
  {"no value above", 2.0, {1.0, 0.0, -5.0}, 0.0, 0.25},
  {"one value above", 2.0, {1.0, 3.0, -5.0}, 0.0, 0.5},
  {"all values above", 2.0, {3.0, 4.0, 5.0}, 0.0, 1.0},
  {"an exact tie", 2.0, {2.0, 1.0, 1.0}, 0.0, 0.5},
  {"a tie one last bit below", 1.0, {1.0 - DBL_EPSILON / 2.0, 0.0, 0.0}, 1e-12, 0.5},
  {"one last bit below without a tolerance", 1.0, {1.0 - DBL_EPSILON / 2.0, 0.0, 0.0}, 0.0, 0.25},
  {"one last bit below, with a tolerance of three quarters of it", 1.0, {1.0 - DBL_EPSILON / 2.0, 0.0, 0.0}, 0.375 * DBL_EPSILON, 0.25},
  {"at the tolerance and just outside, for 4", 4.0, {4.0 - 4.0 * TOLERANCE, 4.0 - 4.0 * TOLERANCE - SMALL_STEP, 0.0}, TOLERANCE, 0.5},
  {"at the tolerance and just outside, for -4", -4.0, {-4.0 - 4.0 * TOLERANCE, -4.0 - 4.0 * TOLERANCE - SMALL_STEP, -9.0}, TOLERANCE, 0.5},
  {"at the tolerance and just outside, for 0.5", 0.5, {0.5 - TOLERANCE, 0.5 - TOLERANCE - SMALL_STEP, -9.0}, TOLERANCE, 0.5},
  {"at the tolerance and just outside, for 0", 0.0, {-TOLERANCE, -TOLERANCE - SMALL_STEP, -9.0}, TOLERANCE, 0.5},
  {"+infinity ties with itself only", INFINITY, {INFINITY, DBL_MAX, 0.0}, TOLERANCE, 0.5},
  {"+infinity without a tolerance", INFINITY, {INFINITY, DBL_MAX, 0.0}, 0.0, 0.5},
  {"every number is at or above -infinity", -INFINITY, {-INFINITY, -DBL_MAX, 0.0}, TOLERANCE, 1.0},
  {"the largest tolerance makes no tie with -infinity", 1.0, {-INFINITY, 2.0, 3.0}, DBL_MAX, 0.75},
  {"any finite tolerance does for +infinity", INFINITY, {INFINITY, DBL_MAX, 0.0}, DBL_MAX, 0.5},
  {"simulated infinities", 1.0, {INFINITY, -INFINITY, 0.0}, TOLERANCE, 0.5},
};

/**
 * Check one call that is refused: the p-value is NaN then.
 *
 * @param double observed
 *   The observed value.
 * @param const double *simulated
 *   The simulated values.
 * @param size_t count
 *   Their number.
 * @param double tie_tolerance
 *   The tolerance for a tie.
 * @param enum stats_status expected
 *   The status.
 * @param const char *name
 *   What is refused.
 *
 * @return int
 *   0 when the check passed, otherwise 1.
 */
static int check_refused(double observed, const double *simulated, size_t count, double tie_tolerance, enum stats_status expected, const char *name) {
  double p_value = UNTOUCHED;
  enum stats_status status = stats_monte_carlo_p_value(observed, simulated, count, tie_tolerance, &p_value);
  bool is_nan = isnan(p_value);
  return unit_test_report(name, status == expected && is_nan, "it is refused, and the p-value is NaN");
}

/**
 * Check every known answer.
 *
 * @return int
 *   The number of failed checks.
 */
static int check_known_answers(void) {
  int failures = 0;
  for (size_t i = 0; i < sizeof(p_value_answers) / sizeof(p_value_answers[0]); i++) {
    const struct p_value_answer *answer = &p_value_answers[i];
    double p_value = UNTOUCHED;
    enum stats_status status = stats_monte_carlo_p_value(answer->observed, answer->simulated, SIMULATED_COUNT, answer->tie_tolerance, &p_value);
    failures += unit_test_report(answer->name, status == STATS_OK, "it has a p-value");
    failures += unit_test_value(answer->name, p_value, answer->expected, 0.0);
  }
  return failures;
}

/**
 * Check calls without a simulated value: the p-value is 1, but a wrong observed value or
 * tolerance is refused as in every other call.
 *
 * @return int
 *   The number of failed checks.
 */
static int check_no_simulations(void) {
  static const double simulated[] = {1.0};
  double with_array = UNTOUCHED;
  double without_array = UNTOUCHED;
  enum stats_status array_status = stats_monte_carlo_p_value(9.0, simulated, 0, 0.0, &with_array);
  enum stats_status status = stats_monte_carlo_p_value(9.0, NULL, 0, 0.0, &without_array);
  int failures = unit_test_report("no simulations", array_status == STATS_OK && status == STATS_OK, "they are accepted");
  failures += unit_test_value("no simulations give 1", with_array, 1.0, 0.0);
  failures += unit_test_value("no simulations give 1, also without an array", without_array, 1.0, 0.0);
  failures += check_refused(NAN, NULL, 0, 0.0, STATS_NOT_FINITE, "an observed NaN without simulations");
  failures += check_refused(1.0, NULL, 0, -TOLERANCE, STATS_BAD_ARGUMENT, "a negative tolerance without simulations");
  return failures;
}

/**
 * Check every call that must give NaN.
 *
 * @return int
 *   The number of failed checks.
 */
static int check_refusals(void) {
  static const double simulated[SIMULATED_COUNT] = {1.0, 2.0, 3.0};
  static const double first_failed[SIMULATED_COUNT] = {NAN, 2.0, 3.0};
  static const double last_failed[SIMULATED_COUNT] = {1.0, 2.0, NAN};
  int failures = check_refused(NAN, simulated, SIMULATED_COUNT, 0.0, STATS_NOT_FINITE, "an observed NaN");
  failures += check_refused(1.0, first_failed, SIMULATED_COUNT, 0.0, STATS_NOT_FINITE, "a simulated NaN at the first place");
  failures += check_refused(1.0, last_failed, SIMULATED_COUNT, 0.0, STATS_NOT_FINITE, "a simulated NaN at the last place");
  failures += check_refused(INFINITY, last_failed, SIMULATED_COUNT, 0.0, STATS_NOT_FINITE, "a simulated NaN beside an infinite observed value");
  failures += check_refused(1.0, NULL, SIMULATED_COUNT, 0.0, STATS_BAD_ARGUMENT, "no array");
  failures += check_refused(1.0, simulated, SIMULATED_COUNT, -TOLERANCE, STATS_BAD_ARGUMENT, "a negative tolerance");
  failures += check_refused(1.0, simulated, SIMULATED_COUNT, NAN, STATS_BAD_ARGUMENT, "a tolerance of NaN");
  failures += check_refused(1.0, simulated, SIMULATED_COUNT, INFINITY, STATS_BAD_ARGUMENT, "an infinite tolerance");
  failures += check_refused(2.0, simulated, SIMULATED_COUNT, DBL_MAX, STATS_NOT_FINITE, "a tolerance that is too large for the observed value");
  enum stats_status without_place = stats_monte_carlo_p_value(1.0, simulated, SIMULATED_COUNT, 0.0, NULL);
  return failures + unit_test_report("no place for the p-value", without_place == STATS_BAD_ARGUMENT, "it is refused");
}

/** {@inheritdoc} */
int run_p_value_unit_tests(void) {
  int failures = check_known_answers();
  failures += check_no_simulations();
  failures += check_refusals();
  return (failures == 0) ? EXIT_SUCCESS : EXIT_FAILURE;
}
