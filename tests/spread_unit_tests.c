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
 * @file spread_unit_tests.c
 * @brief The tests of stats_spread.h.
 */

#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>
#include <test.h>
#include "../include/stats.h"
#include "../include/stats_spread.h"
#include "spread_unit_tests.h"

/**
 * The most values of a known row.
 */
#define MOST_VALUES 4

/**
 * A row, and its three numbers.
 */
struct spread_case {

  /**
   * What the row is, for the line of the check.
   *
   * @var const char *name.
   */
  const char *name;

  /**
   * The values.
   *
   * @var double values[MOST_VALUES].
   */
  double values[MOST_VALUES];

  /**
   * How many of them count.
   *
   * @var size_t count.
   */
  size_t count;

  /**
   * The three numbers.
   *
   * @var struct stats_spread expected.
   */
  struct stats_spread expected;
};

/**
 * The three numbers of a row that has none.
 */
#define NO_SPREAD {NAN, NAN, NAN}

/**
 * The rows. Each number is exact, so no tolerance hides anything.
 */
static const struct spread_case spread_cases[] = {
  {"one value", {-7.5, 99.0, 99.0, 99.0}, 1, {-7.5, 0.0, 0.0}},
  {"two values", {1.0, 3.0, 99.0, 99.0}, 2, {2.0, 0.0, 1.0}},
  {"values around 0", {-3.0, 0.0, 0.0, 3.0}, 4, {0.0, 0.0, 4.5}},
  {"a mean that no double has", {0x1.0p53, 0x1.0p53, 0x1.0p53, 0x1.0p53 + 2.0}, 4, {0x1.0p53, 0.5, 0.75}},
  {"equal values whose sum is rounded", {0.1, 0.1, 0.1, 99.0}, 3, {0.1, 0.0, 0.0}},
  {"equal values whose sum doesn't fit", {DBL_MAX, DBL_MAX, DBL_MAX, 0.0}, 3, {DBL_MAX, 0.0, 0.0}},
  {"different values whose sum doesn't fit", {DBL_MAX, DBL_MAX, 1.0, 0.0}, 3, NO_SPREAD},
  {"squares that don't fit", {-1e200, 1e200, 0.0, 0.0}, 2, NO_SPREAD},
  {"NaN", {1.0, NAN, 2.0, 0.0}, 3, NO_SPREAD},
  {"nothing but NaN", {NAN, NAN, NAN, 0.0}, 3, NO_SPREAD},
  {"one infinity", {1.0, INFINITY, 2.0, 0.0}, 3, NO_SPREAD},
  {"nothing but infinities", {-INFINITY, -INFINITY, -INFINITY, 0.0}, 3, NO_SPREAD},
  {"no value", {1.0, 2.0, 3.0, 4.0}, 0, NO_SPREAD},
};

/**
 * Tell whether two spreads are the same, to the last bit, where NaN is the same as NaN.
 *
 * @param const struct stats_spread *first
 *   The first one.
 * @param const struct stats_spread *second
 *   The second one.
 *
 * @return bool
 *   true when they are; otherwise false.
 */
static bool are_same_spreads(const struct stats_spread *first, const struct stats_spread *second) {
  const double of_first[] = {first->mean, first->mean_correction, first->population_variance};
  const double of_second[] = {second->mean, second->mean_correction, second->population_variance};
  return unit_test_are_same_numbers(of_first, of_second, sizeof(of_first) / sizeof(of_first[0]));
}

/**
 * Measure the known rows.
 *
 * @return int
 *   The number of failed checks.
 */
static int check_cases(void) {
  int failures = 0;
  for (size_t i = 0; i < sizeof(spread_cases) / sizeof(spread_cases[0]); i++) {
    const struct spread_case *known = &spread_cases[i];
    struct stats_spread spread = stats_measure_spread(known->values, known->count);
    bool is_right = are_same_spreads(&spread, &known->expected);
    failures += unit_test_report("stats_measure_spread()", is_right, known->name);
  }
  struct stats_spread of_nothing = stats_measure_spread(NULL, 3);
  const struct stats_spread expected = NO_SPREAD;
  bool is_refused = are_same_spreads(&of_nothing, &expected);
  return failures + unit_test_report("stats_measure_spread()", is_refused, "NULL has no spread");
}

/**
 * Check the order in which the mean is calculated: the values are added from the first one to the
 * last, and then the sum is divided. Each other order rounds these rows to another mean.
 *
 * @return int
 *   The number of failed checks.
 */
static int check_order_of_sum(void) {
  static const double forwards[] = {1e16, 1.0, -1e16, 1.0};
  static const double backwards[] = {1.0, -1e16, 1.0, 1e16};
  static const double thirds[] = {0.1, 0.2, 0.4};
  struct stats_spread of_forwards = stats_measure_spread(forwards, 4);
  struct stats_spread of_backwards = stats_measure_spread(backwards, 4);
  struct stats_spread of_thirds = stats_measure_spread(thirds, 3);
  int failures = unit_test_report("the sum", of_forwards.mean == 0.25, "it begins with the first value");
  failures += unit_test_report("the sum", of_backwards.mean == 0.0, "the same values in the other order have another mean");
  return failures + unit_test_report("the sum", of_thirds.mean == 0x1.ddddddddddddfp-3, "it is divided at the end, and not each value");
}

/**
 * The most values of a row that is compared with its summary.
 */
#define LONGEST_ROW 40

/**
 * How many rows of each length are compared.
 */
#define ROUND_COUNT 50

/**
 * Compare rows of every length with what stats_summarize() says about them.
 *
 * @return int
 *   The number of failed checks.
 */
static int check_against_summaries(void) {
  int failures = 0;
  for (size_t count = 1; count <= LONGEST_ROW; count++) {
    size_t difference_count = 0;
    for (size_t round = 0; round < ROUND_COUNT; round++) {
      double values[LONGEST_ROW];
      for (size_t i = 0; i < count; i++) {
        values[i] = (1000.0 * (double)round) + sin((double)((round * LONGEST_ROW) + i));
      }
      struct stats_summary summary;
      enum stats_status status = stats_summarize(values, count, &summary);
      struct stats_spread expected = {.mean = summary.mean, .mean_correction = summary.mean_correction, .population_variance = summary.population_variance};
      struct stats_spread spread = stats_measure_spread(values, count);
      bool are_same = are_same_spreads(&spread, &expected);
      difference_count += (size_t)(status != STATS_OK || !are_same);
    }
    char name[64];
    (void)snprintf(name, sizeof(name), "%zu values have the bits of stats_summarize()", count); // The room is enough for each number.
    failures += unit_test_report("stats_measure_spread()", difference_count == 0, name);
  }
  return failures;
}

/** {@inheritdoc} */
int run_spread_unit_tests(void) {
  int failures = check_cases();
  failures += check_order_of_sum();
  failures += check_against_summaries();
  return (failures == 0) ? EXIT_SUCCESS : EXIT_FAILURE;
}
