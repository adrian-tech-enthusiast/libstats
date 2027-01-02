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
 * @file impossible_counts_unit_tests.c
 * @brief The unit tests of counts that no array can have, such as one that went below 0. A function
 * that reads the first number behind such a count reads on until the system ends the program.
 */

#include <math.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <test.h>
#include "../include/stats.h"
#include "../include/stats_periodogram.h"
#include "../include/stats_spread.h"
#include "impossible_counts_unit_tests.h"

/**
 * A number that no function calculates here.
 */
#define UNTOUCHED (-7.0)

/**
 * The most numbers that an array can have.
 */
#define MOST_NUMBERS ((size_t)PTRDIFF_MAX / sizeof(double))

/**
 * Two numbers, of which the first one is refused wherever it is read. So a function that takes a
 * count ends there.
 */
static const double no_numbers[] = {NAN, 2.0};

/**
 * Give a function two numbers and another count.
 *
 * @param size_t count
 *   The count.
 * @param enum stats_status expected
 *   The status that has to come.
 *
 * @return bool
 *   true when it comes, and when no result can be taken for one.
 */
typedef bool (*refusal_function)(size_t count, enum stats_status expected);

/**
 * A function, and what it says to the largest count that an array can have.
 */
struct count_case {

  /**
   * The name of the function.
   *
   * @var const char *name.
   */
  const char *name;

  /**
   * It calls the function.
   *
   * @var refusal_function refuses.
   */
  refusal_function refuses;

  /**
   * The status for the largest count. An array of this length shares a part with the one behind it,
   * and that is STATS_BAD_ARGUMENT. STATS_OK stands for a function that reads every number, so
   * nobody can try it.
   *
   * @var enum stats_status at_largest.
   */
  enum stats_status at_largest;
};

/**
 * Ask for the statistic of bins whose first count is NaN.
 *
 * @param size_t count
 *   The count.
 * @param enum stats_status expected
 *   The status that has to come.
 *
 * @return bool
 *   true when the status is the expected one, and no result can be taken for one.
 */
static bool refuses_chi_square(size_t count, enum stats_status expected) {
  double statistic = UNTOUCHED;
  enum stats_status status = stats_chi_square(no_numbers, no_numbers, count, &statistic);
  return status == expected && isnan(statistic);
}

/**
 * Ask for the statistic of pools, with a first count that is NaN.
 *
 * @param size_t count
 *   The count.
 * @param enum stats_status expected
 *   The status that has to come.
 *
 * @return bool
 *   true when the status is the expected one, and no result can be taken for one.
 */
static bool refuses_chi_square_pooled(size_t count, enum stats_status expected) {
  double statistic = UNTOUCHED;
  size_t pool_count = 7;
  enum stats_status status = stats_chi_square_pooled(5.0, no_numbers, no_numbers, count, &statistic, &pool_count);
  return status == expected && isnan(statistic) && pool_count == 0;
}

/**
 * Put bins together whose first count is NaN.
 *
 * @param size_t count
 *   The count.
 * @param enum stats_status expected
 *   The status that has to come.
 *
 * @return bool
 *   true when the status is the expected one, and no result can be taken for one.
 */
static bool refuses_pool_bins(size_t count, enum stats_status expected) {
  double expected_counts[] = {NAN, 2.0};
  size_t pool_of_bin[] = {7, 7};
  struct stats_pools pools = {.pool_of_bin = pool_of_bin, .bin_count = count, .pool_count = 7};
  enum stats_status status = stats_pool_bins(5.0, expected_counts, &pools);
  return status == expected && pools.pool_count == 0 && pool_of_bin[0] == 7;
}

/**
 * Put counts together whose first bin has a pool that isn't there.
 *
 * @param size_t count
 *   The count.
 * @param enum stats_status expected
 *   The status that has to come.
 *
 * @return bool
 *   true when the status is the expected one, and no result can be taken for one.
 */
static bool refuses_pool_counts(size_t count, enum stats_status expected) {
  size_t pool_of_bin[] = {1, 0};
  const struct stats_pools pools = {.pool_of_bin = pool_of_bin, .bin_count = count, .pool_count = 1};
  double pooled = UNTOUCHED;
  enum stats_status status = stats_pool_counts(&pools, no_numbers, &pooled);
  return status == expected && pooled == UNTOUCHED;
}

/**
 * Adjust p-values.
 *
 * @param size_t count
 *   The count.
 * @param enum stats_status expected
 *   The status that has to come.
 *
 * @return bool
 *   true when the status is the expected one, and no result can be taken for one.
 */
static bool refuses_holm_adjust(size_t count, enum stats_status expected) {
  double adjusted[] = {UNTOUCHED, UNTOUCHED};
  size_t order[] = {7, 7};
  enum stats_status status = stats_holm_adjust(no_numbers, adjusted, order, count);
  return status == expected && adjusted[0] == UNTOUCHED && order[0] == 7;
}

/**
 * Adjust the p-values of chosen tests.
 *
 * @param size_t count
 *   The count.
 * @param enum stats_status expected
 *   The status that has to come.
 *
 * @return bool
 *   true when the status is the expected one, and no result can be taken for one.
 */
static bool refuses_holm_adjust_chosen(size_t count, enum stats_status expected) {
  static const bool is_chosen[] = {true, true};
  double adjusted[] = {UNTOUCHED, UNTOUCHED};
  size_t order[] = {7, 7};
  enum stats_status status = stats_holm_adjust_chosen(no_numbers, is_chosen, adjusted, order, count);
  return status == expected && adjusted[0] == UNTOUCHED && order[0] == 7;
}

/**
 * Ask for the order of values, from the largest one.
 *
 * @param size_t count
 *   The count.
 * @param enum stats_status expected
 *   The status that has to come.
 *
 * @return bool
 *   true when the status is the expected one, and no result can be taken for one.
 */
static bool refuses_order_from_largest(size_t count, enum stats_status expected) {
  size_t order[] = {7, 7};
  enum stats_status status = stats_order_from_largest(no_numbers, order, count);
  return status == expected && order[0] == 7;
}

/**
 * Ask for the order of values, from the smallest one.
 *
 * @param size_t count
 *   The count.
 * @param enum stats_status expected
 *   The status that has to come.
 *
 * @return bool
 *   true when the status is the expected one, and no result can be taken for one.
 */
static bool refuses_order_from_smallest(size_t count, enum stats_status expected) {
  size_t order[] = {7, 7};
  enum stats_status status = stats_order_from_smallest(no_numbers, order, count);
  return status == expected && order[0] == 7;
}

/**
 * Ask for a percentile. It looks at every value, so nobody can try the largest count.
 *
 * @param size_t count
 *   The count.
 * @param enum stats_status expected
 *   The status that has to come.
 *
 * @return bool
 *   true when the status is the expected one, and no result can be taken for one.
 */
static bool refuses_percentile(size_t count, enum stats_status expected) {
  double percentile = UNTOUCHED;
  enum stats_status status = stats_percentile(50.0, no_numbers, count, &percentile);
  return status == expected && isnan(percentile);
}

/**
 * Summarize values. It looks at every one, so nobody can try the largest count.
 *
 * @param size_t count
 *   The count.
 * @param enum stats_status expected
 *   The status that has to come.
 *
 * @return bool
 *   true when the status is the expected one, and no result can be taken for one.
 */
static bool refuses_summarize(size_t count, enum stats_status expected) {
  struct stats_summary summary = {.count = 7, .mean = UNTOUCHED};
  enum stats_status status = stats_summarize(no_numbers, count, &summary);
  return status == expected && summary.count == 0 && isnan(summary.mean);
}

/**
 * Summarize the second column of a table with two columns and half of the rows, rounded up.
 *
 * @param size_t count
 *   The count.
 * @param enum stats_status expected
 *   The status that has to come.
 *
 * @return bool
 *   true when the status is the expected one, and no result can be taken for one.
 */
static bool refuses_summarize_column(size_t count, enum stats_status expected) {
  const struct stats_column column = {.values = no_numbers, .row_count = count / 2 + 1, .column_count = 2, .column = 1};
  struct stats_summary summary = {.count = 7, .mean = UNTOUCHED};
  enum stats_status status = stats_summarize_column(&column, &summary);
  return status == expected && summary.count == 0 && isnan(summary.mean);
}

/**
 * Ask for the chances of events whose first probability is NaN.
 *
 * @param size_t count
 *   The count.
 * @param enum stats_status expected
 *   The status that has to come.
 *
 * @return bool
 *   true when the status is the expected one, and no result can be taken for one.
 */
static bool refuses_poisson_binomial_events(size_t count, enum stats_status expected) {
  double numbers[] = {NAN, 2.0, UNTOUCHED, UNTOUCHED};
  enum stats_status status = stats_poisson_binomial(&numbers[0], count, &numbers[2], 2);
  return status == expected && numbers[2] == UNTOUCHED;
}

/**
 * Ask for the chances of one event whose probability is NaN.
 *
 * @param size_t count
 *   The count.
 * @param enum stats_status expected
 *   The status that has to come.
 *
 * @return bool
 *   true when the status is the expected one, and no result can be taken for one.
 */
static bool refuses_poisson_binomial_chances(size_t count, enum stats_status expected) {
  double numbers[] = {UNTOUCHED, UNTOUCHED, NAN};
  enum stats_status status = stats_poisson_binomial(&numbers[2], 1, &numbers[0], count);
  return status == expected && numbers[0] == UNTOUCHED;
}

/**
 * Compare a value with simulated ones, of which the first one is NaN.
 *
 * @param size_t count
 *   The count.
 * @param enum stats_status expected
 *   The status that has to come.
 *
 * @return bool
 *   true when the status is the expected one, and no result can be taken for one.
 */
static bool refuses_monte_carlo_p_value(size_t count, enum stats_status expected) {
  double p_value = UNTOUCHED;
  enum stats_status status = stats_monte_carlo_p_value(1.0, no_numbers, count, 0.0, &p_value);
  return status == expected && isnan(p_value);
}

/**
 * Compare the values of tests with no simulated ones.
 *
 * @param size_t count
 *   The count.
 * @param enum stats_status expected
 *   The status that has to come.
 *
 * @return bool
 *   true when the status is the expected one, and no result can be taken for one.
 */
static bool refuses_monte_carlo_tests(size_t count, enum stats_status expected) {
  const struct stats_simulations simulations = {.values = NULL, .test_count = count, .simulation_count = 0};
  double p_values[] = {UNTOUCHED, UNTOUCHED};
  enum stats_status status = stats_monte_carlo_p_values(no_numbers, &simulations, 0.0, p_values);
  return status == expected && p_values[0] == UNTOUCHED;
}

/**
 * Compare the value of one test with simulated ones.
 *
 * @param size_t count
 *   The count.
 * @param enum stats_status expected
 *   The status that has to come.
 *
 * @return bool
 *   true when the status is the expected one, and no result can be taken for one.
 */
static bool refuses_monte_carlo_simulations(size_t count, enum stats_status expected) {
  double numbers[] = {NAN, 2.0, UNTOUCHED};
  const struct stats_simulations simulations = {.values = &numbers[0], .test_count = 1, .simulation_count = count};
  enum stats_status status = stats_monte_carlo_p_values(no_numbers, &simulations, 0.0, &numbers[2]);
  return status == expected && numbers[2] == UNTOUCHED;
}

/**
 * The functions.
 */
static const struct count_case count_cases[] = {
  {"stats_chi_square()", refuses_chi_square, STATS_NOT_FINITE},
  {"stats_chi_square_pooled()", refuses_chi_square_pooled, STATS_NOT_FINITE},
  {"stats_pool_bins()", refuses_pool_bins, STATS_BAD_ARGUMENT},
  {"stats_pool_counts()", refuses_pool_counts, STATS_BAD_ARGUMENT},
  {"stats_holm_adjust()", refuses_holm_adjust, STATS_BAD_ARGUMENT},
  {"stats_holm_adjust_chosen()", refuses_holm_adjust_chosen, STATS_BAD_ARGUMENT},
  {"stats_order_from_largest()", refuses_order_from_largest, STATS_BAD_ARGUMENT},
  {"stats_order_from_smallest()", refuses_order_from_smallest, STATS_BAD_ARGUMENT},
  {"stats_percentile()", refuses_percentile, STATS_OK},
  {"stats_summarize()", refuses_summarize, STATS_OK},
  {"stats_summarize_column()", refuses_summarize_column, STATS_OK},
  {"stats_poisson_binomial(), its events", refuses_poisson_binomial_events, STATS_BAD_ARGUMENT},
  {"stats_poisson_binomial(), its chances", refuses_poisson_binomial_chances, STATS_BAD_ARGUMENT},
  {"stats_monte_carlo_p_value()", refuses_monte_carlo_p_value, STATS_NOT_FINITE},
  {"stats_monte_carlo_p_values(), its tests", refuses_monte_carlo_tests, STATS_BAD_ARGUMENT},
  {"stats_monte_carlo_p_values(), its simulations", refuses_monte_carlo_simulations, STATS_BAD_ARGUMENT},
};

/**
 * Give each function a count that went below 0, one that is one above the largest, and the largest
 * one.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_counts(void) {
  size_t failures = 0;
  for (size_t i = 0; i < sizeof(count_cases) / sizeof(count_cases[0]); i++) {
    const struct count_case *test = &count_cases[i];
    bool is_below_refused = test->refuses((size_t)(3 - 4), STATS_TOO_LARGE);
    bool is_above_refused = test->refuses(MOST_NUMBERS + 1, STATS_TOO_LARGE);
    failures += unit_test_report("a count that went below 0", test->name, is_below_refused);
    failures += unit_test_report("one number more than an array can have", test->name, is_above_refused);
    if (test->at_largest != STATS_OK) {
      bool is_largest_taken = test->refuses(MOST_NUMBERS, test->at_largest);
      failures += unit_test_report("the most numbers that an array can have", test->name, is_largest_taken);
    }
  }
  return failures;
}

/**
 * Check the two searches of a periodogram. At the largest count, the first event ends them.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_periodogram(void) {
  static const size_t places[] = {8, 1};
  static const size_t counts[] = {(size_t)(3 - 4), MOST_NUMBERS + 1, MOST_NUMBERS};
  static const enum stats_status expected[] = {STATS_TOO_LARGE, STATS_TOO_LARGE, STATS_BAD_ARGUMENT};
  struct stats_periodogram *periodogram = NULL;
  enum stats_status create_status = stats_periodogram_create(8, &periodogram);
  size_t right_powers = 0;
  size_t right_cycles = 0;
  for (size_t i = 0; i < sizeof(counts) / sizeof(counts[0]); i++) {
    double power = UNTOUCHED;
    struct stats_cycle cycle = {.frequency = 7, .power = UNTOUCHED};
    enum stats_status power_status = stats_periodogram_find_power(periodogram, 1, places, counts[i], &power);
    enum stats_status cycle_status = stats_periodogram_find_strongest(periodogram, places, counts[i], &cycle);
    bool is_cycle_empty = cycle.frequency == 0 && isnan(cycle.power);
    right_powers += (power_status == expected[i] && isnan(power)) ? 1 : 0;
    right_cycles += (cycle_status == expected[i] && is_cycle_empty) ? 1 : 0;
  }
  stats_periodogram_destroy(&periodogram);
  size_t failures = unit_test_report("the periodogram for the counts", "it is there", create_status == STATS_OK);
  failures += unit_test_size("stats_periodogram_find_power() with such counts", right_powers, 3);
  return failures + unit_test_size("stats_periodogram_find_strongest() with such counts", right_cycles, 3);
}

/**
 * Check the two functions that have no status for it: the next combination and the spread.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_other_answers(void) {
  size_t combination[] = {1, 2};
  enum stats_step below_step = stats_next_combination(combination, (size_t)(3 - 4), PTRDIFF_MAX);
  enum stats_step above_step = stats_next_combination(combination, MOST_NUMBERS + 1, PTRDIFF_MAX);
  bool is_untouched = combination[0] == 1 && combination[1] == 2;
  size_t failures = unit_test_report("a count that went below 0", "stats_next_combination()", below_step == STATS_STEP_REFUSED && is_untouched);
  failures += unit_test_report("one number more than an array can have", "stats_next_combination()", above_step == STATS_STEP_REFUSED && is_untouched);
  struct stats_spread below = stats_measure_spread(no_numbers, (size_t)(3 - 4));
  struct stats_spread above = stats_measure_spread(no_numbers, MOST_NUMBERS + 1);
  bool is_below_empty = isnan(below.mean) && isnan(below.population_variance);
  bool is_above_empty = isnan(above.mean) && isnan(above.population_variance);
  failures += unit_test_report("a count that went below 0", "stats_measure_spread()", is_below_empty);
  return failures + unit_test_report("one number more than an array can have", "stats_measure_spread()", is_above_empty);
}

/** {@inheritdoc} */
size_t run_impossible_counts_unit_tests(void) {
  size_t failures = check_counts();
  failures += check_periodogram();
  failures += check_other_answers();
  return failures;
}
