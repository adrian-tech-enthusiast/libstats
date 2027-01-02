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
 * @file shared_places_unit_tests.c
 * @brief The unit tests of results whose place is a number that the call reads. A function that
 * writes there before it has read everything loses a number of its caller.
 */

#include <math.h>
#include <stdbool.h>
#include <stddef.h>
#include <string.h>
#include <test.h>
#include "../include/stats.h"
#include "../include/stats_periodogram.h"
#include "shared_places_unit_tests.h"

/**
 * How many numbers each list has.
 */
#define NUMBER_COUNT 4

/**
 * Counts that were observed, and what was expected.
 */
static const double observed_counts[NUMBER_COUNT] = {12.1, 9.3, 11.0, 8.7};
static const double expected_counts[NUMBER_COUNT] = {10.3, 10.1, 9.9, 10.7};

/**
 * Check the two chi-square statistics, with the result in the place of each count.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_chi_square(void) {
  double own_plain = 0.0;
  double own_pooled = 0.0;
  enum stats_status plain_status = stats_chi_square(observed_counts, expected_counts, NUMBER_COUNT, &own_plain);
  enum stats_status pooled_status = stats_chi_square_pooled(15.0, observed_counts, expected_counts, NUMBER_COUNT, &own_pooled, NULL);
  size_t right_plain = 0;
  size_t right_pooled = 0;
  for (size_t i = 0; i < 2 * NUMBER_COUNT; i++) {
    double counts[2 * NUMBER_COUNT];
    memcpy(&counts[0], observed_counts, sizeof(observed_counts));
    memcpy(&counts[NUMBER_COUNT], expected_counts, sizeof(expected_counts));
    enum stats_status status = stats_chi_square(&counts[0], &counts[NUMBER_COUNT], NUMBER_COUNT, &counts[i]);
    bool is_same = unit_test_is_same_number(counts[i], own_plain);
    right_plain += (status == STATS_OK && is_same) ? 1 : 0;
    memcpy(&counts[0], observed_counts, sizeof(observed_counts));
    memcpy(&counts[NUMBER_COUNT], expected_counts, sizeof(expected_counts));
    status = stats_chi_square_pooled(15.0, &counts[0], &counts[NUMBER_COUNT], NUMBER_COUNT, &counts[i], NULL);
    is_same = unit_test_is_same_number(counts[i], own_pooled);
    right_pooled += (status == STATS_OK && is_same) ? 1 : 0;
  }
  size_t failures = unit_test_report("the statistics for the places", "each one has a place of its own first", plain_status == STATS_OK && pooled_status == STATS_OK);
  failures += unit_test_size("stats_chi_square() in the place of each count", right_plain, 2 * NUMBER_COUNT);
  return failures + unit_test_size("stats_chi_square_pooled() in the place of each count", right_pooled, 2 * NUMBER_COUNT);
}

/**
 * Check a p-value in the place of each simulated value. The value there counts, whichever it is.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_p_value(void) {
  double own = 0.0;
  enum stats_status own_status = stats_monte_carlo_p_value(9.0, observed_counts, NUMBER_COUNT, 0.0, &own);
  size_t right_count = 0;
  for (size_t i = 0; i < NUMBER_COUNT; i++) {
    double simulated[NUMBER_COUNT];
    memcpy(simulated, observed_counts, sizeof(observed_counts));
    enum stats_status status = stats_monte_carlo_p_value(9.0, simulated, NUMBER_COUNT, 0.0, &simulated[i]);
    bool is_same = unit_test_is_same_number(simulated[i], own);
    right_count += (status == STATS_OK && is_same) ? 1 : 0;
  }
  size_t failures = unit_test_report("the p-value for the places", "3 of 4 values are at or above, so it is 4 of 5", own_status == STATS_OK && own == 0.8);
  return failures + unit_test_size("stats_monte_carlo_p_value() in the place of each value", right_count, NUMBER_COUNT);
}

/**
 * Check a summary of its own mean: first as a list, then as the only row of a table.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_summary(void) {
  struct stats_summary summary = {.count = 9, .mean = 2.7};
  enum stats_status list_status = stats_summarize(&summary.mean, 1, &summary);
  size_t failures = unit_test_report("stats_summarize()", "the mean of an earlier summary, into the same one", list_status == STATS_OK && summary.count == 1 && summary.mean == 2.7);
  const struct stats_column column = {.values = &summary.mean, .row_count = 1, .column_count = 1, .column = 0};
  enum stats_status column_status = stats_summarize_column(&column, &summary);
  failures += unit_test_report("stats_summarize_column()", "the mean of an earlier summary, into the same one", column_status == STATS_OK && summary.count == 1 && summary.mean == 2.7);
  summary.mean = INFINITY;
  enum stats_status infinite_status = stats_summarize(&summary.mean, 1, &summary);
  bool is_empty = summary.count == 0 && isnan(summary.mean);
  return failures + unit_test_report("stats_summarize()", "an infinite mean of an earlier summary is refused", infinite_status == STATS_NOT_FINITE && is_empty);
}

/**
 * Check the strongest cycle of a single event, which stands where the frequency goes.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_cycle(void) {
  struct stats_periodogram *periodogram = NULL;
  enum stats_status create_status = stats_periodogram_create(NUMBER_COUNT, &periodogram);
  size_t place = NUMBER_COUNT - 1;
  struct stats_cycle own = {.frequency = 0, .power = 0.0};
  enum stats_status own_status = stats_periodogram_find_strongest(periodogram, &place, 1, &own);
  struct stats_cycle cycle = {.frequency = place, .power = 0.0};
  enum stats_status status = stats_periodogram_find_strongest(periodogram, &cycle.frequency, 1, &cycle);
  bool is_same = unit_test_is_same_number(cycle.power, own.power) && cycle.frequency == own.frequency;
  struct stats_cycle outside = {.frequency = NUMBER_COUNT, .power = 0.0};
  enum stats_status outside_status = stats_periodogram_find_strongest(periodogram, &outside.frequency, 1, &outside);
  stats_periodogram_destroy(&periodogram);
  size_t failures = unit_test_report("the cycle for the places", "it has a place of its own first", create_status == STATS_OK && own_status == STATS_OK);
  failures += unit_test_report("stats_periodogram_find_strongest()", "the frequency in the place of an event", status == STATS_OK && is_same);
  return failures + unit_test_report("stats_periodogram_find_strongest()", "an event that the sequence doesn't have, in such a place", outside_status == STATS_BAD_ARGUMENT && outside.frequency == 0);
}

/** {@inheritdoc} */
size_t run_shared_places_unit_tests(void) {
  size_t failures = check_chi_square();
  failures += check_p_value();
  failures += check_summary();
  failures += check_cycle();
  return failures;
}
