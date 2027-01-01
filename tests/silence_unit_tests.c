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
 * @file silence_unit_tests.c
 * @brief The test that a refused call leaves the standard error empty. The shared checks look for
 *   each function that prints, in the source and in the compiled files.
 */

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <test.h>
#include "../include/stats.h"
#include "../include/stats_periodogram.h"
#include "silence_unit_tests.h"

/**
 * The room for what the functions print: enough to see that there is something.
 */
#define PRINTED_SIZE 256

/**
 * Make a call that each function refuses.
 *
 * @return bool
 *   true when all of them are refused; otherwise false.
 */
static bool are_all_refused(void) {
  double number = 0.0;
  size_t place = 0;
  struct stats_interval interval;
  struct stats_pools pools = {.pool_of_bin = &place, .bin_count = 1};
  struct stats_summary summary;
  struct stats_periodogram *periodogram = NULL;
  struct stats_cycle cycle;
  const enum stats_status statuses[] = {
    stats_holm_adjust(NULL, &number, &place, 1),
    stats_holm_adjust_chosen(NULL, NULL, &number, &place, 1),
    stats_monte_carlo_p_values(NULL, NULL, 0.0, &number),
    stats_percentile(50, NULL, 1, &number),
    stats_wilson_interval(2, 1, &interval),
    stats_poisson_binomial(NULL, 1, &number, 1),
    stats_combinations(SIZE_MAX, 2, &place),
    stats_chi_square(NULL, NULL, 1, &number),
    stats_monte_carlo_p_value(1.0, NULL, 1, 0.0, &number),
    stats_pool_bins(5.0, NULL, &pools),
    stats_pool_counts(&pools, NULL, &number),
    stats_chi_square_pooled(5.0, NULL, NULL, 1, &number, NULL),
    stats_order_from_largest(NULL, &place, 1),
    stats_order_from_smallest(NULL, &place, 1),
    stats_summarize(NULL, 1, &summary),
    stats_summarize_column(NULL, &summary),
    stats_periodogram_create(0, &periodogram),
    stats_periodogram_find_power(NULL, 1, NULL, 0, &number),
    stats_periodogram_find_strongest(NULL, NULL, 0, &cycle),
  };
  enum stats_step step = stats_next_combination(NULL, 1, 1);
  bool are_refused = (step == STATS_STEP_REFUSED);
  for (size_t i = 0; i < sizeof(statuses) / sizeof(statuses[0]); i++) {
    are_refused = are_refused && statuses[i] != STATS_OK;
  }
  return are_refused;
}

/** {@inheritdoc} */
int run_silence_unit_tests(void) {
  if (unit_test_keep_errors("build") != 0) {
    (void)unit_test_report("the standard error", 0, "it can be kept in a file, which needs a folder build where the tests run");
    return EXIT_FAILURE;
  }
  bool are_refused = are_all_refused();
  char printed[PRINTED_SIZE];
  long length = unit_test_take_errors(printed, sizeof(printed));
  int failures = unit_test_report("a call that each function refuses", are_refused, "all of them are refused");
  failures += unit_test_report("the standard error after the refused calls", length == 0, "it is empty");
  return (failures == 0) ? EXIT_SUCCESS : EXIT_FAILURE;
}
