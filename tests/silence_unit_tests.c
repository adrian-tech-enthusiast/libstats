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

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <test.h>
#include "../include/stats.h"
#include "silence_unit_tests.h"

/**
 * The room for what the functions print: enough to see that there is something.
 */
#define PRINTED_SIZE 256

/**
 * Make a call that each function refuses.
 *
 * @return int
 *   The number of refused calls: 11 when all of them are.
 */
static int count_refused_calls(void) {
  double result = 0.0;
  size_t combinations = stats_combinations(SIZE_MAX, 2);
  double statistic = stats_chi_square(NULL, NULL, 1);
  double p_value = stats_monte_carlo_p_value(1.0, NULL, 1, 0.0);
  enum stats_step step = stats_next_combination(NULL, 1, 1);
  size_t pool_count = stats_pool_bins(NULL, 1, 5.0, NULL);
  int refused_count = (combinations == 0) ? 1 : 0;
  refused_count += isnan(statistic) ? 1 : 0;
  refused_count += isnan(p_value) ? 1 : 0;
  refused_count += (step == STATS_STEP_REFUSED) ? 1 : 0;
  refused_count += (pool_count == 0) ? 1 : 0;
  refused_count += stats_holm_adjust(NULL, 1, &result);
  refused_count += stats_holm_adjust_chosen(NULL, NULL, 1, &result);
  refused_count += stats_monte_carlo_p_values(NULL, NULL, 0.0, &result);
  refused_count += stats_wilson_interval(2, 1, &result, NULL);
  refused_count += stats_percentile(NULL, 1, 50, &result);
  refused_count += stats_poisson_binomial(NULL, 1, 0, &result);
  return refused_count;
}

/** {@inheritdoc} */
int run_silence_unit_tests(void) {
  if (unit_test_keep_errors("build") != 0) {
    (void)unit_test_report("the standard error", 0, "it can be kept in a file, which needs a folder build where the tests run");
    return EXIT_FAILURE;
  }
  int refused_count = count_refused_calls();
  char printed[PRINTED_SIZE];
  long length = unit_test_take_errors(printed, sizeof(printed));
  int failures = unit_test_report("a call that each function refuses", refused_count == 11, "all eleven are refused");
  failures += unit_test_report("the standard error after the refused calls", length == 0, "it is empty");
  return (failures == 0) ? EXIT_SUCCESS : EXIT_FAILURE;
}
