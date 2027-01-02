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
 * @file main.c
 * @brief The unit tests of libstats: one group for each function.
 */

#include <stddef.h>
#include <allocator_counter_groups.h>
#include <test.h>
#include "chi_square_pooled_unit_tests.h"
#include "chi_square_unit_tests.h"
#include "combinations_unit_tests.h"
#include "holm_chosen_unit_tests.h"
#include "holm_unit_tests.h"
#include "impossible_counts_unit_tests.h"
#include "next_combination_unit_tests.h"
#include "order_unit_tests.h"
#include "p_value_unit_tests.h"
#include "p_values_unit_tests.h"
#include "percentile_unit_tests.h"
#include "periodogram_unit_tests.h"
#include "poisson_binomial_unit_tests.h"
#include "pool_bins_unit_tests.h"
#include "pool_counts_unit_tests.h"
#include "shared_places_unit_tests.h"
#include "silence_unit_tests.h"
#include "spread_unit_tests.h"
#include "status_unit_tests.h"
#include "summary_unit_tests.h"
#include "wilson_unit_tests.h"

/**
 * Run every group. A group that leaves a block of memory fails.
 *
 * @return int
 *   EXIT_SUCCESS when every check passed, otherwise EXIT_FAILURE.
 */
int main(void) {
  static const struct unit_test_group groups[] = {
    {"stats_combinations()", run_combinations_unit_tests, NULL},
    {"stats_next_combination()", run_next_combination_unit_tests, NULL},
    {"stats_chi_square()", run_chi_square_unit_tests, NULL},
    {"stats_pool_bins()", run_pool_bins_unit_tests, NULL},
    {"stats_pool_counts()", run_pool_counts_unit_tests, NULL},
    {"stats_chi_square_pooled()", run_chi_square_pooled_unit_tests, NULL},
    {"stats_holm_adjust()", run_holm_unit_tests, NULL},
    {"stats_holm_adjust_chosen()", run_holm_chosen_unit_tests, NULL},
    {"the order of values", run_order_unit_tests, NULL},
    {"stats_wilson_interval()", run_wilson_unit_tests, NULL},
    {"stats_percentile()", run_percentile_unit_tests, NULL},
    {"the mean and the spread", run_summary_unit_tests, NULL},
    {"the spread of a short row", run_spread_unit_tests, NULL},
    {"stats_poisson_binomial()", run_poisson_binomial_unit_tests, NULL},
    {"stats_monte_carlo_p_value()", run_p_value_unit_tests, NULL},
    {"stats_monte_carlo_p_values()", run_p_values_unit_tests, NULL},
    {"the periodogram", run_periodogram_unit_tests, NULL},
    {"counts that no array can have", run_impossible_counts_unit_tests, NULL},
    {"a result in the place of a number that is read", run_shared_places_unit_tests, NULL},
    {"the sentences for the statuses", run_status_unit_tests, NULL},
    {"what the functions print", run_silence_unit_tests, NULL},
  };
  return allocator_counter_run_groups(groups, sizeof(groups) / sizeof(groups[0]));
}
