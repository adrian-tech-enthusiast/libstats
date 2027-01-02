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
 * @file p_value.c
 * @brief Compare a result with simulated ones: the Monte Carlo p-value, of one test or of
 * several.
 */

#include <math.h>
#include <stdbool.h>
#include <stddef.h>
#include <allocator_overlap.h>
#include <allocator_size.h>
#include <num.h>
#include "../include/stats.h"

/**
 * Give how far below the observed value a tie can be.
 *
 * @param double observed
 *   The observed value.
 * @param double tie_tolerance
 *   The tolerance, for a value of the size 1 or less.
 *
 * @return double
 *   The largest distance of a tie; infinite when it doesn't fit in a double. 0 for an
 *   infinite value, which has no neighbors.
 */
static double tie_distance(double observed, double tie_tolerance) {
  if (!isfinite(observed)) {
    return 0.0;
  }
  double size_of_observed = fabs(observed);
  return tie_tolerance * fmax(1.0, size_of_observed);
}

/**
 * Tell whether a simulated value is above the observed one, equal to it, or a tie a
 * little below it.
 *
 * @param double simulated
 *   The simulated value.
 * @param double observed
 *   The observed value.
 * @param double largest_distance
 *   How far below the observed value a tie can be.
 *
 * @return bool
 *   true when it is; otherwise false.
 */
static bool is_above_or_tied(double simulated, double observed, double largest_distance) {
  // The difference of two close numbers is exact, so it is compared, and not a limit
  // that would be rounded.
  double distance = observed - simulated;
  return simulated >= observed || distance <= largest_distance;
}

/**
 * Count the simulated values at or above the observed one, and the ties.
 *
 * @param const double *simulated
 *   The simulated values.
 * @param size_t count
 *   Their number.
 * @param double observed
 *   The observed value.
 * @param double largest_distance
 *   How far below the observed value a tie can be.
 *
 * @return size_t
 *   The number of those values.
 */
static size_t count_at_or_above(const double *simulated, size_t count, double observed, double largest_distance) {
  size_t at_or_above = 0;
  for (size_t i = 0; i < count; i++) {
    if (is_above_or_tied(simulated[i], observed, largest_distance)) {
      at_or_above++;
    }
  }
  return at_or_above;
}

/**
 * Give the p-value of a test. The caller has checked the arguments.
 *
 * @param double observed
 *   The observed value.
 * @param const double *simulated
 *   The simulated values. NULL stands for none, whatever the count is.
 * @param size_t count
 *   The number of simulated values.
 * @param double tie_tolerance
 *   How far a tie may be apart, as a part of the observed value.
 *
 * @return double
 *   The p-value, or NaN for a test without one: when a value is NaN, or when the distance of a
 *   tie doesn't fit in a double.
 */
static double compute_p_value(double observed, const double *simulated, size_t count, double tie_tolerance) {
  size_t simulation_count = (simulated == NULL) ? 0 : count;

  // A simulation without a result is no evidence, and to count it as below the observed
  // value would make the p-value smaller.
  double largest_distance = tie_distance(observed, tie_tolerance);
  if (isnan(observed) || num_has_nan(simulated, simulation_count) || !isfinite(largest_distance)) {
    return (double)NAN;
  }
  size_t at_or_above = count_at_or_above(simulated, simulation_count, observed, largest_distance);

  // The observed value counts as one of the results, so the p-value is never 0
  // (Phipson and Smyth, 2010, section 4).
  double results_at_or_above = 1.0 + (double)at_or_above;
  double results = 1.0 + (double)simulation_count;
  return results_at_or_above / results;
}

/**
 * Look at the simulated values of one test and at the tolerance, and give the p-value.
 *
 * @param double observed
 *   The observed value.
 * @param const double *simulated
 *   The simulated values, or NULL.
 * @param size_t count
 *   The number of simulated values.
 * @param double tie_tolerance
 *   The tolerance for a tie.
 * @param double *p_value_out
 *   Receives the p-value, or NaN for a test without one. It stays as it is when the call is wrong.
 *
 * @return enum stats_status
 *   STATS_OK, or why there is no p-value.
 */
static enum stats_status find_p_value(double observed, const double *simulated, size_t count, double tie_tolerance, double *p_value_out) {
  if ((simulated == NULL && count > 0) || !num_is_finite_non_negative(tie_tolerance)) {
    return STATS_BAD_ARGUMENT;
  }
  if (!allocator_is_possible(count, sizeof(*simulated))) {
    return STATS_TOO_LARGE;
  }
  double p_value = compute_p_value(observed, simulated, count, tie_tolerance);
  *p_value_out = p_value;
  return isnan(p_value) ? STATS_NOT_FINITE : STATS_OK;
}

/** {@inheritdoc} */
enum stats_status stats_monte_carlo_p_value(double observed, const double *simulated, size_t count, double tie_tolerance, double *p_value_out) {
  if (p_value_out == NULL) {
    return STATS_BAD_ARGUMENT;
  }
  double p_value = (double)NAN;
  enum stats_status status = find_p_value(observed, simulated, count, tie_tolerance, &p_value);

  // It is written last, because its place may be one of the simulated values.
  *p_value_out = p_value;
  return status;
}

/**
 * Look at the arrays: whether each one that has something to read or to write is there, and whether
 * the p-values can be written without a change of the others.
 *
 * @param const double *observed
 *   The observed values.
 * @param const struct stats_simulations *simulations
 *   The simulated values of at least one test.
 * @param const double *p_values
 *   The place for the p-values.
 *
 * @return enum stats_status
 *   STATS_OK when all of it is so, or why it isn't.
 */
static enum stats_status check_arrays(const double *observed, const struct stats_simulations *simulations, const double *p_values) {
  if (observed == NULL || p_values == NULL) {
    return STATS_BAD_ARGUMENT;
  }
  if (simulations->values == NULL && simulations->simulation_count > 0) {
    return STATS_BAD_ARGUMENT;
  }
  size_t simulated_count = allocator_size_multiply(simulations->test_count, simulations->simulation_count);
  if (!allocator_is_possible(simulations->test_count, sizeof(*observed)) || !allocator_is_possible(simulated_count, sizeof(*simulations->values))) {
    return STATS_TOO_LARGE;
  }
  const struct allocator_block blocks[] = {
    allocator_read_doubles(observed, simulations->test_count),
    allocator_read_doubles(simulations->values, simulated_count),
    allocator_written_doubles(p_values, simulations->test_count),
  };
  return allocator_are_apart(blocks, sizeof(blocks) / sizeof(blocks[0])) ? STATS_OK : STATS_BAD_ARGUMENT;
}

/**
 * Give the simulated values of one test.
 *
 * @param const struct stats_simulations *simulations
 *   The simulated values of all tests.
 * @param size_t test
 *   The place of the test.
 *
 * @return const double*
 *   Its values. NULL when there is no array, because C allows no step from there.
 */
static const double* simulated_values_of(const struct stats_simulations *simulations, size_t test) {
  if (simulations->values == NULL) {
    return NULL;
  }
  return &simulations->values[test * simulations->simulation_count];
}

/** {@inheritdoc} */
enum stats_status stats_monte_carlo_p_values(const double *observed, const struct stats_simulations *simulations, double tie_tolerance, double *p_values_out) {
  if (simulations == NULL || !num_is_finite_non_negative(tie_tolerance)) {
    return STATS_BAD_ARGUMENT;
  }
  if (simulations->test_count == 0) {
    return STATS_OK;
  }
  enum stats_status status = check_arrays(observed, simulations, p_values_out);
  if (status != STATS_OK) {
    return status;
  }
  for (size_t i = 0; i < simulations->test_count; i++) {
    const double *simulated = simulated_values_of(simulations, i);
    p_values_out[i] = compute_p_value(observed[i], simulated, simulations->simulation_count, tie_tolerance);
  }
  return STATS_OK;
}
