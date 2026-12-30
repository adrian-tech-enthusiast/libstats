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
#include <stddef.h>
#include <stdint.h>
#include <allocator.h>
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
 * @return int
 *   1 when it is, otherwise 0.
 */
static int is_above_or_tied(double simulated, double observed, double largest_distance) {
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

/** {@inheritdoc} */
double stats_monte_carlo_p_value(double observed, const double *simulated, size_t count, double tie_tolerance) {
  if (simulated == NULL && count > 0) {
    return NAN;
  }

  // A simulation without a result is no evidence, and to count it as below the observed
  // value would make the p-value smaller.
  if (isnan(observed) || num_holds_nan(simulated, count)) {
    return NAN;
  }
  if (!num_is_finite_non_negative(tie_tolerance)) {
    return NAN;
  }
  double largest_distance = tie_distance(observed, tie_tolerance);
  if (!isfinite(largest_distance)) {
    return NAN;
  }
  size_t at_or_above = count_at_or_above(simulated, count, observed, largest_distance);

  // The observed value counts as one of the results, so the p-value is never 0
  // (Phipson and Smyth, 2010, section 4).
  double results_at_or_above = 1.0 + (double)at_or_above;
  double results = 1.0 + (double)count;
  return results_at_or_above / results;
}

/**
 * Tell whether every array that has something to read or to write is there.
 *
 * @param const double *observed
 *   The observed values.
 * @param const struct stats_simulations *simulations
 *   The simulated values of at least one test.
 * @param const double *p_values
 *   The place for the p-values.
 *
 * @return int
 *   1 when all of them are, otherwise 0.
 */
static int arrays_are_there(const double *observed, const struct stats_simulations *simulations, const double *p_values) {
  int has_simulated = simulations->values != NULL || simulations->simulation_count == 0;
  return observed != NULL && p_values != NULL && has_simulated != 0;
}

/**
 * Tell whether the p-values can be written without a change of the observed and the simulated
 * values.
 *
 * @param const double *observed
 *   The observed values.
 * @param const struct stats_simulations *simulations
 *   The simulated values.
 * @param const double *p_values
 *   The place for the p-values.
 *
 * @return int
 *   1 when they can. 0 when the place overlaps one of the inputs, or when the bytes of an
 *   array don't fit in a size_t.
 */
static int arrays_are_apart(const double *observed, const struct stats_simulations *simulations, const double *p_values) {
  size_t test_size = allocator_size_multiply(simulations->test_count, sizeof(double));
  size_t simulated_size = allocator_size_multiply(test_size, simulations->simulation_count);

  // SIZE_MAX says that a size doesn't fit. No array is that large.
  if (test_size == SIZE_MAX || simulated_size == SIZE_MAX) {
    return 0;
  }
  if (allocator_blocks_overlap(observed, test_size, p_values, test_size)) {
    return 0;
  }
  return !allocator_blocks_overlap(simulations->values, simulated_size, p_values, test_size);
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
int stats_monte_carlo_p_values(const double *observed, const struct stats_simulations *simulations, double tie_tolerance, double *p_values_out) {
  if (simulations == NULL || !num_is_finite_non_negative(tie_tolerance)) {
    return 1;
  }
  if (simulations->test_count == 0) {
    return 0;
  }
  if (!arrays_are_there(observed, simulations, p_values_out) || !arrays_are_apart(observed, simulations, p_values_out)) {
    return 1;
  }
  for (size_t i = 0; i < simulations->test_count; i++) {
    const double *simulated = simulated_values_of(simulations, i);
    p_values_out[i] = stats_monte_carlo_p_value(observed[i], simulated, simulations->simulation_count, tie_tolerance);
  }
  return 0;
}
