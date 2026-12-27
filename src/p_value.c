/**
 * @file p_value.c
 * @brief Compare a result with simulated ones: the Monte Carlo p-value.
 */

#include <math.h>
#include <stddef.h>
#include "../include/stats.h"
#include "numbers.h"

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
 *   infinite value, which has no neighbours.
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

/**
 * Tell whether one of the values is a NaN.
 *
 * @param const double *values
 *   The values.
 * @param size_t count
 *   Their number.
 *
 * @return int
 *   1 when one is, otherwise 0.
 */
static int array_holds_nan(const double *values, size_t count) {
  for (size_t i = 0; i < count; i++) {
    if (isnan(values[i])) {
      return 1;
    }
  }
  return 0;
}

/** {@inheritdoc} */
double stats_monte_carlo_p_value(double observed, const double *simulated, size_t count, double tie_tolerance) {
  if (simulated == NULL && count > 0) {
    return NAN;
  }

  // A simulation without a result is no evidence, and to count it as below the observed
  // value would make the p-value smaller.
  if (isnan(observed) || array_holds_nan(simulated, count)) {
    return NAN;
  }
  if (!stats_internal_is_finite_non_negative(tie_tolerance)) {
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
