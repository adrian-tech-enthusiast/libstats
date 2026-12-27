/**
 * @file wilson.c
 * @brief Give Wilson's interval of a proportion.
 */

#include <math.h>
#include <stddef.h>
#include "../include/stats.h"

/**
 * The z of the Wilson interval at 95% confidence: the 97.5% quantile of the normal
 * distribution, which leaves 2.5% on each side.
 */
#define WILSON_Z_95 1.959963984540054

/**
 * The z^2 in the formulas of the Wilson interval.
 */
#define WILSON_Z_95_SQUARED (WILSON_Z_95 * WILSON_Z_95)

/**
 * Give the correction that both parts of Wilson's interval have: z^2/n.
 *
 * @param double trials
 *   The number of trials, n.
 *
 * @return double
 *   The correction.
 */
static double wilson_correction(double trials) {
  return WILSON_Z_95_SQUARED / trials;
}

/**
 * Give the denominator of both parts of Wilson's interval: 1 + z^2/n.
 *
 * @param double trials
 *   The number of trials, n.
 *
 * @return double
 *   The denominator.
 */
static double wilson_denominator(double trials) {
  double correction = wilson_correction(trials);
  return 1.0 + correction;
}

/**
 * Give the center of Wilson's interval (Wilson 1927):
 *   center = (p + z^2/(2n)) / (1 + z^2/n)
 *
 * @param double proportion
 *   The observed proportion, p.
 * @param double trials
 *   The number of trials, n.
 *
 * @return double
 *   The center.
 */
static double wilson_center(double proportion, double trials) {
  double correction = wilson_correction(trials);
  double half_correction = correction / 2.0;
  double numerator = proportion + half_correction;
  double denominator = wilson_denominator(trials);
  return numerator / denominator;
}

/**
 * Give the half-width of Wilson's interval (Wilson 1927):
 *   half-width = (z / (1 + z^2/n)) * sqrt(p(1 - p)/n + z^2/(4n^2))
 *
 * @param double proportion
 *   The observed proportion, p.
 * @param double trials
 *   The number of trials, n.
 *
 * @return double
 *   The half-width.
 */
static double wilson_half_width(double proportion, double trials) {
  // The variance of the proportion: p(1 - p)/n.
  double other_proportion = 1.0 - proportion;
  double variance_of_one_trial = proportion * other_proportion;
  double variance = variance_of_one_trial / trials;

  // What Wilson adds to it: z^2/(4n^2).
  double trials_squared = trials * trials;
  double added_variance_divisor = 4.0 * trials_squared;
  double added_variance = WILSON_Z_95_SQUARED / added_variance_divisor;

  double corrected_variance = variance + added_variance;
  double standard_error = sqrt(corrected_variance);
  double denominator = wilson_denominator(trials);
  double factor = WILSON_Z_95 / denominator;
  return factor * standard_error;
}

/** {@inheritdoc} */
int stats_wilson_interval(size_t successes, size_t trials, double *low_out, double *high_out) {
  if (low_out == NULL || high_out == NULL || low_out == high_out) {
    return 1;
  }
  if (trials == 0 || successes > trials) {
    return 1;
  }
  double proportion = (double)successes / (double)trials;
  double center = wilson_center(proportion, (double)trials);
  double half_width = wilson_half_width(proportion, (double)trials);
  double low = center - half_width;
  double high = center + half_width;

  // Without a success, or with successes only, one end is exactly 0 or 1, and rounding
  // would leave it a last bit beside that.
  *low_out = (successes == 0) ? 0.0 : low;

  // With many trials and few failures, rounding can lift the upper end over 1. The lower
  // end can't fall below 0: with a success, it is at least 6% of the center.
  *high_out = (successes == trials) ? 1.0 : fmin(high, 1.0);
  return 0;
}
