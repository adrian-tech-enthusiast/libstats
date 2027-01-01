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
 * @file chi_square.c
 * @brief Compare counts with the expected ones: Pearson's chi-square statistic.
 */

#include <math.h>
#include <stddef.h>
#include "../include/stats.h"

/**
 * Look at a count: it has to be finite and not negative.
 *
 * @param double count
 *   The count.
 *
 * @return enum stats_status
 *   STATS_OK, STATS_NOT_FINITE or STATS_BAD_ARGUMENT.
 */
static enum stats_status check_count(double count) {
  if (!isfinite(count)) {
    return STATS_NOT_FINITE;
  }
  return (count >= 0.0) ? STATS_OK : STATS_BAD_ARGUMENT;
}

/**
 * Give the term of one bin in Pearson's sum: (O - E)^2 / E.
 *
 * @param double observed_count
 *   The bin's observed count, O.
 * @param double expected_count
 *   The bin's expected count, E.
 *
 * @return double
 *   The term. For E = 0, it is the formula's limit: 0 when O is 0 too, otherwise infinite.
 */
static double chi_square_term(double observed_count, double expected_count) {
  if (expected_count == 0.0) {
    return (observed_count > 0.0) ? (double)INFINITY : 0.0;
  }
  double deviation = observed_count - expected_count;
  double squared_deviation = deviation * deviation;
  return squared_deviation / expected_count;
}

/**
 * Look at both counts of a bin.
 *
 * @param double observed_count
 *   The observed one.
 * @param double expected_count
 *   The expected one.
 *
 * @return enum stats_status
 *   STATS_OK, or what check_count() says about the first one that isn't right.
 */
static enum stats_status check_bin(double observed_count, double expected_count) {
  enum stats_status status = check_count(observed_count);
  return (status != STATS_OK) ? status : check_count(expected_count);
}

/** {@inheritdoc} */
enum stats_status stats_chi_square(const double *observed, const double *expected, size_t bin_count, double *statistic_out) {
  if (statistic_out == NULL) {
    return STATS_BAD_ARGUMENT;
  }
  *statistic_out = (double)NAN;

  // Without a bin, the 0 of a perfect fit would hide the caller's mistake.
  if (observed == NULL || expected == NULL || bin_count == 0) {
    return STATS_BAD_ARGUMENT;
  }
  double statistic = 0.0;
  for (size_t i = 0; i < bin_count; i++) {
    enum stats_status status = check_bin(observed[i], expected[i]);
    if (status != STATS_OK) {
      return status;
    }
    statistic += chi_square_term(observed[i], expected[i]);
  }
  *statistic_out = statistic;
  return STATS_OK;
}
