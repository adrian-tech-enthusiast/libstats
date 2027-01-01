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
#include <num.h>
#include "../include/stats.h"

/**
 * Give the term of one bin in Pearson's sum: (O - E)^2 / E.
 *
 * @param double observed_count
 *   The bin's observed count, O.
 * @param double expected_count
 *   The bin's expected count, E.
 *
 * @return double
 *   The term. For E = 0, it is the formula's limit: 0 when O is 0 too, otherwise
 *   INFINITY. NAN when one of the two is negative or not finite.
 */
static double chi_square_term(double observed_count, double expected_count) {
  if (!num_is_finite_non_negative(observed_count) || !num_is_finite_non_negative(expected_count)) {
    return (double)NAN;
  }
  if (expected_count == 0.0) {
    return (observed_count > 0.0) ? (double)INFINITY : 0.0;
  }
  double deviation = observed_count - expected_count;
  double squared_deviation = deviation * deviation;
  return squared_deviation / expected_count;
}

/** {@inheritdoc} */
double stats_chi_square(const double *observed, const double *expected, size_t count) {
  if (count == 0) {
    return 0.0;
  }

  // The 0 of a perfect fit would hide the caller's mistake.
  if (observed == NULL || expected == NULL) {
    return (double)NAN;
  }

  // The sum keeps what a term says about its bin, wherever the bin is: INFINITY plus
  // a finite number stays INFINITY, and NAN plus anything stays NAN.
  double statistic = 0.0;
  for (size_t i = 0; i < count; i++) {
    statistic += chi_square_term(observed[i], expected[i]);
  }
  return statistic;
}
