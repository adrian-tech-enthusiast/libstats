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
 * @file counts.h
 * @brief What the chi-square statistic and the pools of bins both need: they look at the counts,
 * and
 *   calculate the term of one bin.
 *
 * These functions belong to the library alone: the caller has checked the pointers.
 */

#ifndef COUNTS_H
#define COUNTS_H

#include <math.h>
#include <stdbool.h>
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
enum stats_status stats_internal_check_count(double count);

/**
 * Look at all counts of an array.
 *
 * @param const double *counts
 *   The counts.
 * @param size_t bin_count
 *   How many there are.
 *
 * @return enum stats_status
 *   STATS_OK, or what stats_internal_check_count() says about the first one that isn't right.
 */
enum stats_status stats_internal_check_counts(const double *counts, size_t bin_count);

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
static inline double stats_internal_chi_square_term(double observed_count, double expected_count) {
  if (expected_count == 0.0) {
    return (observed_count > 0.0) ? (double)INFINITY : 0.0;
  }
  double deviation = observed_count - expected_count;
  double squared_deviation = deviation * deviation;
  return squared_deviation / expected_count;
}

/**
 * Look at the bins that are put together: the expected counts, their sum and the least count.
 *
 * @param double least_expected
 *   What a pool has to expect.
 * @param const double *expected
 *   The expected counts.
 * @param size_t bin_count
 *   How many there are.
 *
 * @return enum stats_status
 *   STATS_OK, or why they can't be put together.
 */
enum stats_status stats_internal_check_bins(double least_expected, const double *expected, size_t bin_count);

/**
 * Tell whether a pool expects the least count, also when its sum is a little below only because
 * it is rounded: 0.1, 0.2, 4.1 and 0.6 are 5 together, and 4.999999999999999 in a double.
 *
 * An addition is wrong by at most half of DBL_EPSILON times its result, and no result is larger
 * than the last one, the sum. The numbers that are added can be rounded as well, as 0.1 is. So
 * each addition gets twice that much: DBL_EPSILON times the sum.
 *
 * @param double least_expected
 *   The least count.
 * @param double sum
 *   What the pool expects.
 * @param size_t addition_count
 *   How many additions the sum took. With 0 it is the count of one bin, and nothing is added
 *   to it.
 *
 * @return bool
 *   true when it does; otherwise false.
 */
bool stats_internal_expects_enough(double least_expected, double sum, size_t addition_count);

#endif // COUNTS_H
