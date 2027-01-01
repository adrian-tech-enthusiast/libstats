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
 * @file counts.c
 * @brief Look at the counts of bins, and calculate the term of one bin.
 */

#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stddef.h>
#include <num.h>
#include "../include/stats.h"
#include "counts.h"

/**
 * The most that all bins together may expect. Each order of adding them rounds in another way,
 * and up to this half none of them leaves the numbers that a double has.
 */
#define LARGEST_SUM (DBL_MAX / 2)

/** {@inheritdoc} */
enum stats_status stats_internal_check_count(double count) {
  if (!isfinite(count)) {
    return STATS_NOT_FINITE;
  }
  return (count >= 0.0) ? STATS_OK : STATS_BAD_ARGUMENT;
}

/** {@inheritdoc} */
enum stats_status stats_internal_check_counts(const double *counts, size_t bin_count) {
  for (size_t i = 0; i < bin_count; i++) {
    enum stats_status status = stats_internal_check_count(counts[i]);
    if (status != STATS_OK) {
      return status;
    }
  }
  return STATS_OK;
}

/** {@inheritdoc} */
enum stats_status stats_internal_check_bins(double least_expected, const double *expected, size_t bin_count) {
  enum stats_status status = stats_internal_check_count(least_expected);
  if (status != STATS_OK) {
    return status;
  }
  status = stats_internal_check_counts(expected, bin_count);
  if (status != STATS_OK) {
    return status;
  }
  double sum = num_sum(expected, bin_count);
  return (sum <= LARGEST_SUM) ? STATS_OK : STATS_TOO_LARGE;
}

/** {@inheritdoc} */
bool stats_internal_expects_enough(double least_expected, double sum, size_t addition_count) {
  double largest_error = (double)addition_count * DBL_EPSILON * sum;

  // The difference of two close numbers is exact, so it is compared, and not a limit
  // that would be rounded.
  double missing = least_expected - sum;
  return missing <= largest_error;
}
