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
 * @file wilson.c
 * @brief Give Wilson's interval of a proportion.
 */

#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include "../include/stats.h"

/**
 * The z of the Wilson interval at 95% confidence: the 97.5% quantile of the normal
 * distribution, which leaves 2.5% on each side.
 */
#define WILSON_Z_95 1.959963984540054

/**
 * The z^2 in the formula.
 */
#define WILSON_Z_95_SQUARED (WILSON_Z_95 * WILSON_Z_95)

/**
 * Calculate the interval with the formula of the header.
 *
 * @param size_t successes
 *   The number of successes, at most the number of trials.
 * @param size_t trials
 *   The number of trials, at least 1.
 *
 * @return struct stats_interval
 *   The interval.
 */
static struct stats_interval calculate_interval(size_t successes, size_t trials) {
  // The names are those of the header (Wilson 1927).
  double n = (double)trials;
  double p = (double)successes / n;
  double denominator = 1.0 + (WILSON_Z_95_SQUARED / n);
  double center = (p + (WILSON_Z_95_SQUARED / (2.0 * n))) / denominator;
  double variance = (p * (1.0 - p) / n) + (WILSON_Z_95_SQUARED / (4.0 * n * n));
  double half_width = (WILSON_Z_95 / denominator) * sqrt(variance);

  // Without a success, or with successes only, one end is exactly 0 or 1, and rounding
  // would leave it a last bit beside that.
  struct stats_interval interval;
  interval.low = (successes == 0) ? 0.0 : (center - half_width);

  // With many trials and few failures, rounding can lift the upper end over 1. The lower
  // end can't fall below 0: with a success, it is at least 6% of the center.
  interval.high = (successes == trials) ? 1.0 : fmin(center + half_width, 1.0);
  return interval;
}

/** {@inheritdoc} */
enum stats_status stats_wilson_interval(size_t successes, size_t trials, struct stats_interval *interval_out) {
  if (interval_out == NULL) {
    return STATS_BAD_ARGUMENT;
  }
  *interval_out = (struct stats_interval){.low = (double)NAN, .high = (double)NAN};
  if (trials == 0 || successes > trials) {
    return STATS_BAD_ARGUMENT;
  }
  if (trials > PTRDIFF_MAX) {
    return STATS_TOO_LARGE;
  }

  *interval_out = calculate_interval(successes, trials);
  return STATS_OK;
}
