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
 * @file stats_spread.h
 * @brief The mean and the variance of a short row, as a function in a header.
 *
 * stats_summarize() gives the same numbers and more, and it is the one to take. This one is for a
 * library that needs them for each of many short rows, such as a normalizing layer: with a call
 * into the compiled library, a row of 16 values takes up to a third longer there.
 *
 * It is the corrected two-pass algorithm of Chan, Golub and LeVeque. The first pass over the values
 * finds their mean. The second one adds up their distances from it, and the squares of those.
 *
 * The bits are those of stats_summarize() when the program is compiled with -ffp-contract=off, as
 * the library is. Otherwise a compiler may join a product and the sum behind it into one step,
 * which rounds once and not twice. gcc doesn't with -std=c11.
 *
 * @see https://doi.org/10.1080/00031305.1983.10483115
 *   Chan, T. F., Golub, G. H. and LeVeque, R. J. (1983). Algorithms for computing the sample
 *   variance: analysis and recommendations. The American Statistician, 37 (3), 242-247.
 */

#ifndef STATS_SPREAD_H
#define STATS_SPREAD_H

#include <math.h>
#include <stdbool.h>
#include <stddef.h>
#include <allocator_size.h>
#include <num_check.h>

/**
 * Where the values of a row lie, and how far from each other.
 */
struct stats_spread {

  /**
   * The mean of the values.
   *
   * @var double mean.
   */
  double mean;

  /**
   * What the rounding of the mean leaves: the mean of all distances from it. For values far from 0,
   * it can be as large as the distances themselves.
   *
   * @var double mean_correction.
   */
  double mean_correction;

  /**
   * The mean of the squared distances from the mean, less the square of the correction. It is never
   * below 0.
   *
   * @var double population_variance.
   */
  double population_variance;
};

/**
 * Values that lie at the same distance from each other. For the library only.
 */
struct stats_internal_row {

  /**
   * The first value.
   *
   * @var const double *first.
   */
  const double *first;

  /**
   * The number of values.
   *
   * @var size_t count.
   */
  size_t count;

  /**
   * How far the next value is: 1 for a list, and the length of a row for a column.
   *
   * @var size_t step.
   */
  size_t step;
};

/**
 * The distances of some values from their mean, added up. For the library only.
 */
struct stats_internal_distances {

  /**
   * The sum of the distances.
   *
   * @var double plain.
   */
  double plain;

  /**
   * The sum of their squares.
   *
   * @var double squared.
   */
  double squared;
};

/**
 * Tell whether all values are equal. For the library only.
 *
 * @param const struct stats_internal_row *row
 *   At least one value.
 *
 * @return bool
 *   true when they are; otherwise false.
 */
static inline bool stats_internal_are_all_equal(const struct stats_internal_row *row) {
  for (size_t i = 1; i < row->count; i++) {
    if (row->first[i * row->step] != row->first[0]) {
      return false;
    }
  }
  return true;
}

/**
 * Calculate the mean of the values, from the first one to the last. For the library only.
 *
 * @param const struct stats_internal_row *row
 *   At least one value.
 *
 * @return double
 *   The mean, rounded.
 */
static inline double stats_internal_calculate_mean(const struct stats_internal_row *row) {
  double sum = 0.0;
  for (size_t i = 0; i < row->count; i++) {
    sum += row->first[i * row->step];
  }
  return sum / (double)row->count;
}

/**
 * Add up the distances from the mean, from the first value to the last. For the library only.
 *
 * @param const struct stats_internal_row *row
 *   The values.
 * @param double mean
 *   Their mean.
 *
 * @return struct stats_internal_distances
 *   Both sums.
 */
static inline struct stats_internal_distances stats_internal_add_up_distances(const struct stats_internal_row *row, double mean) {
  struct stats_internal_distances sums = {.plain = 0.0, .squared = 0.0};
  for (size_t i = 0; i < row->count; i++) {
    double distance = row->first[i * row->step] - mean;
    sums.plain += distance;
    sums.squared += distance * distance;
  }
  return sums;
}

/**
 * Leave out what rounding does to the variance of a very long list: it can bring it below 0. For
 * the library only.
 *
 * @param double variance
 *   The variance, as it was calculated.
 *
 * @return double
 *   The variance, or 0 in place of a number below it.
 */
static inline double stats_internal_lift_to_zero(double variance) {
  return (variance < 0.0) ? 0.0 : variance;
}

/**
 * Find the mean and the variance of values that lie at the same distance from each other. For the
 * library only.
 *
 * @param const struct stats_internal_row *row
 *   At least one value.
 * @param struct stats_internal_distances *distances_out
 *   Receives the sums behind the variance, both 0 for values that are all equal.
 *
 * @return struct stats_spread
 *   The three numbers, all of them NaN when a value isn't finite or a sum doesn't fit in a double.
 */
static inline struct stats_spread stats_internal_measure_row(const struct stats_internal_row *row, struct stats_internal_distances *distances_out) {
  *distances_out = (struct stats_internal_distances){.plain = 0.0, .squared = 0.0};

  // Rounding would leave equal values a tiny spread, and the sum of large ones might not fit.
  bool are_all_equal = stats_internal_are_all_equal(row);
  if (are_all_equal && num_is_finite(row->first[0])) {
    return (struct stats_spread){.mean = row->first[0], .mean_correction = 0.0, .population_variance = 0.0};
  }
  double mean = stats_internal_calculate_mean(row);
  *distances_out = stats_internal_add_up_distances(row, mean);
  double count = (double)row->count;
  double correction = distances_out->plain / count;
  double variance = (distances_out->squared / count) - (correction * correction);

  // A mean that isn't finite leaves distances that aren't, and so a variance that isn't.
  if (!num_is_finite(variance)) {
    return (struct stats_spread){.mean = (double)NAN, .mean_correction = (double)NAN, .population_variance = (double)NAN};
  }
  double population_variance = stats_internal_lift_to_zero(variance);
  return (struct stats_spread){.mean = mean, .mean_correction = correction, .population_variance = population_variance};
}

/**
 * Find the mean and the variance of a row: the numbers of stats_summarize().
 *
 * @param const double *values
 *   The values.
 * @param size_t count
 *   How many there are, at least 1.
 *
 * @return struct stats_spread
 *   The three numbers. All of them are NaN where stats_summarize() has no summary: without a value,
 *   for a value that is NaN or infinite, when a sum doesn't fit in a double, and for a count that
 *   no array can have.
 */
static inline struct stats_spread stats_measure_spread(const double *values, size_t count) {
  if (values == NULL || count == 0 || !allocator_is_possible(count, sizeof(*values))) {
    return (struct stats_spread){.mean = (double)NAN, .mean_correction = (double)NAN, .population_variance = (double)NAN};
  }
  const struct stats_internal_row row = {.first = values, .count = count, .step = 1};
  struct stats_internal_distances distances;
  return stats_internal_measure_row(&row, &distances);
}

#endif // STATS_SPREAD_H
