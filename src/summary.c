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
 * @file summary.c
 * @brief The mean and the spread of a list, or of one column of a table.
 *
 * It is the corrected two-pass algorithm of Chan, Golub and LeVeque. The first pass over the values
 * finds their mean. The second one adds up their distances from it, and the squares of those.
 */

#include <math.h>
#include <stdbool.h>
#include <stddef.h>
#include <allocator_overlap.h>
#include "../include/stats.h"

/**
 * Values that lie at the same distance from each other.
 */
struct value_row {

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
 * Tell whether all values are equal.
 *
 * @param const struct value_row *row
 *   At least one value.
 *
 * @return bool
 *   true when they are; otherwise false.
 */
static bool are_all_equal(const struct value_row *row) {
  for (size_t i = 1; i < row->count; i++) {
    if (row->first[i * row->step] != row->first[0]) {
      return false;
    }
  }
  return true;
}

/**
 * Summarize values that are all equal. Rounding would leave them a tiny spread.
 *
 * @param double value
 *   The value.
 * @param size_t count
 *   How often it is there, at least once.
 *
 * @return struct stats_summary
 *   The summary.
 */
static struct stats_summary summarize_equal_values(double value, size_t count) {
  double sample_spread = (count > 1) ? 0.0 : (double)NAN;
  return (struct stats_summary){.count = count, .mean = value, .sample_variance = sample_spread, .sample_deviation = sample_spread};
}

/**
 * Calculate the mean of the values, from the first one to the last.
 *
 * @param const struct value_row *row
 *   At least one value.
 *
 * @return double
 *   The mean, rounded.
 */
static double calculate_mean(const struct value_row *row) {
  double sum = 0.0;
  for (size_t i = 0; i < row->count; i++) {
    sum += row->first[i * row->step];
  }
  return sum / (double)row->count;
}

/**
 * Leave out what rounding does to the variance of a very long list: it can bring it below 0.
 *
 * @param double variance
 *   The variance, as it was calculated.
 *
 * @return double
 *   The variance, or 0. NaN stays NaN, because it says that a value or a sum had no answer.
 */
static double lift_to_zero(double variance) {
  return (variance < 0.0) ? 0.0 : variance;
}

/**
 * The distances of some values from a number, added up.
 */
struct distance_sums {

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
 * Add up the distances from the mean, from the first value to the last.
 *
 * @param const struct value_row *row
 *   The values.
 * @param double mean
 *   Their mean.
 *
 * @return struct distance_sums
 *   Both sums.
 */
static struct distance_sums add_up_distances(const struct value_row *row, double mean) {
  struct distance_sums sums = {.plain = 0.0, .squared = 0.0};
  for (size_t i = 0; i < row->count; i++) {
    double distance = row->first[i * row->step] - mean;
    sums.plain += distance;
    sums.squared += distance * distance;
  }
  return sums;
}

/**
 * Summarize values that aren't all equal.
 *
 * @param const struct value_row *row
 *   At least two values.
 *
 * @return struct stats_summary
 *   The summary. Its mean or its variance isn't finite when a value isn't, or when a sum doesn't
 *   fit.
 */
static struct stats_summary summarize_different_values(const struct value_row *row) {
  double mean = calculate_mean(row);
  struct distance_sums sums = add_up_distances(row, mean);
  double count = (double)row->count;
  double correction = sums.plain / count;
  double population_variance = lift_to_zero((sums.squared / count) - (correction * correction));
  double sample_variance = lift_to_zero((sums.squared - (sums.plain * correction)) / (count - 1.0));
  return (struct stats_summary){
    .count = row->count,
    .mean = mean,
    .mean_correction = correction,
    .population_variance = population_variance,
    .population_deviation = sqrt(population_variance),
    .sample_variance = sample_variance,
    .sample_deviation = sqrt(sample_variance),
  };
}

/**
 * Summarize a row of values.
 *
 * @param const struct value_row *row
 *   At least one value.
 * @param struct stats_summary *summary_out
 *   Receives the summary, on success only.
 *
 * @return enum stats_status
 *   STATS_OK or STATS_NOT_FINITE.
 */
static enum stats_status summarize_row(const struct value_row *row, struct stats_summary *summary_out) {
  struct stats_summary summary = are_all_equal(row) ? summarize_equal_values(row->first[0], row->count) : summarize_different_values(row);

  // A value that is NaN or infinite leaves a mean that isn't finite.
  if (!isfinite(summary.mean) || !isfinite(summary.population_variance)) {
    return STATS_NOT_FINITE;
  }
  *summary_out = summary;
  return STATS_OK;
}

/**
 * Write a summary that nobody can go on with: no values, and only NaN.
 *
 * @param struct stats_summary *summary_out
 *   Receives it.
 */
static void write_no_summary(struct stats_summary *summary_out) {
  double none = (double)NAN;
  *summary_out = (struct stats_summary){.count = 0, .mean = none, .mean_correction = none, .population_variance = none, .population_deviation = none, .sample_variance = none, .sample_deviation = none};
}

/** {@inheritdoc} */
enum stats_status stats_summarize(const double *values, size_t count, struct stats_summary *summary_out) {
  if (summary_out == NULL) {
    return STATS_BAD_ARGUMENT;
  }
  write_no_summary(summary_out);
  if (values == NULL || count == 0) {
    return STATS_BAD_ARGUMENT;
  }
  struct value_row row = {.first = values, .count = count, .step = 1};
  return summarize_row(&row, summary_out);
}

/** {@inheritdoc} */
enum stats_status stats_summarize_column(const struct stats_column *column, struct stats_summary *summary_out) {
  if (summary_out == NULL) {
    return STATS_BAD_ARGUMENT;
  }
  write_no_summary(summary_out);
  if (column == NULL || column->values == NULL) {
    return STATS_BAD_ARGUMENT;
  }
  if (column->row_count == 0 || column->column >= column->column_count) {
    return STATS_BAD_ARGUMENT;
  }
  struct value_row row = {.first = &column->values[column->column], .count = column->row_count, .step = column->column_count};
  return summarize_row(&row, summary_out);
}
