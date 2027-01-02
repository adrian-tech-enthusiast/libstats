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
 * The algorithm stands in stats_spread.h, as functions that are compiled into each caller.
 */

#include <math.h>
#include <stddef.h>
#include <allocator_size.h>
#include "../include/stats.h"
#include "../include/stats_spread.h"

/**
 * Calculate the variance of what a sample was taken from.
 *
 * @param const struct stats_internal_distances *distances
 *   The distances of the values from their mean, added up.
 * @param size_t count
 *   The number of values, at least 1.
 *
 * @return double
 *   The variance; NaN for a single value, which says nothing about the spread.
 */
static double calculate_sample_variance(const struct stats_internal_distances *distances, size_t count) {
  if (count == 1) {
    return (double)NAN;
  }
  double correction = distances->plain / (double)count;
  return stats_internal_lift_to_zero((distances->squared - (distances->plain * correction)) / ((double)count - 1.0));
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

/**
 * Summarize a row of values.
 *
 * @param const struct stats_internal_row *row
 *   At least one value.
 * @param struct stats_summary *summary_out
 *   Receives the summary, or one without a value. It is written last, because one of its numbers
 *   may be a value of the row.
 *
 * @return enum stats_status
 *   STATS_OK or STATS_NOT_FINITE.
 */
static enum stats_status summarize_row(const struct stats_internal_row *row, struct stats_summary *summary_out) {
  struct stats_internal_distances distances;
  struct stats_spread spread = stats_internal_measure_row(row, &distances);
  if (isnan(spread.population_variance)) {
    write_no_summary(summary_out);
    return STATS_NOT_FINITE;
  }
  double sample_variance = calculate_sample_variance(&distances, row->count);
  *summary_out = (struct stats_summary){
    .count = row->count,
    .mean = spread.mean,
    .mean_correction = spread.mean_correction,
    .population_variance = spread.population_variance,
    .population_deviation = sqrt(spread.population_variance),
    .sample_variance = sample_variance,
    .sample_deviation = sqrt(sample_variance),
  };
  return STATS_OK;
}

/**
 * Look at the values of a list or of a table.
 *
 * @param const double *values
 *   The values, or NULL.
 * @param size_t count
 *   How many there are in all rows together.
 *
 * @return enum stats_status
 *   STATS_OK when they can be read, or why they can't.
 */
static enum stats_status check_values(const double *values, size_t count) {
  if (values == NULL || count == 0) {
    return STATS_BAD_ARGUMENT;
  }
  return allocator_is_possible(count, sizeof(*values)) ? STATS_OK : STATS_TOO_LARGE;
}

/** {@inheritdoc} */
enum stats_status stats_summarize(const double *values, size_t count, struct stats_summary *summary_out) {
  if (summary_out == NULL) {
    return STATS_BAD_ARGUMENT;
  }
  enum stats_status status = check_values(values, count);
  if (status != STATS_OK) {
    write_no_summary(summary_out);
    return status;
  }
  struct stats_internal_row row = {.first = values, .count = count, .step = 1};
  return summarize_row(&row, summary_out);
}

/**
 * Look at a column and its table.
 *
 * @param const struct stats_column *column
 *   The column, or NULL.
 *
 * @return enum stats_status
 *   STATS_OK when its values can be read, or why they can't.
 */
static enum stats_status check_column(const struct stats_column *column) {
  if (column == NULL || column->column >= column->column_count) {
    return STATS_BAD_ARGUMENT;
  }
  size_t value_count = allocator_size_multiply(column->row_count, column->column_count);
  return check_values(column->values, value_count);
}

/** {@inheritdoc} */
enum stats_status stats_summarize_column(const struct stats_column *column, struct stats_summary *summary_out) {
  if (summary_out == NULL) {
    return STATS_BAD_ARGUMENT;
  }
  enum stats_status status = check_column(column);
  if (status != STATS_OK) {
    write_no_summary(summary_out);
    return status;
  }
  struct stats_internal_row row = {.first = &column->values[column->column], .count = column->row_count, .step = column->column_count};
  return summarize_row(&row, summary_out);
}
