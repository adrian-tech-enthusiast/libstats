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
 * @file summary_unit_tests.c
 * @brief Unit tests for the mean and the spread of a list.
 */

#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdio.h>
#include <test.h>
#include "../include/stats.h"
#include "summary_unit_tests.h"

/**
 * The room for the name of a check.
 */
#define NAME_SIZE 256

/**
 * The most values of a known list.
 */
#define MOST_VALUES 8

/**
 * How far a variance may be from the known one, as a part of it.
 */
#define PART 4e-15

/**
 * A list and what is known about it.
 */
struct summary_case {

  /**
   * What the list is, for the line of the check.
   *
   * @var const char *name.
   */
  const char *name;

  /**
   * The number of values.
   *
   * @var size_t count.
   */
  size_t count;

  /**
   * The values.
   *
   * @var double values[MOST_VALUES].
   */
  double values[MOST_VALUES];

  /**
   * The mean.
   *
   * @var double mean.
   */
  double mean;

  /**
   * The variance that divides by the number of values.
   *
   * @var double population_variance.
   */
  double population_variance;

  /**
   * The variance that divides by one less.
   *
   * @var double sample_variance.
   */
  double sample_variance;
};

/**
 * The known lists. In the last two, the values are so far from 0 that their sum is rounded.
 */
static const struct summary_case summary_cases[] = {
  {"eight values with a deviation of 2", 8, {2.0, 4.0, 4.0, 4.0, 5.0, 5.0, 7.0, 9.0}, 5.0, 4.0, 32.0 / 7.0},
  {"two values", 2, {1.0, 3.0}, 2.0, 1.0, 2.0},
  {"values around 0", 3, {-3.0, 0.0, 3.0}, 0.0, 6.0, 9.0},
  {"a billion and a little more", 4, {1e9 + 4.0, 1e9 + 7.0, 1e9 + 13.0, 1e9 + 16.0}, 1e9 + 10.0, 22.5, 30.0},
  {"neighbors of 2^53", 3, {0x1.0p53, 0x1.0p53 + 2.0, 0x1.0p53 + 4.0}, 0x1.0p53 + 2.0, 8.0 / 3.0, 4.0},
  {"neighbors whose mean no double has", 4, {0x1.0p53, 0x1.0p53, 0x1.0p53, 0x1.0p53 + 2.0}, 0x1.0p53, 0.75, 1.0},
};

/**
 * Check one number of a summary, with the name of the list in the line of the check.
 *
 * @param const char *list_name
 *   What the list is.
 * @param const char *number_name
 *   What the number is.
 * @param double actual
 *   The number.
 * @param double expected
 *   What it should be.
 * @param double part
 *   How far it may be from that, as a part of it.
 *
 * @return size_t
 *   0 when the check passed, otherwise 1.
 */
static size_t check_number(const char *list_name, const char *number_name, double actual, double expected, double part) {
  struct unit_test_tolerance tolerance = unit_test_within_part(part);
  char name[NAME_SIZE];
  snprintf(name, sizeof(name), "%s: the %s", list_name, number_name);
  return unit_test_close_value(name, tolerance, actual, expected);
}

/**
 * Check the known lists.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_cases(void) {
  size_t failures = 0;
  for (size_t i = 0; i < sizeof(summary_cases) / sizeof(summary_cases[0]); i++) {
    const struct summary_case *known = &summary_cases[i];
    struct stats_summary summary = {.count = 0};
    enum stats_status status = stats_summarize(known->values, known->count, &summary);
    double population_deviation = sqrt(known->population_variance);
    double sample_deviation = sqrt(known->sample_variance);
    failures += unit_test_report(known->name, "the list is accepted", status == STATS_OK && summary.count == known->count);
    failures += check_number(known->name, "mean", summary.mean, known->mean, 0.0);
    failures += check_number(known->name, "variance as a population", summary.population_variance, known->population_variance, PART);
    failures += check_number(known->name, "variance as a sample", summary.sample_variance, known->sample_variance, PART);
    failures += check_number(known->name, "deviation as a population", summary.population_deviation, population_deviation, PART);
    failures += check_number(known->name, "deviation as a sample", summary.sample_deviation, sample_deviation, PART);
  }
  return failures;
}

/**
 * Check what the rounding of the mean leaves.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_correction(void) {
  static const double exact[] = {1.0, 3.0};
  static const double rounded[] = {0x1.0p53, 0x1.0p53, 0x1.0p53, 0x1.0p53 + 2.0};
  struct stats_summary of_exact = {.mean_correction = NAN};
  struct stats_summary of_rounded = {.mean_correction = NAN};
  enum stats_status exact_status = stats_summarize(exact, 2, &of_exact);
  enum stats_status rounded_status = stats_summarize(rounded, 4, &of_rounded);
  size_t failures = unit_test_report("stats_summarize()", "both lists are accepted", exact_status == STATS_OK && rounded_status == STATS_OK);
  failures += unit_test_value("a mean that is exact leaves nothing", of_exact.mean_correction, 0.0);
  return failures + unit_test_value("a mean that is half too small leaves a half", of_rounded.mean_correction, 0.5);
}

/**
 * The number of values in a long list.
 */
#define LONG_COUNT 1100000

/**
 * Check a long list of equal values, and one that has a single other value. The sum of 0.3 is
 * rounded again and again, so the mean of the second list is far beside its values. Its variance
 * is nearly 0, and the rounding alone would bring it below that.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_long_lists(void) {
  struct unit_test_tolerance tolerance = unit_test_within(1e-30);
  static double values[LONG_COUNT];
  for (size_t i = 0; i < LONG_COUNT; i++) {
    values[i] = 0.3;
  }
  struct stats_summary equal = {.count = 0};
  struct stats_summary nearly_equal = {.count = 0};
  enum stats_status equal_status = stats_summarize(values, LONG_COUNT, &equal);
  values[LONG_COUNT - 1] = nextafter(0.3, 1.0);
  enum stats_status status = stats_summarize(values, LONG_COUNT, &nearly_equal);
  bool has_no_spread = (equal.population_variance == 0.0 && equal.population_deviation == 0.0);
  bool has_no_sample_spread = (equal.sample_variance == 0.0 && equal.sample_deviation == 0.0);
  size_t failures = unit_test_report("many equal values", "their mean is the value itself", equal_status == STATS_OK && equal.mean == 0.3);
  failures += unit_test_report("many equal values", "they have no spread", has_no_spread && has_no_sample_spread);
  failures += unit_test_report("many values with a single other one", "they are accepted", status == STATS_OK);
  failures += unit_test_close_value("many values with a single other one: the variance as a population", tolerance, nearly_equal.population_variance, 0.0);
  failures += unit_test_close_value("many values with a single other one: the variance as a sample", tolerance, nearly_equal.sample_variance, 0.0);
  bool is_below_zero = (nearly_equal.population_variance < 0.0 || nearly_equal.sample_variance < 0.0);
  bool is_nan = isnan(nearly_equal.population_deviation);
  return failures + unit_test_report("many values with a single other one", "no variance is below 0, so each deviation is a number", !is_below_zero && !is_nan);
}

/**
 * Check a single value: it has no spread as a population, and no answer as a sample.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_single_value(void) {
  static const double value[] = {-7.5};
  struct stats_summary summary = {.count = 0};
  enum stats_status status = stats_summarize(value, 1, &summary);
  size_t failures = unit_test_report("a single value", "it is accepted", status == STATS_OK && summary.count == 1);
  failures += check_number("a single value", "mean", summary.mean, -7.5, 0.0);
  failures += check_number("a single value", "variance as a population", summary.population_variance, 0.0, 0.0);
  failures += check_number("a single value", "deviation as a population", summary.population_deviation, 0.0, 0.0);
  bool is_variance_nan = isnan(summary.sample_variance);
  bool is_deviation_nan = isnan(summary.sample_deviation);
  return failures + unit_test_report("a single value", "it says nothing about the spread as a sample", is_variance_nan && is_deviation_nan);
}

/**
 * Tell whether two summaries are the same, to the last bit.
 *
 * @param const struct stats_summary *first
 *   The first one.
 * @param const struct stats_summary *second
 *   The second one.
 *
 * @return bool
 *   true when they are; otherwise false.
 */
static bool are_same_summaries(const struct stats_summary *first, const struct stats_summary *second) {
  const double of_first[] = {first->mean, first->mean_correction, first->population_variance, first->population_deviation, first->sample_variance, first->sample_deviation};
  const double of_second[] = {second->mean, second->mean_correction, second->population_variance, second->population_deviation, second->sample_variance, second->sample_deviation};
  bool are_same = unit_test_are_same_numbers(of_first, of_second, sizeof(of_first) / sizeof(of_first[0]));
  return first->count == second->count && are_same;
}

/**
 * The rows and the columns of a table.
 */
#define ROW_COUNT 5
#define COLUMN_COUNT 3

/**
 * Check each column of a table: its summary is that of the same values in a list. The values of the
 * last column are equal, and their sum doesn't fit in a double, so a function that looks at the
 * neighbors of a value in place of its column refuses them.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_columns(void) {
  static const double table[ROW_COUNT][COLUMN_COUNT] = {
    {1.0, 0.1, 1e308}, {2.0, 0.2, 1e308}, {4.0, 0.7, 1e308}, {8.0, 0.1, 1e308}, {16.0, 0.3, 1e308},
  };
  size_t failures = 0;
  for (size_t column = 0; column < COLUMN_COUNT; column++) {
    double list[ROW_COUNT];
    for (size_t row = 0; row < ROW_COUNT; row++) {
      list[row] = table[row][column];
    }
    const struct stats_column place = {.values = &table[0][0], .row_count = ROW_COUNT, .column_count = COLUMN_COUNT, .column = column};
    struct stats_summary of_column = {.count = 0};
    struct stats_summary of_list = {.count = 0};
    enum stats_status column_status = stats_summarize_column(&place, &of_column);
    enum stats_status list_status = stats_summarize(list, ROW_COUNT, &of_list);
    bool are_same = are_same_summaries(&of_column, &of_list);
    char name[NAME_SIZE];
    snprintf(name, sizeof(name), "column %zu has the summary of the same values in a list", column);
    failures += unit_test_report("stats_summarize_column()", name, column_status == STATS_OK && list_status == STATS_OK && are_same);
  }
  return failures;
}

/**
 * Give a summary with a number at each place, such as one of an earlier call.
 *
 * @return struct stats_summary
 *   The summary.
 */
static struct stats_summary earlier_summary(void) {
  return (struct stats_summary){.count = 7, .mean = 7.0, .mean_correction = 7.0, .population_variance = 7.0, .population_deviation = 7.0, .sample_variance = 7.0, .sample_deviation = 7.0};
}

/**
 * Check that a call was refused, and that nobody can go on with an earlier summary.
 *
 * @param const char *name
 *   What is refused.
 * @param enum stats_status status
 *   The status of the call.
 * @param enum stats_status expected
 *   What it should be.
 * @param const struct stats_summary *summary
 *   The summary after the call.
 *
 * @return size_t
 *   0 when the check passed, otherwise 1.
 */
static size_t check_refused(const char *name, enum stats_status status, enum stats_status expected, const struct stats_summary *summary) {
  const struct stats_summary nothing = {.count = 0, .mean = NAN, .mean_correction = NAN, .population_variance = NAN, .population_deviation = NAN, .sample_variance = NAN, .sample_deviation = NAN};
  bool is_empty = are_same_summaries(summary, &nothing);
  return unit_test_report(name, "it is refused, and each number is NaN", status == expected && is_empty);
}

/**
 * Check one list that is refused.
 *
 * @param const double *values
 *   The values.
 * @param size_t count
 *   Their number.
 * @param enum stats_status expected
 *   The status.
 * @param const char *name
 *   What is refused.
 *
 * @return size_t
 *   0 when the check passed, otherwise 1.
 */
static size_t check_refused_list(const double *values, size_t count, enum stats_status expected, const char *name) {
  struct stats_summary summary = earlier_summary();
  enum stats_status status = stats_summarize(values, count, &summary);
  return check_refused(name, status, expected, &summary);
}

/**
 * Check the lists that are refused.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_refused_lists(void) {
  static const double right[] = {1.0, 2.0};
  static const double no_number[] = {1.0, NAN};
  static const double single_nan[] = {NAN};
  static const double infinite[] = {1.0, INFINITY};
  static const double only_infinite[] = {INFINITY, INFINITY};
  static const double too_large[] = {DBL_MAX, DBL_MAX / 2.0};
  static const double too_far_apart[] = {-0x1.0p600, 0x1.0p600};
  size_t failures = check_refused_list(NULL, 2, STATS_BAD_ARGUMENT, "no list");
  failures += check_refused_list(right, 0, STATS_BAD_ARGUMENT, "a list without a value");
  failures += check_refused_list(no_number, 2, STATS_NOT_FINITE, "a list with a NaN");
  failures += check_refused_list(single_nan, 1, STATS_NOT_FINITE, "a single NaN");
  failures += check_refused_list(infinite, 2, STATS_NOT_FINITE, "a list with an infinite value");
  failures += check_refused_list(only_infinite, 2, STATS_NOT_FINITE, "a list of infinite values");
  failures += check_refused_list(too_large, 2, STATS_NOT_FINITE, "values whose sum doesn't fit");
  failures += check_refused_list(too_far_apart, 2, STATS_NOT_FINITE, "values whose squares don't fit");
  enum stats_status without_place = stats_summarize(right, 2, NULL);
  return failures + unit_test_report("stats_summarize()", "no place for the summary is refused", without_place == STATS_BAD_ARGUMENT);
}

/**
 * Check one column that is refused.
 *
 * @param const struct stats_column *column
 *   The column.
 * @param enum stats_status expected
 *   The status.
 * @param const char *name
 *   What is refused.
 *
 * @return size_t
 *   0 when the check passed, otherwise 1.
 */
static size_t check_refused_column(const struct stats_column *column, enum stats_status expected, const char *name) {
  struct stats_summary summary = earlier_summary();
  enum stats_status status = stats_summarize_column(column, &summary);
  return check_refused(name, status, expected, &summary);
}

/**
 * Check the columns that are refused.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_refused_columns(void) {
  static const double table[] = {1.0, 2.0, 3.0, NAN};
  const struct stats_column right = {.values = table, .row_count = 2, .column_count = 2, .column = 0};
  const struct stats_column with_nan = {.values = table, .row_count = 2, .column_count = 2, .column = 1};
  const struct stats_column without_table = {.values = NULL, .row_count = 2, .column_count = 2, .column = 0};
  const struct stats_column without_rows = {.values = table, .row_count = 0, .column_count = 2, .column = 0};
  const struct stats_column without_columns = {.values = table, .row_count = 2, .column_count = 0, .column = 0};
  const struct stats_column behind_last = {.values = table, .row_count = 2, .column_count = 2, .column = 2};
  size_t failures = check_refused_column(NULL, STATS_BAD_ARGUMENT, "no column");
  failures += check_refused_column(&with_nan, STATS_NOT_FINITE, "a column with a NaN");
  failures += check_refused_column(&without_table, STATS_BAD_ARGUMENT, "a column without its table");
  failures += check_refused_column(&without_rows, STATS_BAD_ARGUMENT, "a column of a table without rows");
  failures += check_refused_column(&without_columns, STATS_BAD_ARGUMENT, "a column of a table without columns");
  failures += check_refused_column(&behind_last, STATS_BAD_ARGUMENT, "a column behind the last one");
  enum stats_status without_place = stats_summarize_column(&right, NULL);
  return failures + unit_test_report("stats_summarize_column()", "no place for the summary is refused", without_place == STATS_BAD_ARGUMENT);
}

/** {@inheritdoc} */
size_t run_summary_unit_tests(void) {
  size_t failures = check_cases();
  failures += check_correction();
  failures += check_long_lists();
  failures += check_single_value();
  failures += check_columns();
  failures += check_refused_lists();
  failures += check_refused_columns();
  return failures;
}
