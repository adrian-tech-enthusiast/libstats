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
 * @file order_unit_tests.c
 * @brief Unit tests for the places of values in their order.
 */

#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <test.h>
#include "../include/stats.h"
#include "order_unit_tests.h"

/**
 * The room for the name of a check.
 */
#define NAME_SIZE 256

/**
 * The number of values in a known order.
 */
#define VALUE_COUNT 6

/**
 * The most values of a comparison.
 */
#define MOST_VALUES 60

/**
 * What a place holds before a call that must not write it.
 */
#define UNTOUCHED 77

/**
 * Some values and both of their orders.
 */
struct order_case {

  /**
   * What the case is, for the line of the check.
   *
   * @var const char *name.
   */
  const char *name;

  /**
   * The values.
   *
   * @var double values[VALUE_COUNT].
   */
  double values[VALUE_COUNT];

  /**
   * The places, from the largest value to the smallest one.
   *
   * @var size_t from_largest[VALUE_COUNT].
   */
  size_t from_largest[VALUE_COUNT];

  /**
   * The places, from the smallest value to the largest one.
   *
   * @var size_t from_smallest[VALUE_COUNT].
   */
  size_t from_smallest[VALUE_COUNT];
};

/**
 * The known orders.
 */
static const struct order_case order_cases[] = {
  {"six different values", {3.0, -1.0, 4.0, 1.0, 5.0, 2.0}, {4, 2, 0, 5, 3, 1}, {1, 3, 5, 0, 2, 4}},
  {"values that are in order already", {1.0, 2.0, 3.0, 4.0, 5.0, 6.0}, {5, 4, 3, 2, 1, 0}, {0, 1, 2, 3, 4, 5}},
  {"equal values keep the order of their places", {2.0, 1.0, 2.0, 1.0, 2.0, 1.0}, {0, 2, 4, 1, 3, 5}, {1, 3, 5, 0, 2, 4}},
  {"six equal values", {7.0, 7.0, 7.0, 7.0, 7.0, 7.0}, {0, 1, 2, 3, 4, 5}, {0, 1, 2, 3, 4, 5}},
  {"0 and -0 are equal", {0.0, -0.0, 1.0, -0.0, 0.0, -1.0}, {2, 0, 1, 3, 4, 5}, {5, 0, 1, 3, 4, 2}},
  {"infinite values stand at the ends", {0.0, INFINITY, -INFINITY, DBL_MAX, INFINITY, -DBL_MAX}, {1, 4, 3, 0, 5, 2}, {2, 5, 0, 3, 1, 4}},
  {"values that differ in the last bit", {1.0, 1.0 + DBL_EPSILON, 1.0 - DBL_EPSILON, 1.0, 0.0, 1.0 + DBL_EPSILON}, {1, 5, 0, 3, 2, 4}, {4, 2, 0, 3, 1, 5}},
};

/**
 * Check the known orders.
 *
 * @return int
 *   The number of failed checks.
 */
static int check_cases(void) {
  int failures = 0;
  for (size_t i = 0; i < sizeof(order_cases) / sizeof(order_cases[0]); i++) {
    const struct order_case *known = &order_cases[i];
    size_t from_largest[VALUE_COUNT];
    size_t from_smallest[VALUE_COUNT];
    enum stats_status largest_status = stats_order_from_largest(known->values, from_largest, VALUE_COUNT);
    enum stats_status smallest_status = stats_order_from_smallest(known->values, from_smallest, VALUE_COUNT);
    int largest_difference = memcmp(from_largest, known->from_largest, sizeof(from_largest));
    int smallest_difference = memcmp(from_smallest, known->from_smallest, sizeof(from_smallest));
    failures += unit_test_report("stats_order_from_largest()", largest_status == STATS_OK && largest_difference == 0, known->name);
    failures += unit_test_report("stats_order_from_smallest()", smallest_status == STATS_OK && smallest_difference == 0, known->name);
  }
  return failures;
}

/**
 * Tell whether a value has to stand in front of another one.
 *
 * @param double value
 *   The value.
 * @param double other
 *   The other one.
 * @param bool is_largest_first
 *   Whether the largest value comes first.
 *
 * @return bool
 *   true when it has; false when it hasn't, and when both are equal.
 */
static bool is_in_front(double value, double other, bool is_largest_first) {
  if (is_largest_first) {
    return value > other;
  }
  return value < other;
}

/**
 * Write an order in the simplest way: each place goes in front of all that come later. A place
 * moves only in front of a value that comes later, so equal values keep their order.
 *
 * @param const double *values
 *   The values.
 * @param bool is_largest_first
 *   Whether the largest value comes first.
 * @param size_t *order_out
 *   Receives the places.
 * @param size_t count
 *   The number of values.
 */
static void insert_places(const double *values, bool is_largest_first, size_t *order_out, size_t count) {
  for (size_t i = 0; i < count; i++) {
    size_t place = i;
    while (place > 0 && is_in_front(values[i], values[order_out[place - 1]], is_largest_first)) {
      order_out[place] = order_out[place - 1];
      place--;
    }
    order_out[place] = i;
  }
}

/**
 * Tell whether both functions give the order of the simplest way.
 *
 * @param const double *values
 *   The values.
 * @param size_t count
 *   The number of values, at most MOST_VALUES.
 *
 * @return bool
 *   true when they do; otherwise false.
 */
static bool are_both_right(const double *values, size_t count) {
  size_t order[MOST_VALUES];
  size_t expected[MOST_VALUES];
  insert_places(values, true, expected, count);
  enum stats_status largest_status = stats_order_from_largest(values, order, count);
  int largest_difference = memcmp(order, expected, count * sizeof(order[0]));
  insert_places(values, false, expected, count);
  enum stats_status smallest_status = stats_order_from_smallest(values, order, count);
  int smallest_difference = memcmp(order, expected, count * sizeof(order[0]));
  bool is_largest_right = (largest_status == STATS_OK && largest_difference == 0);
  return is_largest_right && smallest_status == STATS_OK && smallest_difference == 0;
}

/**
 * Compare with the simplest way for every number of values up to MOST_VALUES, with few and with
 * many different values.
 *
 * @param size_t kind_count
 *   How many different values there are.
 *
 * @return int
 *   0 when the check passed, otherwise 1.
 */
static int check_against_simple_way(size_t kind_count) {
  size_t mismatches = 0;
  for (size_t count = 1; count <= MOST_VALUES; count++) {
    double values[MOST_VALUES];
    for (size_t i = 0; i < count; i++) {
      values[i] = (double)((i * i * 31 + i * 17 + count) % kind_count);
    }
    bool is_right = are_both_right(values, count);
    mismatches += is_right ? 0 : 1;
  }
  char name[NAME_SIZE];
  snprintf(name, sizeof(name), "%zu different values come as in the simplest way (%zu mismatches)", kind_count, mismatches);
  return unit_test_report("the order of values", mismatches == 0, name);
}

/**
 * Either of the two functions.
 */
typedef enum stats_status (*order_function)(const double *values, size_t *order_out, size_t count);

/**
 * The length of a block for three values and their order, at each place around them.
 */
#define BLOCK_COUNT 9

/**
 * The place of the values in the block, and their number.
 */
#define VALUES_PLACE 3
#define SHARED_COUNT 3

/**
 * Check that an order is refused exactly when it shares a part with the values.
 *
 * @param order_function write_order
 *   The function.
 * @param const char *subject
 *   Its name.
 *
 * @return int
 *   0 when the check passed, otherwise 1.
 */
static int check_overlap(order_function write_order, const char *subject) {
  _Static_assert(sizeof(size_t) == sizeof(double), "the block needs a size_t as large as a double");
  static const double values[SHARED_COUNT] = {2.0, 3.0, 1.0};
  size_t wrong_count = 0;
  for (size_t start = 0; start + SHARED_COUNT <= BLOCK_COUNT; start++) {
    double block[BLOCK_COUNT] = {0.0};
    memcpy(&block[VALUES_PLACE], values, sizeof(values));
    void *order = &block[start];
    enum stats_status status = write_order(&block[VALUES_PLACE], order, SHARED_COUNT);
    bool is_apart = (start + SHARED_COUNT <= VALUES_PLACE || start >= VALUES_PLACE + SHARED_COUNT);
    bool are_same = unit_test_are_same_numbers(&block[VALUES_PLACE], values, SHARED_COUNT);
    bool is_right = (status == (is_apart ? STATS_OK : STATS_BAD_ARGUMENT) && are_same);
    wrong_count += is_right ? 0 : 1;
  }
  return unit_test_report(subject, wrong_count == 0, "an order is refused exactly when it overlaps the values");
}

/**
 * Check one call that is refused, and that it writes nothing.
 *
 * @param order_function write_order
 *   The function.
 * @param const double *values
 *   The values.
 * @param size_t count
 *   Their number.
 * @param enum stats_status expected
 *   The status.
 * @param const char *name
 *   What is refused.
 *
 * @return int
 *   0 when the check passed, otherwise 1.
 */
static int check_refused(order_function write_order, const double *values, size_t count, enum stats_status expected, const char *name) {
  size_t order[] = {UNTOUCHED, UNTOUCHED, UNTOUCHED};
  enum stats_status status = write_order(values, order, count);
  bool is_untouched = (order[0] == UNTOUCHED && order[1] == UNTOUCHED && order[2] == UNTOUCHED);
  return unit_test_report("the order of values", status == expected && is_untouched, name);
}

/**
 * Check the calls that are refused, and the one without a value, for one of the functions.
 *
 * @param order_function write_order
 *   The function.
 * @param const char *subject
 *   Its name.
 *
 * @return int
 *   The number of failed checks.
 */
static int check_refusals(order_function write_order, const char *subject) {
  static const double right[] = {1.0, 2.0, 3.0};
  static const double no_number[] = {1.0, 2.0, NAN};
  char name[NAME_SIZE];
  snprintf(name, sizeof(name), "%s refuses a value that is NaN", subject);
  int failures = check_refused(write_order, no_number, 3, STATS_NOT_FINITE, name);
  snprintf(name, sizeof(name), "%s refuses a call without the values", subject);
  failures += check_refused(write_order, NULL, 3, STATS_BAD_ARGUMENT, name);
  snprintf(name, sizeof(name), "%s refuses more values than a size_t has bytes for", subject);
  failures += check_refused(write_order, right, SIZE_MAX / 8 + 2, STATS_BAD_ARGUMENT, name);
  enum stats_status without_place = write_order(right, NULL, 3);
  enum stats_status without_values = write_order(NULL, NULL, 0);
  failures += unit_test_report(subject, without_place == STATS_BAD_ARGUMENT, "no place for the order is refused");
  return failures + unit_test_report(subject, without_values == STATS_OK, "no values are accepted, also without the arrays");
}

/** {@inheritdoc} */
int run_order_unit_tests(void) {
  int failures = check_cases();
  failures += check_against_simple_way(1);
  failures += check_against_simple_way(2);
  failures += check_against_simple_way(7);
  failures += check_against_simple_way(101);
  failures += check_against_simple_way(10007);
  failures += check_overlap(stats_order_from_largest, "stats_order_from_largest()");
  failures += check_overlap(stats_order_from_smallest, "stats_order_from_smallest()");
  failures += check_refusals(stats_order_from_largest, "stats_order_from_largest()");
  failures += check_refusals(stats_order_from_smallest, "stats_order_from_smallest()");
  return (failures == 0) ? EXIT_SUCCESS : EXIT_FAILURE;
}
