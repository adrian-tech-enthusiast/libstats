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
 * @file holm.c
 * @brief Adjust the p-values of several tests for their number, with Holm's procedure.
 *
 * The places of the tests are sorted by their p-values. Then one pass is enough.
 */

#include <math.h>
#include <stdbool.h>
#include <stddef.h>
#include <allocator_overlap.h>
#include <allocator_size.h>
#include <num.h>
#include "../include/stats.h"
#include "order.h"

/**
 * The tests that are adjusted together.
 */
struct holm_family {

  /**
   * The p-value of every test, also of those outside the family.
   *
   * @var const double *p_values.
   */
  const double *p_values;

  /**
   * For each test, whether it belongs to the family. NULL when all of them do.
   *
   * @var const bool *is_chosen.
   */
  const bool *is_chosen;

  /**
   * The number of all tests.
   *
   * @var size_t count.
   */
  size_t count;
};

/**
 * Tell whether a test belongs to the family.
 *
 * @param const struct holm_family *family
 *   The family.
 * @param size_t test
 *   The place of the test.
 *
 * @return bool
 *   true when it does; otherwise false.
 */
static bool is_in_family(const struct holm_family *family, size_t test) {
  return family->is_chosen == NULL || family->is_chosen[test];
}

/**
 * Tell whether each p-value of the family is one.
 *
 * @param const struct holm_family *family
 *   The family.
 *
 * @return bool
 *   true when each one is from 0 to 1; otherwise false.
 */
static bool has_only_probabilities(const struct holm_family *family) {
  for (size_t i = 0; i < family->count; i++) {
    if (is_in_family(family, i) && !num_is_probability(family->p_values[i])) {
      return false;
    }
  }
  return true;
}

/**
 * Look at the arrays of a family: whether they are there, and whether the results can be written
 * without a change of what is read.
 *
 * @param const struct holm_family *family
 *   The family, of at least one test.
 * @param const double *adjusted
 *   The place for the adjusted p-values.
 * @param const size_t *order
 *   The place for the order.
 *
 * @return enum stats_status
 *   STATS_OK when all of it is so, or why it isn't.
 */
static enum stats_status check_arrays(const struct holm_family *family, const double *adjusted, const size_t *order) {
  if (family->p_values == NULL || adjusted == NULL || order == NULL) {
    return STATS_BAD_ARGUMENT;
  }

  // No array of a family has larger items.
  if (!allocator_is_possible(family->count, sizeof(*adjusted))) {
    return STATS_TOO_LARGE;
  }
  const struct allocator_block blocks[] = {
    allocator_read_doubles(family->p_values, family->count),
    allocator_read_items(family->is_chosen, family->count, sizeof(*family->is_chosen)),
    allocator_written_doubles(adjusted, family->count),
    allocator_written_items(order, family->count, sizeof(*order)),
  };
  return allocator_are_apart(blocks, sizeof(blocks) / sizeof(blocks[0])) ? STATS_OK : STATS_BAD_ARGUMENT;
}

/**
 * Write the places of the family's tests, as they stand.
 *
 * @param const struct holm_family *family
 *   The family.
 * @param size_t *places_out
 *   Receives the places.
 *
 * @return size_t
 *   How many there are.
 */
static size_t list_family(const struct holm_family *family, size_t *places_out) {
  size_t test_count = 0;
  for (size_t i = 0; i < family->count; i++) {
    if (is_in_family(family, i)) {
      places_out[test_count] = i;
      test_count++;
    }
  }
  return test_count;
}

/**
 * Write the adjusted p-values, from the smallest p-value to the largest one.
 *
 * @param const double *p_values
 *   The p-values.
 * @param const size_t *order
 *   The places of the family's tests, sorted.
 * @param size_t test_count
 *   How many there are.
 * @param double *adjusted_out
 *   Receives the adjusted p-values.
 */
static void adjust_in_order(const double *p_values, const size_t *order, size_t test_count, double *adjusted_out) {
  double largest_term = 0.0;
  for (size_t i = 0; i < test_count; i++) {
    double p_value = p_values[order[i]];

    // Of equal p-values, the first one has the largest term. So the others change nothing.
    double term = (double)(test_count - i) * p_value;
    largest_term = (term > largest_term) ? term : largest_term;
    adjusted_out[order[i]] = fmin(largest_term, 1.0);
  }
}

/**
 * Adjust the p-values of a family.
 *
 * @param const struct holm_family *family
 *   The family.
 * @param double *adjusted_out
 *   Receives the adjusted p-values.
 * @param size_t *order_out
 *   Receives the places of the tests, sorted.
 *
 * @return enum stats_status
 *   STATS_OK, or why nothing is written.
 */
static enum stats_status adjust_family(const struct holm_family *family, double *adjusted_out, size_t *order_out) {
  if (family->count == 0) {
    return STATS_OK;
  }
  enum stats_status status = check_arrays(family, adjusted_out, order_out);
  if (status != STATS_OK) {
    return status;
  }
  if (!has_only_probabilities(family)) {
    return STATS_NO_PROBABILITY;
  }
  size_t test_count = list_family(family, order_out);
  stats_internal_sort_places(family->p_values, SMALLEST_FIRST, order_out, test_count);
  adjust_in_order(family->p_values, order_out, test_count, adjusted_out);
  return STATS_OK;
}

/** {@inheritdoc} */
enum stats_status stats_holm_adjust(const double *p_values, double *adjusted_out, size_t *order_out, size_t count) {
  struct holm_family every_test = {.p_values = p_values, .is_chosen = NULL, .count = count};
  return adjust_family(&every_test, adjusted_out, order_out);
}

/** {@inheritdoc} */
enum stats_status stats_holm_adjust_chosen(const double *p_values, const bool *is_chosen, double *adjusted_out, size_t *order_out, size_t count) {
  // Inside this file, no choice means all tests. For the caller, it is a mistake.
  if (is_chosen == NULL && count > 0) {
    return STATS_BAD_ARGUMENT;
  }
  struct holm_family chosen_tests = {.p_values = p_values, .is_chosen = is_chosen, .count = count};
  return adjust_family(&chosen_tests, adjusted_out, order_out);
}
