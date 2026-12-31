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
 * @brief Adjust the p-values of several tests by Holm's procedure: of all of them, or of the
 * chosen ones.
 *
 * It needs no memory and doesn't sort: the place of a p-value in the sorted order is found
 * by counting those at or above it.
 */

#include <math.h>
#include <stdbool.h>
#include <stddef.h>
#include <allocator_overlap.h>
#include <allocator_size.h>
#include <num.h>
#include "../include/stats.h"

/**
 * The tests that are adjusted together, among all tests of the caller.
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
 * Tell whether every p-value of the family is from 0 to 1.
 *
 * @param const struct holm_family *family
 *   The family.
 *
 * @return bool
 *   true when all of them are; otherwise false.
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
 * Give Holm's term of a p-value w: w times the number of p-values at or above it.
 *
 * @param const struct holm_family *family
 *   The family, with w among its p-values.
 * @param double p_value
 *   The p-value w.
 *
 * @return double
 *   The term, at least 0.
 */
static double holm_term(const struct holm_family *family, double p_value) {
  size_t at_or_above = 0;
  for (size_t i = 0; i < family->count; i++) {
    if (is_in_family(family, i) && family->p_values[i] >= p_value) {
      at_or_above++;
    }
  }
  return (double)at_or_above * p_value;
}

/**
 * Write the term of every test of the family.
 *
 * @param const struct holm_family *family
 *   The family.
 * @param double *terms_out
 *   Receives the terms, each at the place of its test.
 */
static void write_holm_terms(const struct holm_family *family, double *terms_out) {
  for (size_t i = 0; i < family->count; i++) {
    if (is_in_family(family, i)) {
      terms_out[i] = holm_term(family, family->p_values[i]);
    }
  }
}

/**
 * Find the largest term of the p-values at or below one of them.
 *
 * @param const struct holm_family *family
 *   The family.
 * @param const double *terms
 *   The term of each of its tests, at least 0.
 * @param double p_value
 *   The largest p-value whose term counts.
 *
 * @return double
 *   The largest term.
 */
static double largest_term_up_to(const struct holm_family *family, const double *terms, double p_value) {
  double largest_term = 0.0;
  for (size_t i = 0; i < family->count; i++) {
    if (is_in_family(family, i) && family->p_values[i] <= p_value && terms[i] > largest_term) {
      largest_term = terms[i];
    }
  }
  return largest_term;
}

/**
 * Replace the term of every test of the family by its adjusted p-value.
 *
 * In the sorted step-down, that is the largest term up to the test's place, and at most
 * 1. Every p-value at or below its own is up to there, and equal ones have the same
 * term, so no sorting is needed. The order doesn't matter either, although the terms that are
 * read are replaced one by one: a replaced one is the largest of a part of the same terms. Or
 * it is 1 in place of a larger number, and both of them make 1 of every result that they are
 * in.
 *
 * @param const struct holm_family *family
 *   The family.
 * @param double *terms
 *   The terms, which become the adjusted p-values.
 */
static void adjust_holm_terms(const struct holm_family *family, double *terms) {
  for (size_t i = 0; i < family->count; i++) {
    if (is_in_family(family, i)) {
      double largest_term = largest_term_up_to(family, terms, family->p_values[i]);
      terms[i] = fmin(largest_term, 1.0);
    }
  }
}

/**
 * Tell whether the results can be written without a change of the family. Each of them needs
 * all of it.
 *
 * @param const struct holm_family *family
 *   The family.
 * @param const double *adjusted
 *   The place for the results.
 *
 * @return bool
 *   true when they can; otherwise false.
 */
static bool are_arrays_apart(const struct holm_family *family, const double *adjusted) {
  const struct allocator_block blocks[] = {
    allocator_read_doubles(family->p_values, family->count),
    {.start = family->is_chosen, .size = allocator_size_multiply(family->count, sizeof(bool)), .is_written = false},
    allocator_written_doubles(adjusted, family->count),
  };
  return allocator_are_apart(blocks, sizeof(blocks) / sizeof(blocks[0]));
}

/**
 * Adjust the p-values of a family.
 *
 * @param const struct holm_family *family
 *   The family.
 * @param double *adjusted_out
 *   Receives the adjusted p-values, each at the place of its test.
 *
 * @return enum stats_status
 *   STATS_OK, or why nothing is written.
 */
static enum stats_status adjust_family(const struct holm_family *family, double *adjusted_out) {
  if (family->count == 0) {
    return STATS_OK;
  }
  if (family->p_values == NULL || adjusted_out == NULL) {
    return STATS_BAD_ARGUMENT;
  }
  if (!are_arrays_apart(family, adjusted_out)) {
    return STATS_BAD_ARGUMENT;
  }
  if (!has_only_probabilities(family)) {
    return STATS_NO_PROBABILITY;
  }
  write_holm_terms(family, adjusted_out);
  adjust_holm_terms(family, adjusted_out);
  return STATS_OK;
}

/** {@inheritdoc} */
enum stats_status stats_holm_adjust(const double *p_values, double *adjusted_out, size_t count) {
  struct holm_family every_test = {.p_values = p_values, .is_chosen = NULL, .count = count};
  return adjust_family(&every_test, adjusted_out);
}

/** {@inheritdoc} */
enum stats_status stats_holm_adjust_chosen(const double *p_values, const bool *is_chosen, double *adjusted_out, size_t count) {
  // Inside this file, no choice means all tests. For the caller, it is a mistake.
  if (is_chosen == NULL && count > 0) {
    return STATS_BAD_ARGUMENT;
  }
  struct holm_family chosen_tests = {.p_values = p_values, .is_chosen = is_chosen, .count = count};
  return adjust_family(&chosen_tests, adjusted_out);
}
