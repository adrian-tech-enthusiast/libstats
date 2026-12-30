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

#include <limits.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <allocator.h>
#include <allocator_size.h>
#include <num.h>
#include "../include/stats.h"

/**
 * The choice of the tests is an array of int. A compiler with another int stops here with
 * the message.
 */
_Static_assert(INT_MAX == 2147483647, "libstats needs an int of 32 bits: it is tested with no other");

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
   * For each test, whether it belongs to the family; 0 is no. NULL when all of them do.
   *
   * @var const int *is_chosen.
   */
  const int *is_chosen;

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
 * @return int
 *   1 when it does, otherwise 0.
 */
static int is_in_family(const struct holm_family *family, size_t test) {
  return family->is_chosen == NULL || family->is_chosen[test] != 0;
}

/**
 * Tell whether every p-value of the family is from 0 to 1.
 *
 * @param const struct holm_family *family
 *   The family.
 *
 * @return int
 *   1 when all of them are, otherwise 0.
 */
static int holds_probabilities(const struct holm_family *family) {
  for (size_t i = 0; i < family->count; i++) {
    if (is_in_family(family, i) && !num_is_probability(family->p_values[i])) {
      return 0;
    }
  }
  return 1;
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
 * @return int
 *   1 when they can. 0 when the place overlaps one of the inputs, or when the bytes of an
 *   array don't fit in a size_t.
 */
static int arrays_are_apart(const struct holm_family *family, const double *adjusted) {
  size_t size = allocator_size_multiply(family->count, sizeof(*adjusted));
  size_t choice_size = allocator_size_multiply(family->count, sizeof(*family->is_chosen));

  // SIZE_MAX says that a size doesn't fit. No array is that large. An int is smaller than a
  // double, so the choice fits whenever the p-values do.
  if (size == SIZE_MAX) {
    return 0;
  }

  // Without a choice there is no such array, and NULL shares nothing.
  if (allocator_blocks_overlap(family->is_chosen, choice_size, adjusted, size)) {
    return 0;
  }
  return !allocator_blocks_overlap(family->p_values, size, adjusted, size);
}

/**
 * Adjust the p-values of a family, or refuse them.
 *
 * @param const struct holm_family *family
 *   The family. Without a test, its arrays may be NULL.
 * @param double *adjusted_out
 *   Receives the adjusted p-values, each at the place of its test.
 *
 * @return int
 *   The status of stats_holm_adjust() and stats_holm_adjust_chosen().
 */
static int adjust_family(const struct holm_family *family, double *adjusted_out) {
  if (family->count == 0) {
    return 0;
  }
  if (family->p_values == NULL || adjusted_out == NULL) {
    return 1;
  }

  if (!arrays_are_apart(family, adjusted_out) || !holds_probabilities(family)) {
    return 1;
  }
  write_holm_terms(family, adjusted_out);
  adjust_holm_terms(family, adjusted_out);
  return 0;
}

/** {@inheritdoc} */
int stats_holm_adjust(const double *p_values, size_t count, double *adjusted_out) {
  struct holm_family every_test = {.p_values = p_values, .is_chosen = NULL, .count = count};
  return adjust_family(&every_test, adjusted_out);
}

/** {@inheritdoc} */
int stats_holm_adjust_chosen(const double *p_values, const int *is_chosen, size_t count, double *adjusted_out) {
  // Inside this file, no choice means all tests. For the caller, it is a mistake.
  if (is_chosen == NULL && count > 0) {
    return 1;
  }
  struct holm_family chosen_tests = {.p_values = p_values, .is_chosen = is_chosen, .count = count};
  return adjust_family(&chosen_tests, adjusted_out);
}
