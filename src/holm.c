/**
 * @file holm.c
 * @brief Adjust the p-values of several tests by Holm's procedure.
 *
 * It needs no memory and doesn't sort: the place of a p-value in the sorted order is found
 * by counting those below it.
 */

#include <math.h>
#include <stddef.h>
#include <allocator.h>
#include <num.h>
#include "../include/stats.h"

/**
 * Count the p-values strictly below a limit.
 *
 * @param const double *p_values
 *   The p-values.
 * @param size_t count
 *   The number of p-values.
 * @param double limit
 *   The limit.
 *
 * @return size_t
 *   The number of p-values below the limit.
 */
static size_t count_p_values_below(const double *p_values, size_t count, double limit) {
  size_t below = 0;
  for (size_t i = 0; i < count; i++) {
    if (p_values[i] < limit) {
      below++;
    }
  }
  return below;
}

/**
 * Give Holm's term of a p-value w: w times the number of p-values at or above it.
 *
 * @param const double *p_values
 *   The p-values of every test, w among them.
 * @param size_t count
 *   The number of tests.
 * @param double p_value
 *   The p-value w.
 *
 * @return double
 *   The term, at least 0.
 */
static double holm_term(const double *p_values, size_t count, double p_value) {
  size_t below = count_p_values_below(p_values, count, p_value);
  size_t at_or_above = count - below;
  return (double)at_or_above * p_value;
}

/**
 * Write the term of every test.
 *
 * @param const double *p_values
 *   The p-values.
 * @param size_t count
 *   The number of tests.
 * @param double *terms_out
 *   Receives the terms, in the order of the p-values.
 */
static void write_holm_terms(const double *p_values, size_t count, double *terms_out) {
  for (size_t i = 0; i < count; i++) {
    terms_out[i] = holm_term(p_values, count, p_values[i]);
  }
}

/**
 * Find the largest term of the p-values at or below one of them.
 *
 * @param const double *p_values
 *   The p-values of every test.
 * @param const double *terms
 *   The term of each one, at least 0.
 * @param size_t count
 *   The number of tests.
 * @param double p_value
 *   The largest p-value whose term counts.
 *
 * @return double
 *   The largest term.
 */
static double largest_term_up_to(const double *p_values, const double *terms, size_t count, double p_value) {
  double largest_term = 0.0;
  for (size_t i = 0; i < count; i++) {
    if (p_values[i] <= p_value && terms[i] > largest_term) {
      largest_term = terms[i];
    }
  }
  return largest_term;
}

/**
 * Replace the term of every test by its adjusted p-value.
 *
 * In the sorted step-down, that is the largest term up to the test's place, and at most
 * 1. Every p-value at or below its own is up to there, and equal ones have the same
 * term, so no sorting is needed. The order doesn't matter either: a term that is replaced
 * already is the largest of a part of the same terms.
 *
 * @param const double *p_values
 *   The p-values.
 * @param double *terms
 *   The terms, which become the adjusted p-values.
 * @param size_t count
 *   The number of tests.
 */
static void adjust_holm_terms(const double *p_values, double *terms, size_t count) {
  for (size_t i = 0; i < count; i++) {
    double largest_term = largest_term_up_to(p_values, terms, count, p_values[i]);
    terms[i] = fmin(largest_term, 1.0);
  }
}

/** {@inheritdoc} */
int stats_holm_adjust(const double *p_values, size_t count, double *adjusted_out) {
  if (count == 0) {
    return 0;
  }
  if (p_values == NULL || adjusted_out == NULL) {
    return 1;
  }

  // Each result needs all p-values, so none of them may be written over.
  size_t size = count * sizeof(double);
  if (allocator_blocks_overlap(p_values, size, adjusted_out, size)) {
    return 1;
  }
  if (!num_are_probabilities(p_values, count)) {
    return 1;
  }
  write_holm_terms(p_values, count, adjusted_out);
  adjust_holm_terms(p_values, adjusted_out, count);
  return 0;
}
