/**
 * @file combinations.c
 * @brief Count the ways to choose some of the items, exactly or not at all.
 */

#include <stddef.h>
#include <stdint.h>
#include "../include/stats.h"

/**
 * Find the greatest common divisor of two numbers with Euclid's algorithm.
 *
 * @param size_t first
 *   The one number.
 * @param size_t second
 *   The other number.
 *
 * @return size_t
 *   The greatest common divisor; the other number when one of them is 0.
 */
static size_t greatest_common_divisor(size_t first, size_t second) {
  size_t divisor = first;
  size_t rest = second;
  while (rest != 0) {
    size_t next_rest = divisor % rest;
    divisor = rest;
    rest = next_rest;
  }
  return divisor;
}

/**
 * Give the smaller one of two numbers.
 *
 * @param size_t first
 *   The one number.
 * @param size_t second
 *   The other number.
 *
 * @return size_t
 *   The smaller one.
 */
static size_t smaller_size(size_t first, size_t second) {
  return (first < second) ? first : second;
}

/**
 * Multiply a number by a fraction, when the result is a whole number.
 *
 * The number and the fraction are reduced first. So the product that is formed is the
 * result itself, and never the larger value * numerator, which may not fit.
 *
 * @param size_t value
 *   The number, at least 1.
 * @param size_t numerator
 *   The fraction's numerator, at least 1.
 * @param size_t denominator
 *   The fraction's denominator, at least 1; it divides value * numerator.
 *
 * @return size_t
 *   value * numerator / denominator, which is at least 1. 0 when it doesn't fit in a
 *   size_t.
 */
static size_t multiply_by_fraction(size_t value, size_t numerator, size_t denominator) {
  size_t shared_divisor = greatest_common_divisor(value, denominator);
  size_t reduced_value = value / shared_divisor;
  size_t reduced_denominator = denominator / shared_divisor;

  // The result is a whole number, and the reduced value and denominator share no divisor. So
  // the denominator divides the numerator, and there is no rest.
  size_t reduced_numerator = numerator / reduced_denominator;
  if (reduced_value > (SIZE_MAX / reduced_numerator)) {
    return 0;
  }
  return reduced_value * reduced_numerator;
}

/** {@inheritdoc} */
size_t stats_combinations(size_t item_count, size_t chosen_count) {
  if (chosen_count > item_count) {
    return 0;
  }

  // C(n, k) and C(n, n - k) are the same number, and the smaller one of k and n - k
  // takes fewer steps: each step at least doubles the result then.
  size_t left_count = item_count - chosen_count;
  size_t step_count = smaller_size(chosen_count, left_count);
  size_t combinations = 1;
  for (size_t i = 1; i <= step_count; i++) {
    // C(m, i) = C(m - 1, i - 1) * m / i. The last m is n.
    size_t m = item_count - step_count + i;
    combinations = multiply_by_fraction(combinations, m, i);

    // It doesn't fit in a size_t, and the larger C(n, k) doesn't either.
    if (combinations == 0) {
      return 0;
    }
  }
  return combinations;
}
