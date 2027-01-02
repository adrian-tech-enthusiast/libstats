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
 * @file combinations.c
 * @brief Count the ways to choose some of the items, exactly or not at all, and go through
 * them.
 */

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <allocator_size.h>
#include <num.h>
#include "../include/stats.h"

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
  size_t shared_divisor = num_greatest_common_divisor(value, denominator);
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

/**
 * Give C(n, k) step by step: C(n - k + 1, 1), C(n - k + 2, 2) and so on.
 *
 * @param size_t item_count
 *   The number of items, n.
 * @param size_t step_count
 *   The smaller one of k and n - k: each step at least doubles the result then.
 *
 * @return size_t
 *   The number, or 0 when it doesn't fit in a size_t.
 */
static size_t count_combinations(size_t item_count, size_t step_count) {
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

/** {@inheritdoc} */
enum stats_status stats_combinations(size_t item_count, size_t chosen_count, size_t *combinations_out) {
  if (combinations_out == NULL) {
    return STATS_BAD_ARGUMENT;
  }
  *combinations_out = 0;
  if (item_count > PTRDIFF_MAX) {
    return STATS_TOO_LARGE;
  }
  if (chosen_count > item_count) {
    return STATS_OK;
  }

  // C(n, k) and C(n, n - k) are the same number, and the smaller one of k and n - k takes fewer
  // steps.
  size_t left_count = item_count - chosen_count;
  size_t step_count = num_smaller_size(chosen_count, left_count);
  *combinations_out = count_combinations(item_count, step_count);
  return (*combinations_out > 0) ? STATS_OK : STATS_TOO_LARGE;
}

/**
 * Tell whether an array holds a combination.
 *
 * @param const size_t *combination
 *   The array.
 * @param size_t chosen_count
 *   How many numbers it has, at least 1.
 * @param size_t largest
 *   The largest number that a combination may have.
 *
 * @return bool
 *   true when each number is above the one before it, and none is above the largest; otherwise
 *   false, also for more numbers than an array can have.
 */
static bool holds_combination(const size_t *combination, size_t chosen_count, size_t largest) {
  if (!allocator_is_possible(chosen_count, sizeof(*combination))) {
    return false;
  }
  for (size_t i = 1; i < chosen_count; i++) {
    if (combination[i] <= combination[i - 1]) {
      return false;
    }
  }
  return combination[chosen_count - 1] <= largest;
}

/**
 * Give the largest number that a place of a combination can have: each place behind it needs
 * a larger one.
 *
 * @param size_t place
 *   The place, below chosen_count.
 * @param size_t chosen_count
 *   How many numbers the combination has.
 * @param size_t largest
 *   The largest number that a combination may have, at least chosen_count - 1.
 *
 * @return size_t
 *   The number.
 */
static size_t largest_at(size_t place, size_t chosen_count, size_t largest) {
  size_t places_behind = chosen_count - 1 - place;
  return largest - places_behind;
}

/**
 * Find the last number of a combination that can still grow. Behind it, every number is the
 * largest one for its place.
 *
 * @param const size_t *combination
 *   The combination, whose first number can grow.
 * @param size_t chosen_count
 *   How many numbers it has.
 * @param size_t largest
 *   The largest number that a combination may have.
 *
 * @return size_t
 *   The place of the number.
 */
static size_t find_growing_place(const size_t *combination, size_t chosen_count, size_t largest) {
  size_t place = chosen_count - 1;
  while (combination[place] == largest_at(place, chosen_count, largest)) {
    place--;
  }
  return place;
}

/** {@inheritdoc} */
enum stats_step stats_next_combination(size_t *combination, size_t chosen_count, size_t largest) {
  if (chosen_count == 0) {
    return STATS_STEP_END;
  }
  if (combination == NULL || largest > PTRDIFF_MAX || !holds_combination(combination, chosen_count, largest)) {
    return STATS_STEP_REFUSED;
  }

  // When the first number can't grow, no other one can.
  if (combination[0] == largest_at(0, chosen_count, largest)) {
    return STATS_STEP_END;
  }

  // The number takes one step, and those behind it follow it without a gap.
  size_t place = find_growing_place(combination, chosen_count, largest);
  size_t grown = combination[place] + 1;
  for (size_t i = place; i < chosen_count; i++) {
    combination[i] = grown + (i - place);
  }
  return STATS_STEP_TAKEN;
}
