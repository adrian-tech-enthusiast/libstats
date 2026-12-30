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
 * @file poisson_binomial.c
 * @brief Give the chances of how many events come, when each one has a probability of its own.
 */

#include <stddef.h>
#include <stdint.h>
#include <allocator.h>
#include <allocator_size.h>
#include <num.h>
#include "../include/stats.h"

/**
 * Tell whether the chances can be written without a change of the probabilities.
 *
 * @param const double *probabilities
 *   The probabilities. NULL shares nothing.
 * @param size_t count
 *   The number of probabilities.
 * @param const double *chances
 *   The place for the chances.
 * @param size_t largest_event_count
 *   The last place that is written, which is one less than their number.
 *
 * @return int
 *   1 when they can. 0 when the two arrays overlap, or when the bytes of one of them don't fit
 *   in a size_t.
 */
static int arrays_are_apart(const double *probabilities, size_t count, const double *chances, size_t largest_event_count) {
  size_t probabilities_size = allocator_size_multiply(count, sizeof(*probabilities));
  size_t chance_count = allocator_size_add(largest_event_count, 1);
  size_t chances_size = allocator_size_multiply(chance_count, sizeof(*chances));

  // SIZE_MAX says that a size doesn't fit. A block of so many bytes overlaps every other one, so
  // it is refused below. Only without events there is no other one.
  if (chances_size == SIZE_MAX) {
    return 0;
  }
  return !allocator_blocks_overlap(probabilities, probabilities_size, chances, chances_size);
}

/**
 * Add one event to the chances. Afterwards, n events came in two ways: n of the others and not
 * this one, or n - 1 of the others and this one.
 *
 * @param double probability
 *   The event's probability.
 * @param double *chances
 *   The chance of each number of events, from 0.
 * @param size_t largest_event_count
 *   The last place that can change.
 */
static void add_event(double probability, double *chances, size_t largest_event_count) {
  double missing_probability = 1.0 - probability;

  // Each place reads the one before it, so the last one comes first.
  for (size_t n = largest_event_count; n > 0; n--) {
    chances[n] = (chances[n] * missing_probability) + (chances[n - 1] * probability);
  }
  chances[0] *= missing_probability;
}

/** {@inheritdoc} */
int stats_poisson_binomial(const double *probabilities, size_t count, size_t largest_event_count, double *chances_out) {
  if ((probabilities == NULL && count > 0) || chances_out == NULL) {
    return 1;
  }
  if (!arrays_are_apart(probabilities, count, chances_out, largest_event_count) || !num_are_probabilities(probabilities, count)) {
    return 1;
  }

  // Without an event, it is certain that none comes.
  num_fill(0.0, chances_out, largest_event_count + 1);
  chances_out[0] = 1.0;
  for (size_t i = 0; i < count; i++) {
    size_t most_so_far = num_smaller_size(i + 1, largest_event_count);
    add_event(probabilities[i], chances_out, most_so_far);
  }
  return 0;
}
