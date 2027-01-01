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

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <allocator_overlap.h>
#include <allocator_size.h>
#include <num.h>
#include "../include/stats.h"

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

/**
 * Tell whether every array that has something to read or to write is there, and whether the chances
 * can be written without a change of the probabilities.
 *
 * @param const double *probabilities
 *   The probabilities.
 * @param size_t event_count
 *   How many there are.
 * @param const double *chances
 *   The place for the chances.
 * @param size_t chance_count
 *   How many there are.
 *
 * @return bool
 *   true when both are so; otherwise false.
 */
static bool are_arrays_right(const double *probabilities, size_t event_count, const double *chances, size_t chance_count) {
  if (probabilities == NULL && event_count > 0) {
    return false;
  }
  if (chances == NULL) {
    return false;
  }
  const struct allocator_block blocks[] = {allocator_read_doubles(probabilities, event_count), allocator_written_doubles(chances, chance_count)};

  // Without an event, there is no other array that a list of too many chances could share a byte
  // with.
  return blocks[1].size != SIZE_MAX && allocator_are_apart(blocks, sizeof(blocks) / sizeof(blocks[0]));
}

/** {@inheritdoc} */
enum stats_status stats_poisson_binomial(const double *probabilities, size_t count, size_t largest_event_count, double *chances_out) {
  size_t chance_count = allocator_size_add(largest_event_count, 1);
  if (!are_arrays_right(probabilities, count, chances_out, chance_count)) {
    return STATS_BAD_ARGUMENT;
  }
  if (!num_are_probabilities(probabilities, count)) {
    return STATS_NO_PROBABILITY;
  }

  // Without an event, it is certain that none comes.
  num_clear(chances_out, chance_count);
  chances_out[0] = 1.0;
  for (size_t i = 0; i < count; i++) {
    size_t most_so_far = num_smaller_size(i + 1, largest_event_count);
    add_event(probabilities[i], chances_out, most_so_far);
  }
  return STATS_OK;
}
