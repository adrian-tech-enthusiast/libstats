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
 * Look at the two arrays: whether each one that has something to read or to write is there, and
 * whether the chances can be written without a change of the probabilities.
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
 * @return enum stats_status
 *   STATS_OK when all of it is so, or why it isn't.
 */
static enum stats_status check_arrays(const double *probabilities, size_t event_count, const double *chances, size_t chance_count) {
  if (probabilities == NULL && event_count > 0) {
    return STATS_BAD_ARGUMENT;
  }
  if (chances == NULL || chance_count == 0) {
    return STATS_BAD_ARGUMENT;
  }
  if (!allocator_is_possible(event_count, sizeof(*probabilities)) || !allocator_is_possible(chance_count, sizeof(*chances))) {
    return STATS_TOO_LARGE;
  }
  const struct allocator_block blocks[] = {allocator_read_doubles(probabilities, event_count), allocator_written_doubles(chances, chance_count)};
  return allocator_are_apart(blocks, sizeof(blocks) / sizeof(blocks[0])) ? STATS_OK : STATS_BAD_ARGUMENT;
}

/** {@inheritdoc} */
enum stats_status stats_poisson_binomial(const double *probabilities, size_t event_count, double *chances_out, size_t chance_count) {
  enum stats_status status = check_arrays(probabilities, event_count, chances_out, chance_count);
  if (status != STATS_OK) {
    return status;
  }
  if (!num_are_probabilities(probabilities, event_count)) {
    return STATS_NO_PROBABILITY;
  }

  // Without an event, it is certain that none comes.
  num_clear(chances_out, chance_count);
  chances_out[0] = 1.0;
  for (size_t i = 0; i < event_count; i++) {
    size_t most_so_far = num_smaller_size(i + 1, chance_count - 1);
    add_event(probabilities[i], chances_out, most_so_far);
  }
  return STATS_OK;
}
