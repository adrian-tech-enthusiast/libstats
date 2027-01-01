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
 * @file periodogram.c
 * @brief The periodogram of a list of events (Schuster 1898).
 */

#include <math.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <allocator.h>
#include <allocator_size.h>
#include "../include/stats_periodogram.h"

/**
 * Two pi: one full turn.
 */
#define FULL_TURN 6.283185307179586

/**
 * One full turn in as many steps as the sequence has places. An event of the frequency m at the
 * place t stands at the step m * t.
 */
struct stats_periodogram {

  /**
   * The number of places and of steps, T.
   *
   * @var size_t length.
   */
  size_t length;

  /**
   * The cosine of each step.
   *
   * @var double *cosines.
   */
  double *cosines;

  /**
   * The sine of each step.
   *
   * @var double *sines.
   */
  double *sines;
};

/**
 * Write the cosine and the sine of each step.
 *
 * @param struct stats_periodogram *periodogram
 *   The periodogram, with its length and its arrays.
 */
static void write_turn(struct stats_periodogram *periodogram) {
  for (size_t step = 0; step < periodogram->length; step++) {
    // From left to right: dividing the step by T first gives other last bits.
    double angle = -FULL_TURN * (double)step / (double)periodogram->length;
    periodogram->cosines[step] = cos(angle);
    periodogram->sines[step] = sin(angle);
  }
}

/** {@inheritdoc} */
void stats_periodogram_destroy(struct stats_periodogram **periodogram) {
  if (periodogram == NULL || *periodogram == NULL) {
    return;
  }
  allocator_free((*periodogram)->cosines);
  allocator_free((*periodogram)->sines);
  allocator_free(*periodogram);
  *periodogram = NULL;
}

/**
 * Get the memory of a periodogram.
 *
 * @param size_t length
 *   The number of places.
 *
 * @return struct stats_periodogram*
 *   The periodogram, with its length and without its numbers. NULL when there is no memory.
 */
static struct stats_periodogram* allocate_periodogram(size_t length) {
  struct stats_periodogram *periodogram = allocator_allocate_zeroed(1, sizeof(*periodogram));
  if (periodogram == NULL) {
    return NULL;
  }
  periodogram->length = length;
  periodogram->cosines = allocator_allocate(length, sizeof(*periodogram->cosines));
  periodogram->sines = allocator_allocate(length, sizeof(*periodogram->sines));
  if (periodogram->cosines == NULL || periodogram->sines == NULL) {
    stats_periodogram_destroy(&periodogram);
    return NULL;
  }
  return periodogram;
}

/** {@inheritdoc} */
enum stats_status stats_periodogram_create(size_t length, struct stats_periodogram **periodogram_out) {
  if (periodogram_out == NULL) {
    return STATS_BAD_ARGUMENT;
  }
  *periodogram_out = NULL;
  if (length < 2) {
    return STATS_BAD_ARGUMENT;
  }

  // A frequency times a place has to fit in a size_t.
  if (allocator_size_multiply(length, length) == SIZE_MAX) {
    return STATS_TOO_LARGE;
  }
  struct stats_periodogram *periodogram = allocate_periodogram(length);
  if (periodogram == NULL) {
    return STATS_NO_MEMORY;
  }
  write_turn(periodogram);
  *periodogram_out = periodogram;
  return STATS_OK;
}

/**
 * Tell whether the sequence has each of the places.
 *
 * @param const struct stats_periodogram *periodogram
 *   The periodogram, or NULL.
 * @param const size_t *places
 *   The places, or NULL.
 * @param size_t event_count
 *   How many there are.
 *
 * @return bool
 *   true when it has; false when it hasn't, and when a pointer is NULL.
 */
static bool has_places(const struct stats_periodogram *periodogram, const size_t *places, size_t event_count) {
  if (periodogram == NULL || (places == NULL && event_count > 0)) {
    return false;
  }
  for (size_t i = 0; i < event_count; i++) {
    if (places[i] >= periodogram->length) {
      return false;
    }
  }
  return true;
}

/**
 * Calculate the power of one frequency.
 *
 * @param const struct stats_periodogram *periodogram
 *   The periodogram.
 * @param size_t frequency
 *   The frequency, at most half of the length.
 * @param const size_t *places
 *   The places of the events, which the sequence has.
 * @param size_t event_count
 *   How many there are.
 *
 * @return double
 *   The power.
 */
static double calculate_power(const struct stats_periodogram *periodogram, size_t frequency, const size_t *places, size_t event_count) {
  double real_sum = 0.0;
  double imaginary_sum = 0.0;
  for (size_t i = 0; i < event_count; i++) {
    // Whole turns change nothing, so the step is the rest.
    size_t step = (frequency * places[i]) % periodogram->length;
    real_sum += periodogram->cosines[step];
    imaginary_sum += periodogram->sines[step];
  }
  double squared_length = real_sum * real_sum + imaginary_sum * imaginary_sum;
  return squared_length / (double)periodogram->length;
}

/** {@inheritdoc} */
enum stats_status stats_periodogram_find_power(const struct stats_periodogram *periodogram, size_t frequency, const size_t *places, size_t event_count, double *power_out) {
  if (power_out == NULL) {
    return STATS_BAD_ARGUMENT;
  }
  *power_out = (double)NAN;
  if (!has_places(periodogram, places, event_count)) {
    return STATS_BAD_ARGUMENT;
  }
  if (frequency == 0 || frequency > periodogram->length / 2) {
    return STATS_BAD_ARGUMENT;
  }
  *power_out = calculate_power(periodogram, frequency, places, event_count);
  return STATS_OK;
}

/** {@inheritdoc} */
enum stats_status stats_periodogram_find_strongest(const struct stats_periodogram *periodogram, const size_t *places, size_t event_count, struct stats_cycle *cycle_out) {
  if (cycle_out == NULL) {
    return STATS_BAD_ARGUMENT;
  }
  *cycle_out = (struct stats_cycle){.frequency = 0, .power = (double)NAN};
  if (!has_places(periodogram, places, event_count)) {
    return STATS_BAD_ARGUMENT;
  }
  struct stats_cycle strongest = {.frequency = 1, .power = calculate_power(periodogram, 1, places, event_count)};
  size_t frequency_count = periodogram->length / 2;
  for (size_t frequency = 2; frequency <= frequency_count; frequency++) {
    double power = calculate_power(periodogram, frequency, places, event_count);
    if (power > strongest.power) {
      strongest = (struct stats_cycle){.frequency = frequency, .power = power};
    }
  }
  *cycle_out = strongest;
  return STATS_OK;
}
