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
#include <num_check.h>
#include "../include/stats_periodogram.h"

/**
 * How far two powers may be apart and still count as equal, as a part of the largest one. Below a
 * largest power of 1, it is the distance itself. A rhythm gives its frequency and each multiple of
 * it the same power, and only the rounding of the sums makes one of them larger.
 */
#define EQUAL_POWERS 1e-9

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
    double angle = -NUM_TWO_PI * (double)step / (double)periodogram->length;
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

/**
 * Tell whether a power equals the largest one, apart from the rounding.
 *
 * @param double power
 *   The power.
 * @param double largest
 *   The largest power, which is no smaller.
 *
 * @return bool
 *   true when it does.
 */
static bool equals_largest(double power, double largest) {
  double largest_distance = EQUAL_POWERS * fmax(1.0, largest);
  return largest - power <= largest_distance;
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

  // From the largest frequency down, so the last one that equals the largest power is the smallest.
  struct stats_cycle strongest = {.frequency = 0, .power = 0.0};
  for (size_t frequency = periodogram->length / 2; frequency > 0; frequency--) {
    double power = calculate_power(periodogram, frequency, places, event_count);
    strongest.power = fmax(strongest.power, power);
    if (equals_largest(power, strongest.power)) {
      strongest.frequency = frequency;
    }
  }
  *cycle_out = strongest;
  return STATS_OK;
}
