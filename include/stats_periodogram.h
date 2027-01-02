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
 * @file stats_periodogram.h
 * @brief The periodogram of a list of events: it finds a cycle in them.
 *
 * The events stand at places of a sequence, such as the days of a year on which it rained. The
 * question is whether they come back in a regular rhythm, and in which one.
 *
 * Formula: with T places, and an event at each of the places t_1, t_2, ..., the power of the
 * frequency m is
 *
 *   |sum_j exp(-i * 2 * pi * m * t_j / T)|^2 / T
 *
 * - A frequency is a number of cycles in the whole sequence, from 1 to T / 2. So a cycle of the
 *   frequency m is T / m places long.
 * - Events at random have about the same power at each frequency: s * (1 - s), when a share s of
 *   the places has one. An event at every place has the power 0.
 * - A rhythm gives its frequency, and often also a multiple of it, a power that is far above that.
 *
 * Whether the largest power is too large for chance is a question for simulations: ask the
 * periodogram for many lists of random events too, and take stats_monte_carlo_p_value() of stats.h.
 *
 * What the calculation needs again and again is made once, for all lists of one length. It doesn't
 * change afterwards, so several threads can use the same periodogram.
 *
 * @see https://doi.org/10.1029/TM003i001p00013
 *   Schuster, A. (1898). On the investigation of hidden periodicities with application to a
 *   supposed 26 day period of meteorological phenomena. Terrestrial Magnetism, 3 (1), 13-41.
 */

#ifndef STATS_PERIODOGRAM_H
#define STATS_PERIODOGRAM_H

#include <stddef.h>
#include "stats_status_codes.h"

/**
 * What the lists of one length need.
 */
struct stats_periodogram;

/**
 * A frequency and its power.
 */
struct stats_cycle {

  /**
   * How many cycles the whole sequence has.
   *
   * @var size_t frequency.
   */
  size_t frequency;

  /**
   * The power, from 0 up.
   *
   * @var double power.
   */
  double power;
};

/**
 * Make a periodogram for sequences of one length.
 *
 * @param size_t length
 *   The number of places, T; at least 2, because a shorter sequence has no cycle.
 * @param struct stats_periodogram **periodogram_out
 *   Receives the periodogram, or NULL when there is none. Give it back with
 *   stats_periodogram_destroy().
 *
 * @return enum stats_status
 *   STATS_OK, or why there is none. STATS_BAD_ARGUMENT for a length below 2, and without a place
 *   for the periodogram. STATS_TOO_LARGE for a length whose square doesn't fit in a size_t.
 *   STATS_NO_MEMORY without the memory for 2 * T numbers.
 */
enum stats_status stats_periodogram_create(size_t length, struct stats_periodogram **periodogram_out);

/**
 * Give the memory of a periodogram back, and set the pointer of the caller to NULL.
 *
 * @param struct stats_periodogram **periodogram
 *   The address of the pointer to the periodogram. NULL is allowed, and so is a pointer that is
 *   NULL: nothing happens then.
 */
void stats_periodogram_destroy(struct stats_periodogram **periodogram);

/**
 * Give the power of one frequency.
 *
 * @param const struct stats_periodogram *periodogram
 *   The periodogram.
 * @param size_t frequency
 *   The frequency, m: from 1 to T / 2, rounded down.
 * @param const size_t *places
 *   The places of the events, each from 0 to T - 1, in any order. Two events at one place count
 *   twice.
 * @param size_t event_count
 *   The number of events. With 0, the power is 0, and the array may be NULL.
 * @param double *power_out
 *   Receives the power, from 0 up.
 *
 * @return enum stats_status
 *   STATS_OK, or why there is no power; it is NaN then. STATS_BAD_ARGUMENT for a NULL pointer, for
 *   a frequency outside its range, and for a place that the sequence doesn't have. STATS_TOO_LARGE
 *   for more events than an array can have, such as a number that went below 0.
 */
enum stats_status stats_periodogram_find_power(const struct stats_periodogram *periodogram, size_t frequency, const size_t *places, size_t event_count, double *power_out);

/**
 * Find the frequency with the largest power.
 *
 * The time grows with the number of events times the number of frequencies.
 *
 * @param const struct stats_periodogram *periodogram
 *   The periodogram.
 * @param const size_t *places
 *   The places of the events, each from 0 to T - 1, in any order.
 * @param size_t event_count
 *   The number of events. With 0, each power is 0, and the array may be NULL.
 * @param struct stats_cycle *cycle_out
 *   Receives the largest power, and the smallest frequency that has it. Two powers are equal here
 *   when they differ by no more than 1e-9 * max(1, largest power): a rhythm gives its frequency and
 *   each multiple of it the same power, apart from the rounding. It is written last, so the
 *   frequency may stand where a place did.
 *
 * @return enum stats_status
 *   STATS_OK, or why there is none: what stats_periodogram_find_power() refuses. The frequency is 0
 *   then, and its power NaN.
 */
enum stats_status stats_periodogram_find_strongest(const struct stats_periodogram *periodogram, const size_t *places, size_t event_count, struct stats_cycle *cycle_out);

#endif // STATS_PERIODOGRAM_H
