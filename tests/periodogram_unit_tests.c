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
 * @file periodogram_unit_tests.c
 * @brief Unit tests for the search of a cycle in a list of events.
 */

#include <math.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <allocator_counter.h>
#include <test.h>
#include "../include/stats.h"
#include "../include/stats_periodogram.h"
#include "periodogram_unit_tests.h"

/**
 * The room for the name of a check.
 */
#define NAME_SIZE 256

/**
 * What a power holds before a call.
 */
#define UNTOUCHED (-77.0)

/**
 * The days of 52 weeks.
 */
#define DAY_COUNT 364

/**
 * How many weeks they are.
 */
#define WEEK_COUNT 52

/**
 * Check an event on each seventh day. All events stand at the same step of a turn, so nothing is
 * rounded, and the power is the square of their number, divided by the length.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_weeks(void) {
  size_t days[WEEK_COUNT];
  for (size_t week = 0; week < WEEK_COUNT; week++) {
    days[week] = 7 * week;
  }
  struct stats_periodogram *periodogram = NULL;
  enum stats_status status = stats_periodogram_create(DAY_COUNT, &periodogram);
  size_t failures = unit_test_report("stats_periodogram_create()", "a year of days is accepted", status == STATS_OK && periodogram != NULL);
  struct stats_cycle cycle = {.frequency = 0, .power = UNTOUCHED};
  enum stats_status cycle_status = stats_periodogram_find_strongest(periodogram, days, WEEK_COUNT, &cycle);
  double power = UNTOUCHED;
  enum stats_status power_status = stats_periodogram_find_power(periodogram, WEEK_COUNT, days, WEEK_COUNT, &power);
  double twice = UNTOUCHED;
  enum stats_status twice_status = stats_periodogram_find_power(periodogram, 2 * WEEK_COUNT, days, WEEK_COUNT, &twice);
  double expected = (double)(WEEK_COUNT * WEEK_COUNT) / DAY_COUNT;
  failures += unit_test_report("stats_periodogram_find_strongest()", "an event on each seventh day has 52 cycles in a year", cycle_status == STATS_OK && cycle.frequency == WEEK_COUNT);
  failures += unit_test_value("the power of the 52 cycles", cycle.power, expected);
  failures += unit_test_report("stats_periodogram_find_power()", "one frequency has the power that the search finds", power_status == STATS_OK && power == cycle.power);
  failures += unit_test_report("stats_periodogram_find_power()", "twice the frequency has the same power, and the smaller one is found", twice_status == STATS_OK && twice == power);
  stats_periodogram_destroy(&periodogram);
  return failures;
}

/**
 * The length of a sequence that is compared with the formula, and the number of its events.
 */
#define PLACE_COUNT 97
#define EVENT_COUNT 23

/**
 * Calculate the power as the formula has it, with an angle for each event.
 *
 * @param size_t frequency
 *   The frequency.
 * @param const size_t *places
 *   The places of EVENT_COUNT events, in a sequence with PLACE_COUNT places.
 *
 * @return double
 *   The power.
 */
static double power_of_formula(size_t frequency, const size_t *places) {
  double turn = 2.0 * acos(-1.0);
  double real_sum = 0.0;
  double imaginary_sum = 0.0;
  for (size_t i = 0; i < EVENT_COUNT; i++) {
    double angle = -turn * (double)frequency * (double)places[i] / PLACE_COUNT;
    real_sum += cos(angle);
    imaginary_sum += sin(angle);
  }
  return (real_sum * real_sum + imaginary_sum * imaginary_sum) / PLACE_COUNT;
}

/**
 * Compare each frequency of an irregular sequence with the formula. Some of the events stand at
 * the same place.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_formula(void) {
  struct unit_test_tolerance tolerance = unit_test_within(1e-11);
  size_t places[EVENT_COUNT];
  for (size_t i = 0; i < EVENT_COUNT; i++) {
    places[i] = (i * i * 13 + i * 5 + 96) % PLACE_COUNT;
  }
  struct stats_periodogram *periodogram = NULL;
  enum stats_status status = stats_periodogram_create(PLACE_COUNT, &periodogram);
  struct stats_cycle expected = {.frequency = 0, .power = 0.0};
  size_t mismatches = (status == STATS_OK) ? 0 : 1;
  for (size_t frequency = 1; frequency <= PLACE_COUNT / 2; frequency++) {
    double power = UNTOUCHED;
    double formula = power_of_formula(frequency, places);
    enum stats_status power_status = stats_periodogram_find_power(periodogram, frequency, places, EVENT_COUNT, &power);
    bool is_close = unit_test_is_close(tolerance, power, formula);
    mismatches += (power_status == STATS_OK && is_close) ? 0 : 1;
    if (power > expected.power) {
      expected = (struct stats_cycle){.frequency = frequency, .power = power};
    }
  }
  struct stats_cycle strongest = {.frequency = 0, .power = UNTOUCHED};
  enum stats_status strongest_status = stats_periodogram_find_strongest(periodogram, places, EVENT_COUNT, &strongest);
  bool is_same = (strongest.frequency == expected.frequency && strongest.power == expected.power);
  char name[NAME_SIZE];
  snprintf(name, sizeof(name), "each frequency has the power of the formula (%zu mismatches)", mismatches);
  size_t failures = unit_test_report("stats_periodogram_find_power()", name, mismatches == 0);
  failures += unit_test_report("stats_periodogram_find_strongest()", "it finds the largest of these powers", strongest_status == STATS_OK && is_same);
  stats_periodogram_destroy(&periodogram);
  return failures;
}

/**
 * The longest rhythm that is checked, and the most events of one.
 */
#define LONGEST_RHYTHM 30
#define MOST_EVENTS 52

/**
 * How many regular sequences are checked: one for each place where a rhythm can begin, 2 + 3 + ...
 * + 30, with three numbers of events.
 */
#define REGULAR_COUNT 1392

/**
 * Find the largest power of a rhythm: that of its frequency, or of a multiple of it.
 *
 * @param const struct stats_periodogram *periodogram
 *   The periodogram.
 * @param const size_t *places
 *   The places of the events.
 * @param size_t event_count
 *   The number of events, which is the frequency of the rhythm too.
 * @param size_t last_frequency
 *   The largest frequency of the sequence.
 *
 * @return double
 *   The largest power.
 */
static double find_largest_power(const struct stats_periodogram *periodogram, const size_t *places, size_t event_count, size_t last_frequency) {
  double largest = 0.0;
  for (size_t frequency = event_count; frequency <= last_frequency; frequency += event_count) {
    double power = UNTOUCHED;
    enum stats_status status = stats_periodogram_find_power(periodogram, frequency, places, event_count, &power);
    largest = (status == STATS_OK) ? fmax(largest, power) : largest;
  }
  return largest;
}

/**
 * Look for the cycle of events that stand in the same distance from each other.
 *
 * @param size_t rhythm
 *   The distance from one event to the next, at most LONGEST_RHYTHM.
 * @param size_t event_count
 *   The number of events, at most MOST_EVENTS. The sequence ends with the last rhythm.
 * @param size_t first_place
 *   The place of the first event, below the rhythm.
 *
 * @return bool
 *   true when the sequence has as many cycles as events, and the power is the square of their
 *   number, divided by the length. To the last bit, it is the largest one of all multiples.
 */
static bool has_cycle_per_event(size_t rhythm, size_t event_count, size_t first_place) {
  struct unit_test_tolerance tolerance = unit_test_within(1e-11);
  size_t places[MOST_EVENTS];
  for (size_t i = 0; i < event_count; i++) {
    places[i] = first_place + (rhythm * i);
  }
  struct stats_periodogram *periodogram = NULL;
  enum stats_status status = stats_periodogram_create(rhythm * event_count, &periodogram);
  struct stats_cycle cycle = {.frequency = 0, .power = UNTOUCHED};
  enum stats_status cycle_status = stats_periodogram_find_strongest(periodogram, places, event_count, &cycle);
  double largest = find_largest_power(periodogram, places, event_count, rhythm * event_count / 2);
  stats_periodogram_destroy(&periodogram);
  double expected = (double)event_count / (double)rhythm;
  bool is_close = cycle.power == largest && unit_test_is_close(tolerance, cycle.power, expected);
  bool is_found = (status == STATS_OK && cycle_status == STATS_OK);
  return is_found && cycle.frequency == event_count && is_close;
}

/**
 * Check regular events with each rhythm from 2 to 30, from each first place. Each multiple of the
 * right frequency has the same power, and the rounding makes many of them larger.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_regular_events(void) {
  static const size_t event_counts[] = {12, 24, MOST_EVENTS};
  size_t sequence_count = 0;
  size_t right_count = 0;
  for (size_t rhythm = 2; rhythm <= LONGEST_RHYTHM; rhythm++) {
    for (size_t i = 0; i < sizeof(event_counts) / sizeof(event_counts[0]); i++) {
      for (size_t first_place = 0; first_place < rhythm; first_place++) {
        bool is_right = has_cycle_per_event(rhythm, event_counts[i], first_place);
        right_count += is_right ? 1 : 0;
        sequence_count++;
      }
    }
  }
  char name[NAME_SIZE];
  snprintf(name, sizeof(name), "regular events have one cycle per event, and no multiple of it (%zu of %zu)", right_count, sequence_count);
  return unit_test_report("stats_periodogram_find_strongest()", name, sequence_count == REGULAR_COUNT && right_count == REGULAR_COUNT);
}

/**
 * How many events stand at one place, for two powers that are close to each other.
 */
#define CROWD 20000

/**
 * Check the two sides of "equal". The same crowd stands at the places 0 and 5 of ten, so the
 * frequencies 2 and 4 would have the same power. One more event at the place 2 makes the one of 4
 * larger, by less than a ten-thousandth of it. And when each place has one event, no frequency has
 * a power: only rounding is left, and the answer is the smallest frequency.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_close_powers(void) {
  static size_t places[2 * CROWD + 1];
  for (size_t i = 0; i < CROWD; i++) {
    places[i] = 0;
    places[CROWD + i] = 5;
  }
  places[2 * CROWD] = 2;
  struct stats_periodogram *periodogram = NULL;
  enum stats_status status = stats_periodogram_create(10, &periodogram);
  double of_two = UNTOUCHED;
  enum stats_status power_status = stats_periodogram_find_power(periodogram, 2, places, 2 * CROWD + 1, &of_two);
  struct stats_cycle cycle = {.frequency = 0, .power = UNTOUCHED};
  enum stats_status cycle_status = stats_periodogram_find_strongest(periodogram, places, 2 * CROWD + 1, &cycle);
  size_t failures = unit_test_report("two close powers", "both are calculated", status == STATS_OK && power_status == STATS_OK && cycle_status == STATS_OK);
  failures += unit_test_report("two close powers", "they differ by less than a ten-thousandth", cycle.power > of_two && cycle.power < 1.0001 * of_two);
  failures += unit_test_report("two close powers", "the larger one is found, though its frequency is larger too", cycle.frequency == 4);

  static const size_t each_place[] = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9};
  enum stats_status each_status = stats_periodogram_find_strongest(periodogram, each_place, 10, &cycle);
  failures += unit_test_report("an event at each place", "no frequency has a power, and the smallest one is given", each_status == STATS_OK && cycle.frequency == 1);
  stats_periodogram_destroy(&periodogram);
  return failures;
}

/**
 * Check the shortest sequence, which has one frequency, and a list without an event.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_shortest_sequence(void) {
  struct unit_test_tolerance tolerance = unit_test_within(1e-30);
  static const size_t second_place[] = {1};
  static const size_t both_places[] = {0, 1};
  struct stats_periodogram *periodogram = NULL;
  enum stats_status status = stats_periodogram_create(2, &periodogram);
  struct stats_cycle of_one = {.frequency = 0, .power = UNTOUCHED};
  struct stats_cycle of_none = {.frequency = 0, .power = UNTOUCHED};
  double of_both = UNTOUCHED;
  enum stats_status one_status = stats_periodogram_find_strongest(periodogram, second_place, 1, &of_one);
  enum stats_status none_status = stats_periodogram_find_strongest(periodogram, NULL, 0, &of_none);
  enum stats_status both_status = stats_periodogram_find_power(periodogram, 1, both_places, 2, &of_both);
  size_t failures = unit_test_report("two places", "one event has the only frequency", status == STATS_OK && one_status == STATS_OK && of_one.frequency == 1);
  failures += unit_test_value("the power of one event in two places", of_one.power, 0.5);
  failures += unit_test_report("two places", "no events are accepted, also without the array", none_status == STATS_OK && of_none.frequency == 1);
  failures += unit_test_value("the power without an event", of_none.power, 0.0);
  failures += unit_test_report("two places", "an event at each place is accepted", both_status == STATS_OK);
  failures += unit_test_close_value("the power of an event at each place", tolerance, of_both, 0.0);
  stats_periodogram_destroy(&periodogram);
  return failures;
}

/**
 * Check one length that has no periodogram.
 *
 * @param size_t length
 *   The length.
 * @param enum stats_status expected
 *   The status.
 * @param const char *name
 *   What is refused.
 *
 * @return size_t
 *   0 when the check passed, otherwise 1.
 */
static size_t check_refused_length(size_t length, enum stats_status expected, const char *name) {
  // It points somewhere before the call, and has to be NULL afterwards.
  size_t somewhere = 0;
  void *before = &somewhere;
  struct stats_periodogram *periodogram = before;
  enum stats_status status = stats_periodogram_create(length, &periodogram);
  return unit_test_report("stats_periodogram_create()", name, status == expected && periodogram == NULL);
}

/**
 * Check the lengths that are refused, and a call without a place for the periodogram.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_refused_lengths(void) {
  size_t failures = check_refused_length(0, STATS_BAD_ARGUMENT, "a sequence without a place is refused");
  failures += check_refused_length(1, STATS_BAD_ARGUMENT, "a sequence with one place is refused");
  failures += check_refused_length((size_t)1 << 32, STATS_TOO_LARGE, "a length whose square doesn't fit is refused");
  failures += check_refused_length(SIZE_MAX, STATS_TOO_LARGE, "the largest size_t is refused");
  enum stats_status without_place = stats_periodogram_create(7, NULL);
  return failures + unit_test_report("stats_periodogram_create()", "no place for the periodogram is refused", without_place == STATS_BAD_ARGUMENT);
}

/**
 * Check that the pointer to a periodogram is NULL after its end, and that a second end does
 * nothing.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_end(void) {
  struct stats_periodogram *periodogram = NULL;
  enum stats_status status = stats_periodogram_create(7, &periodogram);
  bool is_made = (periodogram != NULL);
  stats_periodogram_destroy(&periodogram);
  size_t failures = unit_test_report("stats_periodogram_destroy()", "the pointer is NULL afterwards", status == STATS_OK && is_made && periodogram == NULL);
  stats_periodogram_destroy(&periodogram);
  stats_periodogram_destroy(NULL);
  return failures + unit_test_report("stats_periodogram_destroy()", "a pointer that is NULL already, and none, are no mistakes", periodogram == NULL);
}

/**
 * Check one list of events that both searches refuse.
 *
 * @param const struct stats_periodogram *periodogram
 *   The periodogram.
 * @param const size_t *places
 *   The places of the events.
 * @param size_t event_count
 *   Their number.
 * @param const char *name
 *   What is refused.
 *
 * @return size_t
 *   0 when the check passed, otherwise 1.
 */
static size_t check_refused_events(const struct stats_periodogram *periodogram, const size_t *places, size_t event_count, const char *name) {
  double power = UNTOUCHED;
  struct stats_cycle cycle = {.frequency = 7, .power = UNTOUCHED};
  enum stats_status power_status = stats_periodogram_find_power(periodogram, 1, places, event_count, &power);
  enum stats_status cycle_status = stats_periodogram_find_strongest(periodogram, places, event_count, &cycle);
  bool is_nan = isnan(power);
  bool is_cycle_nan = isnan(cycle.power);
  bool are_refused = (power_status == STATS_BAD_ARGUMENT && cycle_status == STATS_BAD_ARGUMENT);
  bool is_empty = (is_nan && is_cycle_nan && cycle.frequency == 0);
  return unit_test_report("both searches", name, are_refused && is_empty);
}

/**
 * Check one frequency.
 *
 * @param const struct stats_periodogram *periodogram
 *   The periodogram.
 * @param size_t frequency
 *   The frequency.
 * @param enum stats_status expected
 *   The status.
 * @param const char *name
 *   What the frequency is.
 *
 * @return size_t
 *   0 when the check passed, otherwise 1.
 */
static size_t check_frequency(const struct stats_periodogram *periodogram, size_t frequency, enum stats_status expected, const char *name) {
  static const size_t places[] = {0, 3};
  double power = UNTOUCHED;
  enum stats_status status = stats_periodogram_find_power(periodogram, frequency, places, 2, &power);
  bool is_nan = isnan(power);
  return unit_test_report("stats_periodogram_find_power()", name, status == expected && is_nan == (expected != STATS_OK));
}

/**
 * Check the searches that are refused.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_refused_searches(void) {
  static const size_t right[] = {0, 6};
  static const size_t behind_last[] = {0, 7};
  struct stats_periodogram *periodogram = NULL;
  enum stats_status status = stats_periodogram_create(7, &periodogram);
  size_t failures = unit_test_report("stats_periodogram_create()", "seven places are accepted", status == STATS_OK);
  failures += check_refused_events(NULL, right, 2, "no periodogram is refused");
  failures += check_refused_events(periodogram, NULL, 2, "events without the array are refused");
  failures += check_refused_events(periodogram, behind_last, 2, "a place behind the last one is refused");
  failures += check_frequency(periodogram, 0, STATS_BAD_ARGUMENT, "no cycle at all is refused");
  failures += check_frequency(periodogram, 3, STATS_OK, "half of the length, rounded down, is accepted");
  failures += check_frequency(periodogram, 4, STATS_BAD_ARGUMENT, "more cycles than half of the length are refused");
  enum stats_status without_power = stats_periodogram_find_power(periodogram, 1, right, 2, NULL);
  enum stats_status without_cycle = stats_periodogram_find_strongest(periodogram, right, 2, NULL);
  failures += unit_test_report("both searches", "no place for the result is refused", without_power == STATS_BAD_ARGUMENT && without_cycle == STATS_BAD_ARGUMENT);
  stats_periodogram_destroy(&periodogram);
  return failures;
}

/**
 * How often a periodogram asks for memory: for itself, and for its cosines and its sines.
 */
#define PERIODOGRAM_REQUESTS 3

/**
 * Make a periodogram and search in it.
 *
 * @param void *context
 *   Nothing.
 *
 * @return enum allocator_job_result
 *   How the job ended.
 */
static enum allocator_job_result create_and_search(void *context) {
  (void)context;
  static const size_t places[] = {0, 2, 4, 6};
  struct stats_periodogram *periodogram = NULL;
  enum stats_status status = stats_periodogram_create(8, &periodogram);
  if (status == STATS_NO_MEMORY && periodogram == NULL) {
    return ALLOCATOR_JOB_FAILED;
  }
  struct stats_cycle cycle = {.frequency = 0, .power = 0.0};
  enum stats_status cycle_status = stats_periodogram_find_strongest(periodogram, places, 4, &cycle);
  stats_periodogram_destroy(&periodogram);
  return (cycle_status == STATS_OK && cycle.frequency == 4) ? ALLOCATOR_JOB_DONE : ALLOCATOR_JOB_WRONG;
}

/**
 * Check a periodogram without the memory for one of its parts.
 *
 * @return size_t
 *   0 when the check passed, otherwise 1.
 */
static size_t check_missing_memory(void) {
  struct allocator_counter *counter = allocator_counter_of_program();
  const struct allocator_counter_job job = {.run = create_and_search, .request_count = PERIODOGRAM_REQUESTS};
  struct allocator_counter_result result = allocator_counter_fail_both_ways(counter, &job);
  return unit_test_report("stats_periodogram_create()", result.text, result.is_right);
}

/** {@inheritdoc} */
size_t run_periodogram_unit_tests(void) {
  size_t failures = check_weeks();
  failures += check_formula();
  failures += check_regular_events();
  failures += check_close_powers();
  failures += check_shortest_sequence();
  failures += check_refused_lengths();
  failures += check_end();
  failures += check_refused_searches();
  failures += check_missing_memory();
  return failures;
}
