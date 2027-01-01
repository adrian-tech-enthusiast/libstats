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
 * @file poisson_binomial_unit_tests.c
 * @brief The unit tests of stats_poisson_binomial().
 */

#include <math.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <test.h>
#include "../include/stats.h"
#include "poisson_binomial_unit_tests.h"

/**
 * The largest number of events in a case that is worked out by hand.
 */
#define MOST_EVENTS 3

/**
 * The places for the chances in such a case. The last one is written in no case.
 */
#define PLACE_COUNT 6

/**
 * The events that have one probability together, and those whose chances are added up.
 */
#define EQUAL_COUNT 43
#define UNEQUAL_COUNT 300

/**
 * How far a chance may be from the expected one, as a part of it. Each event rounds a few
 * times, and each time by at most about 1.1e-16 of the chance.
 */
#define PART 1e-13

/**
 * What an output holds before a call that must not write it.
 */
#define UNTOUCHED (-77.0)

/**
 * Some events, and the chances of how many of them come.
 */
struct event_case {

  /**
   * What the case is, for the line of the check.
   *
   * @var const char *name.
   */
  const char *name;

  /**
   * The number of events.
   *
   * @var size_t count.
   */
  size_t count;

  /**
   * The probability of each event.
   *
   * @var double probabilities[MOST_EVENTS].
   */
  double probabilities[MOST_EVENTS];

  /**
   * How many chances are asked for.
   *
   * @var size_t chance_count.
   */
  size_t chance_count;

  /**
   * The chance of each number of events, and the places behind the last one, which stay as they
   * are.
   *
   * @var double chances[PLACE_COUNT].
   */
  double chances[PLACE_COUNT];
};

/**
 * The cases. The chances are worked out by hand, and all of them are exact in a double.
 *
 * With the probabilities 1/2, 1/4 and 1/8, no event comes with 1/2 * 3/4 * 7/8 = 21/64. One
 * comes with 21/64 + 7/64 + 3/64 = 31/64, two with 7/64 + 3/64 + 1/64 = 11/64, and all three
 * with 1/64.
 */
static const struct event_case event_cases[] = {
  {"three events", 3, {0.5, 0.25, 0.125}, 4, {0.328125, 0.484375, 0.171875, 0.015625, UNTOUCHED, UNTOUCHED}},
  {"three events, of which up to one counts", 3, {0.5, 0.25, 0.125}, 2, {0.328125, 0.484375, UNTOUCHED, UNTOUCHED, UNTOUCHED, UNTOUCHED}},
  {"three events, of which none may come", 3, {0.5, 0.25, 0.125}, 1, {0.328125, UNTOUCHED, UNTOUCHED, UNTOUCHED, UNTOUCHED, UNTOUCHED}},
  {"three events, and a place for a fourth", 3, {0.5, 0.25, 0.125}, 5, {0.328125, 0.484375, 0.171875, 0.015625, 0.0, UNTOUCHED}},
  {"one event", 1, {0.25}, 2, {0.75, 0.25, UNTOUCHED, UNTOUCHED, UNTOUCHED, UNTOUCHED}},
  {"one that never comes, one that always does, and one more", 3, {0.0, 1.0, 0.5}, 4, {0.0, 0.5, 0.5, 0.0, UNTOUCHED, UNTOUCHED}},
};

/**
 * Compare the chances of each case with those worked out by hand.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_known_answers(void) {
  size_t failures = 0;
  for (size_t i = 0; i < sizeof(event_cases) / sizeof(event_cases[0]); i++) {
    const struct event_case *known = &event_cases[i];
    double chances[PLACE_COUNT] = {UNTOUCHED, UNTOUCHED, UNTOUCHED, UNTOUCHED, UNTOUCHED, UNTOUCHED};
    enum stats_status status = stats_poisson_binomial(known->probabilities, known->count, chances, known->chance_count);
    failures += unit_test_report(known->name, "the call succeeds", status == STATS_OK);
    failures += unit_test_array(known->name, chances, known->chances, PLACE_COUNT);
  }
  return failures;
}

/**
 * Check that without an event, it is certain that none comes. The array may be NULL then.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_no_events(void) {
  static const double expected[] = {1.0, 0.0, 0.0};
  double chances[] = {UNTOUCHED, UNTOUCHED, UNTOUCHED};
  enum stats_status status = stats_poisson_binomial(NULL, 0, chances, 3);
  size_t failures = unit_test_report("stats_poisson_binomial()", "no events are accepted, also without the array", status == STATS_OK);
  return failures + unit_test_array("the chances without an event", chances, expected, 3);
}

/**
 * Compare events of one probability with the binomial distribution, whose formula is
 * C(n, k) * p^k * (1 - p)^(n - k).
 *
 * @param double probability
 *   The probability of each event.
 * @param const char *name
 *   What the case is, for the line of the check.
 *
 * @return size_t
 *   0 when each chance is the binomial one, but for the rounding; otherwise 1.
 */
static size_t check_equal_events(double probability, const char *name) {
  struct unit_test_tolerance tolerance = unit_test_within_part(PART);
  double probabilities[EQUAL_COUNT];
  double chances[EQUAL_COUNT + 1];
  for (size_t i = 0; i < EQUAL_COUNT; i++) {
    probabilities[i] = probability;
  }
  enum stats_status status = stats_poisson_binomial(probabilities, EQUAL_COUNT, chances, EQUAL_COUNT + 1);
  if (status != STATS_OK) {
    return unit_test_report(name, "the call succeeds", false);
  }
  int wrong_count = 0;
  for (size_t k = 0; k <= EQUAL_COUNT; k++) {
    size_t ways = 0;
    enum stats_status ways_status = stats_combinations(EQUAL_COUNT, k, &ways);
    double all_come = pow(probability, (double)k);
    double no_other = pow(1.0 - probability, (double)(EQUAL_COUNT - k));
    double expected = (double)ways * all_come * no_other;
    if (ways_status != STATS_OK || !unit_test_is_close(tolerance, chances[k], expected)) {
      wrong_count++;
    }
  }
  return unit_test_report(name, "they have the binomial chances", wrong_count == 0);
}

/**
 * Check that the chances of all numbers of events are 1 together, for many events with
 * different probabilities.
 *
 * @return size_t
 *   0 when the check passed, otherwise 1.
 */
static size_t check_sum(void) {
  struct unit_test_tolerance tolerance = unit_test_within(PART);
  double probabilities[UNEQUAL_COUNT];
  double chances[UNEQUAL_COUNT + 1] = {0.0};
  for (size_t i = 0; i < UNEQUAL_COUNT; i++) {
    probabilities[i] = ((double)i + 0.5) / UNEQUAL_COUNT;
  }
  enum stats_status status = stats_poisson_binomial(probabilities, UNEQUAL_COUNT, chances, UNEQUAL_COUNT + 1);
  double sum = 0.0;
  for (size_t n = 0; n <= UNEQUAL_COUNT; n++) {
    sum += chances[n];
  }
  bool is_one = unit_test_is_close(tolerance, sum, 1.0);
  return unit_test_report("many events", "all chances together are 1", status == STATS_OK && is_one);
}

/**
 * Check that a call is refused, and that it writes nothing.
 *
 * @param const char *name
 *   What the test is, for the line of the check.
 * @param enum stats_status expected
 *   The status.
 * @param const double *probabilities
 *   The probabilities.
 * @param size_t count
 *   Their number.
 * @param size_t chance_count
 *   How many chances are asked for.
 *
 * @return size_t
 *   0 when the check passed, otherwise 1.
 */
static size_t check_refused(const char *name, enum stats_status expected, const double *probabilities, size_t count, size_t chance_count) {
  double chances[] = {UNTOUCHED, UNTOUCHED};
  enum stats_status status = stats_poisson_binomial(probabilities, count, chances, chance_count);
  bool is_untouched = (chances[0] == UNTOUCHED && chances[1] == UNTOUCHED);
  return unit_test_report("stats_poisson_binomial()", name, status == expected && is_untouched);
}

/**
 * Check every refusal but that of an overlap. A number whose bytes don't fit in a size_t comes
 * from a call that failed.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_refusals(void) {
  static const double below[] = {0.5, -0.125};
  static const double above[] = {0.5, 1.125};
  static const double no_number[] = {0.5, NAN};
  static const double right[] = {0.5, 0.5};
  size_t failures = check_refused("a probability below 0 is refused", STATS_NO_PROBABILITY, below, 2, 2);
  failures += check_refused("a probability above 1 is refused", STATS_NO_PROBABILITY, above, 2, 2);
  failures += check_refused("a probability of NaN is refused", STATS_NO_PROBABILITY, no_number, 2, 2);
  failures += check_refused("events without the array are refused", STATS_BAD_ARGUMENT, NULL, 2, 2);
  failures += check_refused("more events than a size_t has bytes for are refused", STATS_BAD_ARGUMENT, right, (SIZE_MAX / 8) + 2, 2);
  failures += check_refused("more chances than a size_t has bytes for are refused", STATS_BAD_ARGUMENT, NULL, 0, (SIZE_MAX / 8) + 2);
  failures += check_refused("the largest size_t as the number of chances is refused", STATS_BAD_ARGUMENT, right, 2, SIZE_MAX);
  failures += check_refused("no place for a chance is refused", STATS_BAD_ARGUMENT, right, 2, 0);
  enum stats_status without_output = stats_poisson_binomial(right, 2, NULL, 2);
  failures += unit_test_report("stats_poisson_binomial()", "no place for the chances is refused", without_output == STATS_BAD_ARGUMENT);
  return failures;
}

/**
 * Check that the chances must not overlap the probabilities. Chances right in front of them or
 * right behind them are fine.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_overlap(void) {
  // Room for two chances, then two probabilities, then room for two chances.
  static const double before[] = {UNTOUCHED, UNTOUCHED, 0.5, 0.25, UNTOUCHED, UNTOUCHED};
  static const double after[] = {0.375, 0.5, 0.5, 0.25, 0.375, 0.5};
  double values[] = {UNTOUCHED, UNTOUCHED, 0.5, 0.25, UNTOUCHED, UNTOUCHED};
  enum stats_status over_first = stats_poisson_binomial(&values[2], 2, &values[1], 2);
  enum stats_status over_last = stats_poisson_binomial(&values[2], 2, &values[3], 2);
  bool is_untouched = unit_test_are_same_numbers(values, before, 6);
  enum stats_status in_front = stats_poisson_binomial(&values[2], 2, &values[0], 2);
  enum stats_status behind = stats_poisson_binomial(&values[2], 2, &values[4], 2);
  size_t failures = unit_test_report("stats_poisson_binomial()", "chances over the first probability are refused", over_first == STATS_BAD_ARGUMENT);
  failures += unit_test_report("stats_poisson_binomial()", "chances over the last probability are refused", over_last == STATS_BAD_ARGUMENT);
  failures += unit_test_report("stats_poisson_binomial()", "a refused overlap writes nothing", is_untouched);
  failures += unit_test_report("stats_poisson_binomial()", "chances right in front and right behind are accepted", in_front == STATS_OK && behind == STATS_OK);
  return failures + unit_test_array("the chances around the probabilities", values, after, 6);
}

/** {@inheritdoc} */
size_t run_poisson_binomial_unit_tests(void) {
  size_t failures = check_known_answers();
  failures += check_no_events();
  failures += check_equal_events(5.0 / 43.0, "43 events with a probability of 5 / 43");
  failures += check_equal_events(1e-6, "43 events that nearly never come");
  failures += check_sum();
  failures += check_refusals();
  failures += check_overlap();
  return failures;
}
