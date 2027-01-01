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
 * @file wilson_unit_tests.c
 * @brief The unit tests of stats_wilson_interval().
 */

#include <math.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <test.h>
#include "../include/stats.h"
#include "wilson_unit_tests.h"

/**
 * Room for the name of a check.
 */
#define NAME_SIZE 256

/**
 * How far an end may be from the expected one, as a part of it. It is rounded about ten times,
 * and a z that is wrong in its last four digits is seen.
 */
#define RELATIVE_TOLERANCE 1e-14

/**
 * The largest number of trials for which every number of successes is tried.
 */
#define MOST_TRIALS 50

/**
 * What an output holds before a call that must not write it.
 */
#define UNTOUCHED (-77.0)

/**
 * The two ends of an interval.
 */
struct interval {

  /**
   * The lower end.
   *
   * @var double low.
   */
  double low;

  /**
   * The upper end.
   *
   * @var double high.
   */
  double high;
};

/**
 * Some counts and their interval.
 */
struct wilson_case {

  /**
   * What the case is, for the line of the check.
   *
   * @var const char *name.
   */
  const char *name;

  /**
   * The number of successes.
   *
   * @var size_t successes.
   */
  size_t successes;

  /**
   * The number of trials.
   *
   * @var size_t trials.
   */
  size_t trials;

  /**
   * The interval that must come out.
   *
   * @var struct interval expected.
   */
  struct interval expected;
};

/**
 * The numbers of trials below need more than 32 bits. A compiler with a smaller size_t stops
 * here with the message.
 */
_Static_assert(SIZE_MAX == UINT64_MAX, "these tests need a size_t of 64 bits");

/**
 * The cases. Their ends were calculated with 50 decimal digits, and rounded to the 17
 * that a double needs.
 *
 * In the last three, the formula alone leaves [0, 1] by a last bit when a double
 * calculates it: below 0 without a success in 27 trials, above 1 for 16 of 16, and above
 * 1 for one failure in 2661600919529221 trials.
 */
static const struct wilson_case wilson_cases[] = {
  {"half of the trials", 50, 100, {0.40383153036599562, 0.59616846963400438}},
  {"one tenth of the trials", 10, 100, {0.055229137060675088, 0.17436566150491345}},
  {"one of ten", 1, 10, {0.017876213095072906, 0.40415002679523848}},
  {"nearly all trials", 999, 1000, {0.99435744140204207, 0.99982345362937397}},
  {"none of one", 0, 1, {0.0, 0.79345068562276255}},
  {"one of one", 1, 1, {0.20654931437723742, 1.0}},
  {"none of 7", 0, 7, {0.0, 0.35433043506668738}},
  {"7 of 7", 7, 7, {0.64566956493331262, 1.0}},
  {"none of 10", 0, 10, {0.0, 0.2775327998628892}},
  {"10 of 10", 10, 10, {0.72246720013711074, 1.0}},
  {"none of 100", 0, 100, {0.0, 0.036993498206985678}},
  {"100 of 100", 100, 100, {0.96300650179301428, 1.0}},
  {"none of 27", 0, 27, {0.0, 0.12455502974186707}},
  {"16 of 16", 16, 16, {0.80639231946556356, 1.0}},
  {"one failure in 2661600919529221 trials", 2661600919529220, 2661600919529221, {0.99999999999999789, 0.99999999999999989}},
};

/**
 * Give the interval of some counts.
 *
 * @param size_t successes
 *   The number of successes.
 * @param size_t trials
 *   The number of trials.
 *
 * @return struct interval
 *   The interval. Both ends are NaN when the call was refused, so that every comparison
 *   with them fails.
 */
static struct interval interval_of(size_t successes, size_t trials) {
  struct interval interval = {.low = NAN, .high = NAN};
  enum stats_status status = stats_wilson_interval(successes, trials, &interval.low, &interval.high);
  if (status != STATS_OK) {
    interval.low = NAN;
    interval.high = NAN;
  }
  return interval;
}

/**
 * Check one end of an interval. An end of 0 or 1 must be exact.
 *
 * @param const char *case_name
 *   What the case is.
 * @param const char *end_name
 *   Which end it is.
 * @param double actual
 *   The end that the function gave.
 * @param double expected
 *   The end that must come out.
 *
 * @return int
 *   0 when the check passed, otherwise 1.
 */
static int check_end(const char *case_name, const char *end_name, double actual, double expected) {
  bool is_exact = (expected == 0.0 || expected == 1.0);
  double part = is_exact ? 0.0 : RELATIVE_TOLERANCE;
  long double tolerance = unit_test_tolerance(expected, part);
  char name[NAME_SIZE];
  snprintf(name, sizeof(name), "stats_wilson_interval(): %s, the %s", case_name, end_name);
  return unit_test_value(name, actual, expected, (double)tolerance);
}

/**
 * Check every case: its two ends, and that neither leaves [0, 1] by a last bit.
 *
 * @return int
 *   The number of failed checks.
 */
static int check_cases(void) {
  int failures = 0;
  for (size_t i = 0; i < sizeof(wilson_cases) / sizeof(wilson_cases[0]); i++) {
    const struct wilson_case *counts = &wilson_cases[i];
    struct interval interval = interval_of(counts->successes, counts->trials);
    bool is_inside = (interval.low >= 0.0 && interval.high <= 1.0);
    char name[NAME_SIZE];
    snprintf(name, sizeof(name), "%s, both ends are from 0 to 1", counts->name);
    failures += check_end(counts->name, "lower end", interval.low, counts->expected.low);
    failures += check_end(counts->name, "upper end", interval.high, counts->expected.high);
    failures += unit_test_report("stats_wilson_interval()", is_inside, name);
  }
  return failures;
}

/**
 * Tell whether an interval holds the observed proportion.
 *
 * @param size_t successes
 *   The number of successes.
 * @param size_t trials
 *   The number of trials.
 *
 * @return bool
 *   true when it does; otherwise false.
 */
static bool has_proportion(size_t successes, size_t trials) {
  struct interval interval = interval_of(successes, trials);
  double proportion = (double)successes / (double)trials;
  return interval.low <= proportion && proportion <= interval.high;
}

/**
 * Tell whether failures and successes are treated alike: the interval of the failures is
 * the one of the successes, seen from 1.
 *
 * @param size_t successes
 *   The number of successes.
 * @param size_t trials
 *   The number of trials.
 *
 * @return bool
 *   true when they are; otherwise false.
 */
static bool is_mirrored(size_t successes, size_t trials) {
  struct interval of_successes = interval_of(successes, trials);
  struct interval of_failures = interval_of(trials - successes, trials);
  bool is_low_close = unit_test_is_close(of_successes.low, 1.0 - of_failures.high, RELATIVE_TOLERANCE);
  bool is_high_close = unit_test_is_close(of_successes.high, 1.0 - of_failures.low, RELATIVE_TOLERANCE);
  return is_low_close && is_high_close;
}

/**
 * Tell whether twice as many trials with the same proportion give a narrower interval.
 *
 * @param size_t successes
 *   The number of successes.
 * @param size_t trials
 *   The number of trials.
 *
 * @return bool
 *   true when they do; otherwise false.
 */
static bool is_narrower_with_more_trials(size_t successes, size_t trials) {
  struct interval interval = interval_of(successes, trials);
  struct interval of_twice = interval_of(2 * successes, 2 * trials);
  double width = interval.high - interval.low;
  double width_of_twice = of_twice.high - of_twice.low;
  return width_of_twice < width;
}

/**
 * Check what holds for every interval, with every number of successes.
 *
 * @param size_t trials
 *   The number of trials.
 *
 * @return int
 *   The number of failed checks.
 */
static int check_every_number_of_successes(size_t trials) {
  bool has_its_proportion = true;
  bool is_alike = true;
  bool is_narrower = true;
  for (size_t successes = 0; successes <= trials; successes++) {
    has_its_proportion = has_its_proportion && has_proportion(successes, trials);
    is_alike = is_alike && is_mirrored(successes, trials);
    is_narrower = is_narrower && is_narrower_with_more_trials(successes, trials);
  }
  char group[NAME_SIZE];
  snprintf(group, sizeof(group), "stats_wilson_interval(), %zu trials", trials);
  int failures = unit_test_report(group, has_its_proportion, "each interval holds its proportion");
  failures += unit_test_report(group, is_alike, "failures and successes are treated alike");
  failures += unit_test_report(group, is_narrower, "twice as many trials give a narrower interval");
  return failures;
}

/**
 * Check every call that must be refused, and that it writes nothing.
 *
 * @return int
 *   The number of failed checks.
 */
static int check_refusals(void) {
  double low = UNTOUCHED;
  double high = UNTOUCHED;
  enum stats_status no_trials = stats_wilson_interval(0, 0, &low, &high);
  enum stats_status too_many = stats_wilson_interval(5, 3, &low, &high);
  enum stats_status no_low = stats_wilson_interval(1, 10, NULL, &high);
  enum stats_status no_high = stats_wilson_interval(1, 10, &low, NULL);
  enum stats_status one_place = stats_wilson_interval(1, 10, &low, &low);
  bool is_untouched = (low == UNTOUCHED && high == UNTOUCHED);
  int failures = unit_test_report("stats_wilson_interval()", no_trials == STATS_BAD_ARGUMENT, "no trials are refused");
  failures += unit_test_report("stats_wilson_interval()", too_many == STATS_BAD_ARGUMENT, "more successes than trials are refused");
  failures += unit_test_report("stats_wilson_interval()", no_low == STATS_BAD_ARGUMENT, "no place for the lower end is refused");
  failures += unit_test_report("stats_wilson_interval()", no_high == STATS_BAD_ARGUMENT, "no place for the upper end is refused");
  failures += unit_test_report("stats_wilson_interval()", one_place == STATS_BAD_ARGUMENT, "one place for both ends is refused");
  failures += unit_test_report("stats_wilson_interval()", is_untouched, "a refused call writes nothing");
  return failures;
}

/** {@inheritdoc} */
int run_wilson_unit_tests(void) {
  int failures = check_cases();
  for (size_t trials = 1; trials <= MOST_TRIALS; trials++) {
    failures += check_every_number_of_successes(trials);
  }
  failures += check_refusals();
  return (failures == 0) ? EXIT_SUCCESS : EXIT_FAILURE;
}
