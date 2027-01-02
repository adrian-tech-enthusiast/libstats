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
 * @file next_combination_unit_tests.c
 * @brief The unit tests of stats_next_combination().
 */

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <test.h>
#include "../include/stats.h"
#include "next_combination_unit_tests.h"

/**
 * Room for the name of a check: its text, and some numbers.
 */
#define NAME_SIZE 256

/**
 * The most items, and the most numbers in a combination, of a walk that is counted.
 */
#define MOST_ITEMS 12

/**
 * The combinations of 5 of 43 numbers, 43 * 42 * 41 * 40 * 39 / 120.
 */
#define COMBINATIONS_5_OF_43 962598

/**
 * One step from a combination of three numbers.
 */
struct step_case {

  /**
   * What the step is, for the line of the check.
   *
   * @var const char *name.
   */
  const char *name;

  /**
   * The array before the step.
   *
   * @var size_t before[3].
   */
  size_t before[3];

  /**
   * The largest number.
   *
   * @var size_t largest.
   */
  size_t largest;

  /**
   * What must come of the step.
   *
   * @var enum stats_step step.
   */
  enum stats_step step;

  /**
   * The array that must be there after it.
   *
   * @var size_t after[3].
   */
  size_t after[3];
};

/**
 * The steps, worked out by hand: those that are taken, those at the end, and those that are
 * refused.
 */
static const struct step_case step_cases[] = {
  {"the last number grows", {1, 2, 3}, 5, STATS_STEP_TAKEN, {1, 2, 4}},
  {"the middle number grows, and the last one follows it", {1, 2, 5}, 5, STATS_STEP_TAKEN, {1, 3, 4}},
  {"the first number grows, and both others follow it", {1, 4, 5}, 5, STATS_STEP_TAKEN, {2, 3, 4}},
  {"PTRDIFF_MAX can be reached", {0, 1, PTRDIFF_MAX - 1}, PTRDIFF_MAX, STATS_STEP_TAKEN, {0, 1, PTRDIFF_MAX}},
  {"the numbers behind PTRDIFF_MAX start anew", {0, 1, PTRDIFF_MAX}, PTRDIFF_MAX, STATS_STEP_TAKEN, {0, 2, 3}},
  {"the last combination stays, at the end", {3, 4, 5}, 5, STATS_STEP_END, {3, 4, 5}},
  {"the only combination is the last one", {0, 1, 2}, 2, STATS_STEP_END, {0, 1, 2}},
  {"the three numbers up to PTRDIFF_MAX are the end", {PTRDIFF_MAX - 2, PTRDIFF_MAX - 1, PTRDIFF_MAX}, PTRDIFF_MAX, STATS_STEP_END, {PTRDIFF_MAX - 2, PTRDIFF_MAX - 1, PTRDIFF_MAX}},
  {"a number twice at the start is refused", {2, 2, 3}, 5, STATS_STEP_REFUSED, {2, 2, 3}},
  {"a number twice at the end is refused", {1, 3, 3}, 5, STATS_STEP_REFUSED, {1, 3, 3}},
  {"a smaller number at the start is refused", {3, 2, 4}, 5, STATS_STEP_REFUSED, {3, 2, 4}},
  {"a smaller number at the end is refused", {1, 4, 2}, 5, STATS_STEP_REFUSED, {1, 4, 2}},
  {"a number above the largest is refused", {1, 2, 6}, 5, STATS_STEP_REFUSED, {1, 2, 6}},
  {"three numbers where only two fit are refused", {1, 2, 3}, 2, STATS_STEP_REFUSED, {1, 2, 3}},
  {"a largest number one above PTRDIFF_MAX is refused", {0, 1, 2}, (size_t)PTRDIFF_MAX + 1, STATS_STEP_REFUSED, {0, 1, 2}},
  {"n - 1 as the largest number is refused without an item", {0, 1, 2}, SIZE_MAX, STATS_STEP_REFUSED, {0, 1, 2}},
};

/**
 * Write the first combination.
 *
 * @param size_t smallest
 *   Its first number.
 * @param size_t chosen_count
 *   How many numbers it has.
 * @param size_t *combination_out
 *   Receives the numbers, each one above the last by 1.
 */
static void write_first(size_t smallest, size_t chosen_count, size_t *combination_out) {
  for (size_t i = 0; i < chosen_count; i++) {
    combination_out[i] = smallest + i;
  }
}

/**
 * Compare the walk through every 3 of some numbers with three nested loops, number by number
 * and in the same order. The walk ends where the loops do.
 *
 * @param size_t smallest
 *   The smallest number, 0 or 1.
 * @param size_t largest
 *   The largest number, at least smallest + 2.
 *
 * @return size_t
 *   0 when the check passed, otherwise 1.
 */
static size_t check_order(size_t smallest, size_t largest) {
  size_t combination[3];
  write_first(smallest, 3, combination);
  enum stats_step step = STATS_STEP_TAKEN;
  size_t mismatches = 0;
  for (size_t first = smallest; first <= largest; first++) {
    for (size_t second = first + 1; second <= largest; second++) {
      for (size_t third = second + 1; third <= largest; third++) {
        bool is_same = (combination[0] == first && combination[1] == second && combination[2] == third);
        mismatches += (step == STATS_STEP_TAKEN && is_same) ? 0 : 1;
        step = stats_next_combination(combination, 3, largest);
      }
    }
  }
  char name[NAME_SIZE];
  snprintf(name, sizeof(name), "3 of the numbers from %zu to %zu come as from nested loops (%zu mismatches)", smallest, largest, mismatches);
  return unit_test_report("stats_next_combination()", name, mismatches == 0 && step == STATS_STEP_END);
}

/**
 * Count the combinations of a walk, the first one included.
 *
 * @param size_t smallest
 *   The smallest number.
 * @param size_t chosen_count
 *   How many numbers a combination has, at most MOST_ITEMS.
 * @param size_t largest
 *   The largest number.
 *
 * @return size_t
 *   Their number; 0 when a step is refused.
 */
static size_t count_walk(size_t smallest, size_t chosen_count, size_t largest) {
  size_t combination[MOST_ITEMS];
  write_first(smallest, chosen_count, combination);
  size_t count = 0;
  enum stats_step step = STATS_STEP_TAKEN;
  while (step == STATS_STEP_TAKEN) {
    count++;
    step = stats_next_combination(combination, chosen_count, largest);
  }
  return (step == STATS_STEP_END) ? count : 0;
}

/**
 * Give the number of combinations, without its status.
 *
 * @param size_t item_count
 *   The number of items.
 * @param size_t chosen_count
 *   How many of them are chosen.
 *
 * @return size_t
 *   The number. 0 when there is none.
 */
static size_t ways_to_choose(size_t item_count, size_t chosen_count) {
  size_t combinations = 0;
  enum stats_status status = stats_combinations(item_count, chosen_count, &combinations);
  return (status == STATS_OK) ? combinations : 0;
}

/**
 * Check that the walks through some items have as many combinations as stats_combinations()
 * gives, for each number of chosen ones: with the numbers from 1, and with the places from 0.
 *
 * @param size_t item_count
 *   The number of items, from 1 to MOST_ITEMS.
 *
 * @return size_t
 *   0 when the check passed, otherwise 1.
 */
static size_t check_counts(size_t item_count) {
  size_t mismatches = 0;
  for (size_t k = 0; k <= item_count; k++) {
    size_t expected = ways_to_choose(item_count, k);
    size_t numbers = count_walk(1, k, item_count);
    size_t places = count_walk(0, k, item_count - 1);
    mismatches += (numbers == expected && places == expected) ? 0 : 1;
  }
  char name[NAME_SIZE];
  snprintf(name, sizeof(name), "all ways to choose some of %zu items are gone through (%zu mismatches)", item_count, mismatches);
  return unit_test_report("stats_next_combination()", name, mismatches == 0);
}

/**
 * Take every step of the table, and compare what comes of it.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_steps(void) {
  size_t failures = 0;
  for (size_t i = 0; i < sizeof(step_cases) / sizeof(step_cases[0]); i++) {
    const struct step_case *known = &step_cases[i];
    size_t combination[3];
    memcpy(combination, known->before, sizeof(combination));
    enum stats_step step = stats_next_combination(combination, 3, known->largest);
    bool is_expected = (memcmp(combination, known->after, sizeof(combination)) == 0);
    failures += unit_test_report("stats_next_combination()", known->name, step == known->step && is_expected);
  }
  return failures;
}

/**
 * Check the calls without an array.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_missing_array(void) {
  enum stats_step with_number = stats_next_combination(NULL, 1, 5);
  enum stats_step without_number = stats_next_combination(NULL, 0, 5);
  size_t failures = unit_test_report("stats_next_combination()", "no array is refused", with_number == STATS_STEP_REFUSED);
  failures += unit_test_report("stats_next_combination()", "the empty combination is the only one, also without an array", without_number == STATS_STEP_END);
  return failures;
}

/** {@inheritdoc} */
size_t run_next_combination_unit_tests(void) {
  size_t failures = check_steps();
  failures += check_order(1, 7);
  failures += check_order(0, 6);
  failures += check_order(1, 3);
  for (size_t item_count = 1; item_count <= MOST_ITEMS; item_count++) {
    failures += check_counts(item_count);
  }
  size_t large_count = count_walk(1, 5, 43);
  failures += unit_test_report("stats_next_combination()", "5 of 43 numbers have 962598 combinations", large_count == COMBINATIONS_5_OF_43);
  failures += check_missing_array();
  return failures;
}
