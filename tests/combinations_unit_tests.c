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
 * @file combinations_unit_tests.c
 * @brief The unit tests of stats_combinations().
 */

#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <test.h>
#include "../include/stats.h"
#include "combinations_unit_tests.h"

/**
 * Room for the name of a check: its text, and some numbers.
 */
#define NAME_SIZE 256

/**
 * What a result holds before a call.
 */
#define UNTOUCHED 77

/**
 * The table and the row below are those of 64 bits. A compiler with a smaller size_t stops here
 * with the message.
 */
_Static_assert(SIZE_MAX == UINT64_MAX, "these tests need a size_t of 64 bits");

/**
 * The last row of Pascal's triangle whose numbers all fit in a size_t of 64 bits.
 */
#define LAST_ROW 67

/**
 * One C(n, k) that is known.
 */
struct combination_case {

  /**
   * The number of items, n.
   *
   * @var size_t item_count.
   */
  size_t item_count;

  /**
   * How many of them are chosen, k.
   *
   * @var size_t chosen_count.
   */
  size_t chosen_count;

  /**
   * C(n, k), or 0 when it has to be refused.
   *
   * @var size_t expected.
   */
  size_t expected;

  /**
   * The status.
   *
   * @var enum stats_status status.
   */
  enum stats_status status;
};

/**
 * The known answers: some from Pascal's triangle and from tables, then the largest
 * ones that fit in a size_t beside the next ones that don't, and then the largest n.
 * There, a function that takes k steps instead of n - k would never end.
 */
static const struct combination_case combination_cases[] = {
  {0, 0, 1, STATS_OK},
  {5, 0, 1, STATS_OK},
  {5, 2, 10, STATS_OK},
  {10, 3, 120, STATS_OK},
  {43, 2, 903, STATS_OK},
  {43, 5, 962598, STATS_OK},
  {43, 43, 1, STATS_OK},
  {49, 6, 13983816, STATS_OK},
  {52, 5, 2598960, STATS_OK},
  {3, 5, 0, STATS_OK},
  {0, 3, 0, STATS_OK},
  {66, 33, UINT64_C(7219428434016265740), STATS_OK},
  {67, 33, UINT64_C(14226520737620288370), STATS_OK},
  {68, 33, 0, STATS_TOO_LARGE},
  {68, 34, 0, STATS_TOO_LARGE},
  {6074001000, 2, UINT64_C(18446744070963499500), STATS_OK},
  {6074001001, 2, 0, STATS_TOO_LARGE},
  {PTRDIFF_MAX, 0, 1, STATS_OK},
  {PTRDIFF_MAX, 1, PTRDIFF_MAX, STATS_OK},
  {PTRDIFF_MAX, 2, 0, STATS_TOO_LARGE},
  {PTRDIFF_MAX, PTRDIFF_MAX / 2, 0, STATS_TOO_LARGE},
  {PTRDIFF_MAX, PTRDIFF_MAX - 2, 0, STATS_TOO_LARGE},
  {PTRDIFF_MAX, PTRDIFF_MAX - 1, PTRDIFF_MAX, STATS_OK},
  {PTRDIFF_MAX, PTRDIFF_MAX, 1, STATS_OK},
  {(size_t)PTRDIFF_MAX + 1, 1, 0, STATS_TOO_LARGE},
  {SIZE_MAX, 0, 0, STATS_TOO_LARGE},
  {SIZE_MAX, 1, 0, STATS_TOO_LARGE},
  {SIZE_MAX, 2, 0, STATS_TOO_LARGE},
  {SIZE_MAX, SIZE_MAX / 2, 0, STATS_TOO_LARGE},
  {SIZE_MAX, SIZE_MAX - 2, 0, STATS_TOO_LARGE},
  {SIZE_MAX, SIZE_MAX - 1, 0, STATS_TOO_LARGE},
  {SIZE_MAX, SIZE_MAX, 0, STATS_TOO_LARGE},
};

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
 * Check every known answer.
 *
 * @return size_t
 *   The number of failed checks.
 */
static size_t check_known_answers(void) {
  size_t failures = 0;
  for (size_t i = 0; i < sizeof(combination_cases) / sizeof(combination_cases[0]); i++) {
    const struct combination_case *answer = &combination_cases[i];
    size_t combinations = UNTOUCHED;
    enum stats_status status = stats_combinations(answer->item_count, answer->chosen_count, &combinations);
    char name[NAME_SIZE];
    snprintf(name, sizeof(name), "C(%zu, %zu) is %zu (%zu)", answer->item_count, answer->chosen_count, answer->expected, combinations);
    failures += unit_test_report("stats_combinations()", name, status == answer->status && combinations == answer->expected);
  }
  return failures;
}

/**
 * Check one row of Pascal's triangle: each number inside it is the sum of the two
 * above it, C(n, k) = C(n - 1, k - 1) + C(n - 1, k).
 *
 * @param size_t item_count
 *   The row, n.
 *
 * @return size_t
 *   0 when the check passed, otherwise 1.
 */
static size_t check_sums_of_row(size_t item_count) {
  size_t mismatches = 0;
  for (size_t k = 1; k < item_count; k++) {
    size_t combinations = ways_to_choose(item_count, k);
    size_t above_left = ways_to_choose(item_count - 1, k - 1);
    size_t above_right = ways_to_choose(item_count - 1, k);
    mismatches += (combinations == above_left + above_right) ? 0 : 1;
  }
  char name[NAME_SIZE];
  snprintf(name, sizeof(name), "row %zu has the sums of the row above it (%zu mismatches)", item_count, mismatches);
  return unit_test_report("stats_combinations()", name, mismatches == 0);
}

/**
 * Check that a row of Pascal's triangle reads the same from both ends,
 * C(n, k) = C(n, n - k).
 *
 * @param size_t item_count
 *   The row, n.
 *
 * @return size_t
 *   0 when the check passed, otherwise 1.
 */
static size_t check_mirrored_row(size_t item_count) {
  size_t mismatches = 0;
  for (size_t k = 0; k <= item_count; k++) {
    size_t combinations = ways_to_choose(item_count, k);
    size_t mirrored = ways_to_choose(item_count, item_count - k);
    mismatches += (combinations == mirrored) ? 0 : 1;
  }
  char name[NAME_SIZE];
  snprintf(name, sizeof(name), "row %zu reads the same from both ends (%zu mismatches)", item_count, mismatches);
  return unit_test_report("stats_combinations()", name, mismatches == 0);
}

/**
 * Check a call without a place for the number.
 *
 * @return size_t
 *   0 when the check passed, otherwise 1.
 */
static size_t check_missing_place(void) {
  enum stats_status status = stats_combinations(5, 2, NULL);
  return unit_test_report("stats_combinations()", "no place for the number is refused", status == STATS_BAD_ARGUMENT);
}

/** {@inheritdoc} */
size_t run_combinations_unit_tests(void) {
  size_t failures = check_known_answers();
  for (size_t row = 1; row <= LAST_ROW; row++) {
    failures += check_sums_of_row(row);
    failures += check_mirrored_row(row);
  }
  failures += check_missing_place();
  return failures;
}
