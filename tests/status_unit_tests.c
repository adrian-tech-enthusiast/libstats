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
 * @file status_unit_tests.c
 * @brief The tests of the sentences for the statuses.
 */

#include <stddef.h>
#include <stdlib.h>
#include <test.h>
#include "../include/stats_status_codes.h"
#include "status_unit_tests.h"

/**
 * A status and its sentence.
 */
struct status_test {

  /**
   * What it is, for the line of the check.
   *
   * @var const char *name.
   */
  const char *name;

  /**
   * The status.
   *
   * @var enum stats_status status.
   */
  enum stats_status status;

  /**
   * Its sentence.
   *
   * @var const char *expected.
   */
  const char *expected;
};

/**
 * Every status, and the numbers right before and behind them, which are none.
 */
static const struct status_test status_tests[] = {
  {"the sentence for STATS_OK", STATS_OK, "It worked."},
  {"the sentence for STATS_BAD_ARGUMENT", STATS_BAD_ARGUMENT, "The call is wrong: a pointer is NULL, a number is outside its range, there are no values, or two arrays share a part."},
  {"the sentence for STATS_NO_MEMORY", STATS_NO_MEMORY, "There is not enough memory."},
  {"the sentence for STATS_NOT_FINITE", STATS_NOT_FINITE, "A number is NaN or infinite, or the answer doesn't fit in a double."},
  {"the sentence for STATS_TOO_LARGE", STATS_TOO_LARGE, "The answer doesn't fit in a size_t, or the counts are too large together."},
  {"the sentence for STATS_NO_PROBABILITY", STATS_NO_PROBABILITY, "A probability is outside the range from 0 to 1, or NaN."},
  {"the sentence for the number behind them", (enum stats_status)(STATS_NO_PROBABILITY + 1), "This number is no status of libstats."},
  {"the sentence for the number before them", (enum stats_status)-1, "This number is no status of libstats."},
};

/** {@inheritdoc} */
int run_status_unit_tests(void) {
  int failure_count = 0;
  for (size_t i = 0; i < sizeof(status_tests) / sizeof(status_tests[0]); i++) {
    const char *text = stats_status_text(status_tests[i].status);
    failure_count += unit_test_text(status_tests[i].name, text, status_tests[i].expected);
  }
  return (failure_count == 0) ? EXIT_SUCCESS : EXIT_FAILURE;
}
