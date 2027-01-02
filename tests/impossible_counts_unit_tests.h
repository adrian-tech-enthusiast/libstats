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
 * @file impossible_counts_unit_tests.h
 * @brief The unit tests of counts that no array can have.
 */

#ifndef IMPOSSIBLE_COUNTS_UNIT_TESTS_H
#define IMPOSSIBLE_COUNTS_UNIT_TESTS_H

#include <stddef.h>

/**
 * Give each function with an array a count that no array can have.
 *
 * @return size_t
 *   The number of failed checks.
 */
size_t run_impossible_counts_unit_tests(void);

#endif // IMPOSSIBLE_COUNTS_UNIT_TESTS_H
