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
 * @file silence_unit_tests.h
 * @brief The test that a refused call leaves the standard error empty.
 */

#ifndef SILENCE_UNIT_TESTS_H
#define SILENCE_UNIT_TESTS_H

#include <stddef.h>

/**
 * Run the test that a refused call leaves the standard error empty.
 *
 * @return size_t
 *   The number of checks that failed.
 */
size_t run_silence_unit_tests(void);

#endif // SILENCE_UNIT_TESTS_H
