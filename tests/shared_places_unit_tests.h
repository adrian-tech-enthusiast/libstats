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
 * @file shared_places_unit_tests.h
 * @brief The unit tests of results whose place is a number that the call reads.
 */

#ifndef SHARED_PLACES_UNIT_TESTS_H
#define SHARED_PLACES_UNIT_TESTS_H

#include <stddef.h>

/**
 * Write each single result into the place of a number that the call reads.
 *
 * @return size_t
 *   The number of failed checks.
 */
size_t run_shared_places_unit_tests(void);

#endif // SHARED_PLACES_UNIT_TESTS_H
