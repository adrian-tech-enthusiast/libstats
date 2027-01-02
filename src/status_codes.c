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
 * @file status_codes.c
 * @brief The sentence for each status.
 */

#include "../include/stats_status_codes.h"

/** {@inheritdoc} */
const char* stats_status_text(enum stats_status status) {
  switch (status) {
    case STATS_OK:
      return "It worked.";
    case STATS_BAD_ARGUMENT:
      return "The call is wrong: a pointer is NULL, a number is outside its range, there are no values, or two arrays share a part.";
    case STATS_NO_MEMORY:
      return "There is not enough memory.";
    case STATS_NOT_FINITE:
      return "A number is NaN or infinite, or the answer doesn't fit in a double.";
    case STATS_TOO_LARGE:
      return "A count or a sum of counts is too large, or the answer doesn't fit in a size_t.";
    case STATS_NO_PROBABILITY:
      return "A probability is outside the range from 0 to 1, or NaN.";
    default:
      return "This number is no status of libstats.";
  }
}
