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
 * @file stats_status_codes.h
 * @brief Everything that the functions of this library can answer, and a sentence for each answer.
 */

#ifndef STATS_STATUS_CODES_H
#define STATS_STATUS_CODES_H

/**
 * How a call ended.
 */
enum stats_status {

  /**
   * It worked.
   */
  STATS_OK = 0,

  /**
   * The call is wrong: a pointer is NULL, a number is outside its range, a count of a bin is
   * negative, there are no values, or two arrays share a part.
   */
  STATS_BAD_ARGUMENT = 1,

  /**
   * There is not enough memory.
   */
  STATS_NO_MEMORY = 2,

  /**
   * A number is NaN, or it is infinite where only a finite one has an answer. Or the answer itself
   * doesn't fit in a double.
   */
  STATS_NOT_FINITE = 3,

  /**
   * A whole number doesn't fit in a size_t. A count is above PTRDIFF_MAX, or larger than any array,
   * as one is that went below 0. Or the counts of all bins together are too large.
   */
  STATS_TOO_LARGE = 4,

  /**
   * A probability or a p-value is outside the range [0, 1], or NaN.
   */
  STATS_NO_PROBABILITY = 5,
};

/**
 * Give the sentence for a status, for a message of the program.
 *
 * @param enum stats_status status
 *   The status.
 *
 * @return const char*
 *   The sentence, in English and with its point. It stays as long as the program. A number that is
 *   no status has a sentence too, so the answer is never NULL.
 */
const char* stats_status_text(enum stats_status status);

#endif // STATS_STATUS_CODES_H
