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
 * @file order.h
 * @brief Sort places by their values. The order of all values and Holm's procedure both need it.
 *
 * The function belongs to the library alone: the caller has checked the arrays.
 */

#ifndef ORDER_H
#define ORDER_H

#include <stddef.h>

/**
 * Which value comes first.
 */
enum order_direction {

  /**
   * From the smallest value to the largest one.
   */
  SMALLEST_FIRST,

  /**
   * From the largest value to the smallest one.
   */
  LARGEST_FIRST,
};

/**
 * Sort places by their values. Of equal values, the smallest place comes first.
 *
 * @param const double *values
 *   The values, none of them NaN.
 * @param enum order_direction direction
 *   Which value comes first.
 * @param size_t *places
 *   The places, none of them twice. They need not be those of all values.
 * @param size_t count
 *   How many places there are.
 */
void stats_internal_sort_places(const double *values, enum order_direction direction, size_t *places, size_t count);

#endif // ORDER_H
