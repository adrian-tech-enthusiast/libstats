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
 * @file order.c
 * @brief Write the places of values in their order.
 *
 * The places are sorted with a heap: that needs no other memory, and no order of the values makes
 * it slow.
 */

#include <math.h>
#include <stdbool.h>
#include <stddef.h>
#include <allocator_overlap.h>
#include <allocator_size.h>
#include "../include/stats.h"
#include "order.h"

/**
 * Tell whether a place comes before another one: by its value, or, when the values are equal,
 * because it is the smaller place.
 *
 * @param const double *values
 *   The values.
 * @param enum order_direction direction
 *   Which value comes first.
 * @param size_t first
 *   The place.
 * @param size_t second
 *   The other one.
 *
 * @return bool
 *   true when it does; otherwise false.
 */
static bool is_before(const double *values, enum order_direction direction, size_t first, size_t second) {
  if (values[first] == values[second]) {
    return first < second;
  }
  bool is_smaller = (values[first] < values[second]);
  return (direction == SMALLEST_FIRST) ? is_smaller : !is_smaller;
}

/**
 * Let a place sink in the heap until none below it comes later.
 *
 * @param const double *values
 *   The values.
 * @param enum order_direction direction
 *   Which value comes first.
 * @param size_t *heap
 *   The places. Those below the node i are at 2 * i + 1 and 2 * i + 2.
 * @param size_t node
 *   Where the place stands in the heap.
 * @param size_t heap_size
 *   How many places the heap has.
 */
static void sink(const double *values, enum order_direction direction, size_t *heap, size_t node, size_t heap_size) {
  size_t place = heap[node];
  size_t gap = node;
  while (gap < heap_size / 2) {
    size_t child = 2 * gap + 1;
    if (child + 1 < heap_size && is_before(values, direction, heap[child], heap[child + 1])) {
      child++;
    }
    if (!is_before(values, direction, place, heap[child])) {
      break;
    }
    heap[gap] = heap[child];
    gap = child;
  }
  heap[gap] = place;
}

/** {@inheritdoc} */
void stats_internal_sort_places(const double *values, enum order_direction direction, size_t *places, size_t count) {
  for (size_t node = count / 2; node > 0; node--) {
    sink(values, direction, places, node - 1, count);
  }

  // The first one of the heap comes last of all: it changes places with the end, which leaves.
  for (size_t heap_size = count; heap_size > 1; heap_size--) {
    size_t last = places[0];
    places[0] = places[heap_size - 1];
    places[heap_size - 1] = last;
    sink(values, direction, places, 0, heap_size - 1);
  }
}

/**
 * Tell whether one of the values is NaN, which has no place in an order.
 *
 * @param const double *values
 *   The values.
 * @param size_t count
 *   The number of values.
 *
 * @return bool
 *   true when there is one; otherwise false.
 */
static bool has_nan(const double *values, size_t count) {
  for (size_t i = 0; i < count; i++) {
    if (isnan(values[i])) {
      return true;
    }
  }
  return false;
}

/**
 * Tell whether the values have an order, and whether it can be written.
 *
 * @param const double *values
 *   The values.
 * @param const size_t *order
 *   The place for the order.
 * @param size_t count
 *   The number of values, at least 1.
 *
 * @return enum stats_status
 *   STATS_OK, STATS_BAD_ARGUMENT or STATS_NOT_FINITE.
 */
static enum stats_status check_arrays(const double *values, const size_t *order, size_t count) {
  if (values == NULL || order == NULL) {
    return STATS_BAD_ARGUMENT;
  }

  // The places are no larger than the values.
  if (!allocator_is_possible(count, sizeof(*values))) {
    return STATS_TOO_LARGE;
  }
  const struct allocator_block blocks[] = {
    allocator_read_doubles(values, count),
    allocator_written_items(order, count, sizeof(*order)),
  };
  if (!allocator_are_apart(blocks, sizeof(blocks) / sizeof(blocks[0]))) {
    return STATS_BAD_ARGUMENT;
  }
  return has_nan(values, count) ? STATS_NOT_FINITE : STATS_OK;
}

/**
 * Write the places of all values in one of the two orders.
 *
 * @param const double *values
 *   The values.
 * @param enum order_direction direction
 *   Which value comes first.
 * @param size_t *order_out
 *   Receives the places.
 * @param size_t count
 *   The number of values.
 *
 * @return enum stats_status
 *   STATS_OK, or why nothing is written.
 */
static enum stats_status write_order(const double *values, enum order_direction direction, size_t *order_out, size_t count) {
  if (count == 0) {
    return STATS_OK;
  }
  enum stats_status status = check_arrays(values, order_out, count);
  if (status != STATS_OK) {
    return status;
  }
  for (size_t i = 0; i < count; i++) {
    order_out[i] = i;
  }
  stats_internal_sort_places(values, direction, order_out, count);
  return STATS_OK;
}

/** {@inheritdoc} */
enum stats_status stats_order_from_largest(const double *values, size_t *order_out, size_t count) {
  return write_order(values, LARGEST_FIRST, order_out, count);
}

/** {@inheritdoc} */
enum stats_status stats_order_from_smallest(const double *values, size_t *order_out, size_t count) {
  return write_order(values, SMALLEST_FIRST, order_out, count);
}
