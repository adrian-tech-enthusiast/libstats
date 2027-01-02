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
 * @file percentile.c
 * @brief Find a percentile without sorting: halve the range between the smallest and the
 *   largest value again and again, and count the values up to its middle, until one is left.
 */

#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <string.h>
#include <allocator_size.h>
#include <num.h>
#include "../include/stats.h"

/**
 * This file reads the bits of a double, so it says which one the library needs. A compiler
 * with another one stops here with the message.
 */
_Static_assert(CHAR_BIT == 8, "libstats needs bytes of 8 bits: the sizes of its numbers are counted in them");
_Static_assert(DBL_MANT_DIG == 53 && DBL_MAX_EXP == 1024, "libstats needs the usual double of 64 bits (IEEE 754): its results would be rounded in another way");

/**
 * The bit of a double that says that the number is negative.
 */
static const uint64_t sign_bit = UINT64_C(1) << 63;

/**
 * Give the place of a number in the order of all doubles.
 *
 * The bits of a double, read as a whole number, grow with it when it is
 * positive, and shrink when it is negative. So the negative ones are turned
 * round, and the positive ones are put above them. -0 comes right before 0; they are
 * equal, so either one may come out as a percentile.
 *
 * An infinity and a NaN are beyond the finite numbers, on the side of their sign.
 *
 * @param double value
 *   The number.
 *
 * @return uint64_t
 *   Its place: a larger number has a larger place.
 */
static uint64_t place_of_value(double value) {
  uint64_t bits = 0;
  memcpy(&bits, &value, sizeof(bits));
  return ((bits & sign_bit) != 0) ? ~bits : (bits | sign_bit);
}

/**
 * Give the number at a place in the order of all doubles: place_of_value() backwards.
 *
 * @param uint64_t place
 *   The place.
 *
 * @return double
 *   The number.
 */
static double value_at_place(uint64_t place) {
  uint64_t bits = ((place & sign_bit) != 0) ? (place & ~sign_bit) : ~place;
  double value = 0.0;
  memcpy(&value, &bits, sizeof(value));
  return value;
}

/**
 * Count the values up to a place in the order of all doubles.
 *
 * @param const double *values
 *   The values.
 * @param size_t count
 *   Their number.
 * @param uint64_t last_place
 *   The place; a value at this place counts too.
 *
 * @return size_t
 *   The number of values up to there.
 */
static size_t count_values_up_to(const double *values, size_t count, uint64_t last_place) {
  size_t found = 0;
  for (size_t i = 0; i < count; i++) {
    uint64_t place = place_of_value(values[i]);
    if (place <= last_place) {
      found++;
    }
  }
  return found;
}

/**
 * The places of the smallest and the largest one of some values.
 */
struct place_range {

  /**
   * The place of the smallest value.
   *
   * @var uint64_t lowest.
   */
  uint64_t lowest;

  /**
   * The place of the largest value.
   *
   * @var uint64_t highest.
   */
  uint64_t highest;
};

/**
 * Find the places of the smallest and the largest value.
 *
 * @param const double *values
 *   The values.
 * @param size_t count
 *   Their number, at least 1.
 *
 * @return struct place_range
 *   The two places.
 */
static struct place_range find_place_range(const double *values, size_t count) {
  struct place_range range = {.lowest = UINT64_MAX, .highest = 0};
  for (size_t i = 0; i < count; i++) {
    uint64_t place = place_of_value(values[i]);
    range.lowest = (place < range.lowest) ? place : range.lowest;
    range.highest = (place > range.highest) ? place : range.highest;
  }
  return range;
}

/**
 * Tell whether the smallest and the largest value are finite, so that every value
 * between them is: the infinities and the NaNs stand at the two ends of the order.
 *
 * @param struct place_range range
 *   The range.
 *
 * @return bool
 *   true when all are finite, otherwise false.
 */
static bool is_range_finite(struct place_range range) {
  double smallest = value_at_place(range.lowest);
  double largest = value_at_place(range.highest);
  return isfinite(smallest) && isfinite(largest);
}

/**
 * The thousandths of one percent, and of all 100.
 */
#define THOUSANDTHS_OF_ONE_PERCENT 1000.0
#define THOUSANDTHS_OF_ALL 100000

/**
 * Read a percentile as a whole number of thousandths, so that its rank can be counted
 * in whole numbers.
 *
 * @param double percent
 *   The percentile.
 *
 * @return uint64_t
 *   The thousandths, from 1 to THOUSANDTHS_OF_ALL. 0 when the percentile is outside
 *   0.001 to 100, is a NaN, or has more than three decimals.
 */
static uint64_t percent_in_thousandths(double percent) {
  if (!num_is_between(percent, 0.0, 100.0)) {
    return 0;
  }
  double thousandths = round(percent * THOUSANDTHS_OF_ONE_PERCENT);

  // Most decimals aren't exact in a double. But the nearest double to one with three
  // decimals is what this division gives, so any other number has more of them.
  double nearest_percent = thousandths / THOUSANDTHS_OF_ONE_PERCENT;
  return (nearest_percent == percent) ? (uint64_t)thousandths : 0;
}

/**
 * Give the rank of a percentile: percent * count / 100, rounded up (definition 1 of
 * Hyndman and Fan, 1996).
 *
 * @param size_t count
 *   The number of values.
 * @param uint64_t thousandths
 *   The percentile in thousandths, from 1 to THOUSANDTHS_OF_ALL.
 *
 * @return size_t
 *   The rank, from 1 to count.
 */
static size_t percentile_rank(size_t count, uint64_t thousandths) {
  // The full parts of 100,000 values and the rest are counted apart: thousandths * count
  // may not fit.
  uint64_t full_parts = (uint64_t)count / THOUSANDTHS_OF_ALL;
  uint64_t rest = (uint64_t)count % THOUSANDTHS_OF_ALL;
  uint64_t rank_of_full_parts = full_parts * thousandths;
  uint64_t rank_of_rest = (rest * thousandths + THOUSANDTHS_OF_ALL - 1) / THOUSANDTHS_OF_ALL;
  return (size_t)(rank_of_full_parts + rank_of_rest);
}

/**
 * Find the value of a rank. It is at the first place with at least "rank" values up to
 * it.
 *
 * @param const double *values
 *   The values.
 * @param size_t count
 *   Their number.
 * @param size_t rank
 *   The rank, from 1 for the smallest value to count for the largest.
 * @param struct place_range range
 *   The places of the smallest and the largest value.
 *
 * @return double
 *   The value.
 */
static double find_value_of_rank(const double *values, size_t count, size_t rank, struct place_range range) {
  uint64_t lowest = range.lowest;
  uint64_t highest = range.highest;

  // Each round halves the places that are left, so 64 rounds are enough.
  while (lowest < highest) {
    uint64_t middle = lowest + (highest - lowest) / 2;
    size_t found = count_values_up_to(values, count, middle);
    if (found >= rank) {
      highest = middle;
    } else {
      lowest = middle + 1;
    }
  }
  return value_at_place(lowest);
}

/**
 * Find a percentile of values that are all finite.
 *
 * @param uint64_t thousandths
 *   The percentile in thousandths, or 0 when it can't be one.
 * @param const double *values
 *   The values, or NULL.
 * @param size_t count
 *   The number of values.
 * @param double *percentile_out
 *   Receives the value, on success only.
 *
 * @return enum stats_status
 *   STATS_OK, or why there is no percentile.
 */
static enum stats_status find_percentile(uint64_t thousandths, const double *values, size_t count, double *percentile_out) {
  if (values == NULL || count == 0 || thousandths == 0) {
    return STATS_BAD_ARGUMENT;
  }
  if (!allocator_is_possible(count, sizeof(*values))) {
    return STATS_TOO_LARGE;
  }
  struct place_range range = find_place_range(values, count);
  if (!is_range_finite(range)) {
    return STATS_NOT_FINITE;
  }
  size_t rank = percentile_rank(count, thousandths);
  *percentile_out = find_value_of_rank(values, count, rank, range);
  return STATS_OK;
}

/** {@inheritdoc} */
enum stats_status stats_percentile(double percent, const double *values, size_t count, double *percentile_out) {
  if (percentile_out == NULL) {
    return STATS_BAD_ARGUMENT;
  }
  uint64_t thousandths = percent_in_thousandths(percent);
  double percentile = (double)NAN;
  enum stats_status status = find_percentile(thousandths, values, count, &percentile);

  // It is written last, because it may be a place in the array.
  *percentile_out = percentile;
  return status;
}
