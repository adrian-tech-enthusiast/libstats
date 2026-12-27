/**
 * @file numbers.h
 * @brief What the files share: what the library assumes about the numbers of the machine, and
 *   whether a number is finite and not negative.
 */

#ifndef NUMBERS_H
#define NUMBERS_H

#include <float.h>
#include <limits.h>
#include <math.h>

/**
 * What libstats assumes about the machine. A compiler that has it otherwise
 * stops here with the message.
 */
_Static_assert(CHAR_BIT == 8, "libstats needs bytes of 8 bits: the sizes of its numbers are counted in them");
_Static_assert(INT_MAX == 2147483647, "libstats needs an int of 32 bits: it is tested with no other");
_Static_assert(DBL_MANT_DIG == 53 && DBL_MAX_EXP == 1024, "libstats needs the usual double of 64 bits (IEEE 754): its results would be rounded in another way");

/**
 * Tell whether a number is finite and not negative.
 *
 * It is asked twice for each bin of a chi-square statistic, so it stands in this header:
 * with a call into another file, 5,000 bins took 22 microseconds instead of 12.
 *
 * @param double value
 *   The number.
 *
 * @return int
 *   1 when it is, otherwise 0.
 */
static inline int stats_internal_is_finite_non_negative(double value) {
  return isfinite(value) && value >= 0.0;
}

#endif // NUMBERS_H
