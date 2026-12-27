/**
 * @file stats.c
 * @brief The statistics helpers of stats.h, which has the formula and the paper of
 * each one.
 *
 * None of them allocates memory or sorts: the sorted order that Holm's procedure and
 * the percentile ask for is replaced by counting the values below a limit.
 */

#include <float.h>
#include <limits.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <string.h>
#include "../include/stats.h"

/**
 * What libstats assumes about the machine. A compiler that has it otherwise
 * stops here with the message.
 */
_Static_assert(CHAR_BIT == 8, "libstats needs bytes of 8 bits: the sizes of its numbers are counted in them");
_Static_assert(INT_MAX == 2147483647, "libstats needs an int of 32 bits: it is tested with no other");
_Static_assert(DBL_MANT_DIG == 53 && DBL_MAX_EXP == 1024, "libstats needs the usual double of 64 bits (IEEE 754): its results would be rounded in another way");

/**
 * The greatest common divisor of a and b, by Euclid's algorithm: the
 * remainder of the larger by the smaller becomes the new smaller, and the
 * smaller the new larger, until the smaller is 0; the larger is then the gcd.
 *
 * @param size_t a
 *   The first value.
 * @param size_t b
 *   The second value.
 *
 * @return size_t
 *   The greatest common divisor of a and b.
 */
static size_t greatest_common_divisor(size_t a, size_t b) {
  size_t larger = a;
  size_t smaller = b;
  // Each step shrinks the smaller one, so the loop ends.
  while (smaller != 0) {
    size_t remainder = larger % smaller;
    larger = smaller;
    smaller = remainder;
  }
  return larger;
}

/**
 * Gives the smaller one of two numbers.
 *
 * @param size_t first
 *   The one number.
 * @param size_t second
 *   The other number.
 *
 * @return size_t
 *   The smaller one.
 */
static size_t smaller_size(size_t first, size_t second) {
  return (first < second) ? first : second;
}

/**
 * Multiplies a number by a fraction, when the result is a whole number.
 *
 * The number and the fraction are reduced first. So the product that is formed is the
 * result itself, and never the larger value * numerator, which may not fit.
 *
 * @param size_t value
 *   The number, at least 1.
 * @param size_t numerator
 *   The fraction's numerator, at least 1.
 * @param size_t denominator
 *   The fraction's denominator, at least 1; it divides value * numerator.
 *
 * @return size_t
 *   value * numerator / denominator, which is at least 1. 0 when it doesn't fit in a
 *   size_t.
 */
static size_t multiply_by_fraction(size_t value, size_t numerator, size_t denominator) {
  const size_t shared_divisor = greatest_common_divisor(value, denominator);
  const size_t reduced_value = value / shared_divisor;
  const size_t reduced_denominator = denominator / shared_divisor;
  const size_t reduced_numerator = numerator / reduced_denominator;
  if (reduced_value > (SIZE_MAX / reduced_numerator)) {
    return 0;
  }
  return reduced_value * reduced_numerator;
}

/** {@inheritdoc} */
size_t stats_combinations(size_t n, size_t k) {
  if (k > n) {
    return 0;
  }

  // C(n, k) and C(n, n - k) are the same number, and the smaller one of k and n - k
  // takes fewer steps: each step at least doubles the result then.
  const size_t step_count = smaller_size(k, n - k);
  size_t combinations = 1;
  for (size_t i = 1; i <= step_count; i++) {
    // C(m, i) = C(m - 1, i - 1) * m / i. The last m is n.
    const size_t m = n - step_count + i;
    combinations = multiply_by_fraction(combinations, m, i);

    // It doesn't fit in a size_t, and the larger C(n, k) doesn't either.
    if (combinations == 0) {
      return 0;
    }
  }
  return combinations;
}

/**
 * Says whether a number is finite and not negative.
 *
 * @param double value
 *   The number.
 *
 * @return int
 *   1 when it is, otherwise 0.
 */
static int is_finite_non_negative(double value) {
  return (isfinite(value) != 0) && (value >= 0.0);
}

/**
 * Gives the term of one bin in Pearson's sum: (O - E)^2 / E.
 *
 * @param double observed_count
 *   The bin's observed count, O.
 * @param double expected_count
 *   The bin's expected count, E.
 *
 * @return double
 *   The term. For E = 0, it is the formula's limit: 0 when O is 0 too, otherwise
 *   INFINITY. NAN when one of the two is negative or not finite.
 */
static double chi_square_term(double observed_count, double expected_count) {
  if (!is_finite_non_negative(observed_count) || !is_finite_non_negative(expected_count)) {
    return NAN;
  }
  if (expected_count == 0.0) {
    return (observed_count > 0.0) ? (double)INFINITY : 0.0;
  }
  const double deviation = observed_count - expected_count;
  const double squared_deviation = deviation * deviation;
  return squared_deviation / expected_count;
}

/** {@inheritdoc} */
double stats_chi_square(const double *observed, const double *expected, size_t count) {
  if (count == 0) {
    return 0.0;
  }

  // The 0 of a perfect fit would hide the caller's mistake.
  if ((observed == NULL) || (expected == NULL)) {
    return NAN;
  }

  // The sum keeps what a term says about its bin, wherever the bin is: INFINITY plus
  // a finite number stays INFINITY, and NAN plus anything stays NAN.
  double statistic = 0.0;
  for (size_t i = 0; i < count; i++) {
    statistic += chi_square_term(observed[i], expected[i]);
  }
  return statistic;
}

/**
 * Count the p-values strictly below a limit.
 *
 * @param const double *p_values
 *   The p-values.
 * @param size_t count
 *   The number of p-values.
 * @param double limit
 *   The limit.
 *
 * @return size_t
 *   The number of p-values below the limit.
 */
static size_t count_p_values_below(const double *p_values, size_t count, double limit) {
  size_t below = 0;
  for (size_t i = 0; i < count; i++) {
    if (p_values[i] < limit) {
      below++;
    }
  }
  return below;
}

/**
 * Gives Holm's term of a p-value w: w times the number of p-values at or above it.
 *
 * @param const double *p_values
 *   The p-values of every test, w among them.
 * @param size_t count
 *   The number of tests.
 * @param double p_value
 *   The p-value w.
 *
 * @return double
 *   The term, at least 0.
 */
static double holm_term(const double *p_values, size_t count, double p_value) {
  const size_t below = count_p_values_below(p_values, count, p_value);
  const size_t at_or_above = count - below;
  return (double)at_or_above * p_value;
}

/**
 * Gives the adjusted p-value of one test.
 *
 * In the sorted step-down, it is the largest term up to the test's place. Every
 * p-value at or below its own is up to there, and equal ones have the same term, so
 * the largest term of those is the same number without sorting.
 *
 * @param const double *p_values
 *   The p-values of every test.
 * @param size_t count
 *   The number of tests.
 * @param double p_value
 *   The p-value of the test to adjust.
 *
 * @return double
 *   The adjusted p-value, from 0 to 1.
 */
static double holm_adjusted_p_value(const double *p_values, size_t count, double p_value) {
  double largest_term = 0.0;
  for (size_t i = 0; i < count; i++) {
    if (p_values[i] <= p_value) {
      const double term = holm_term(p_values, count, p_values[i]);
      largest_term = (term > largest_term) ? term : largest_term;
    }
  }
  return (largest_term > 1.0) ? 1.0 : largest_term;
}

/**
 * Says whether every value is a probability, from 0 to 1.
 *
 * @param const double *values
 *   The values.
 * @param size_t count
 *   Their number.
 *
 * @return int
 *   1 when all are, otherwise 0; a NaN is none.
 */
static int are_probabilities(const double *values, size_t count) {
  for (size_t i = 0; i < count; i++) {
    const int is_probability = (values[i] >= 0.0) && (values[i] <= 1.0);
    if (is_probability == 0) {
      return 0;
    }
  }
  return 1;
}

/** {@inheritdoc} */
int stats_holm_adjust(const double *p_values, double *adjusted_out, size_t count) {
  if (count == 0) {
    return 0;
  }
  if ((p_values == NULL) || (adjusted_out == NULL)) {
    return 1;
  }
  if (!are_probabilities(p_values, count)) {
    return 1;
  }
  for (size_t i = 0; i < count; i++) {
    adjusted_out[i] = holm_adjusted_p_value(p_values, count, p_values[i]);
  }
  return 0;
}

/**
 * The z of the Wilson interval's 95% confidence: the standard normal's
 * two-sided 97.5% quantile, 1.959963984540054, the value the 95%
 * interval tables cite.
 */
#define WILSON_Z 1.959963984540054

/**
 * The z^2 in the formulas of the Wilson interval.
 */
#define WILSON_Z_SQUARED (WILSON_Z * WILSON_Z)

/**
 * Gives the denominator of both parts of Wilson's interval: 1 + z^2/n.
 *
 * @param double trials
 *   The number of trials, n.
 *
 * @return double
 *   The denominator.
 */
static double wilson_denominator(double trials) {
  const double correction = WILSON_Z_SQUARED / trials;
  return 1.0 + correction;
}

/**
 * Gives the center of Wilson's interval (Wilson 1927):
 *   center = (p + z^2/(2n)) / (1 + z^2/n)
 *
 * @param double proportion
 *   The observed proportion, p.
 * @param double trials
 *   The number of trials, n.
 *
 * @return double
 *   The center.
 */
static double wilson_center(double proportion, double trials) {
  const double correction = WILSON_Z_SQUARED / trials;
  const double half_correction = correction / 2.0;
  const double numerator = proportion + half_correction;
  const double denominator = wilson_denominator(trials);
  return numerator / denominator;
}

/**
 * Gives the half-width of Wilson's interval (Wilson 1927):
 *   half-width = (z / (1 + z^2/n)) * sqrt(p(1 - p)/n + z^2/(4n^2))
 *
 * @param double proportion
 *   The observed proportion, p.
 * @param double trials
 *   The number of trials, n.
 *
 * @return double
 *   The half-width.
 */
static double wilson_half_width(double proportion, double trials) {
  // The variance of the proportion: p(1 - p)/n.
  const double other_proportion = 1.0 - proportion;
  const double variance_of_one_trial = proportion * other_proportion;
  const double variance = variance_of_one_trial / trials;

  // What Wilson adds to it: z^2/(4n^2).
  const double trials_squared = trials * trials;
  const double correction_divisor = 4.0 * trials_squared;
  const double correction = WILSON_Z_SQUARED / correction_divisor;

  const double corrected_variance = variance + correction;
  const double standard_error = sqrt(corrected_variance);
  const double denominator = wilson_denominator(trials);
  const double factor = WILSON_Z / denominator;
  return factor * standard_error;
}

/** {@inheritdoc} */
int stats_wilson_interval(size_t successes, size_t trials, double *ci_low_out, double *ci_high_out) {
  if ((ci_low_out == NULL) || (ci_high_out == NULL)) {
    return 1;
  }
  if ((trials == 0) || (successes > trials)) {
    return 1;
  }
  const double proportion = (double)successes / (double)trials;
  const double center = wilson_center(proportion, (double)trials);
  const double half_width = wilson_half_width(proportion, (double)trials);
  const double low = center - half_width;
  const double high = center + half_width;

  // Without a success, or with successes only, one end is exactly 0 or 1, and rounding
  // would leave it a last bit beside that.
  *ci_low_out = (successes == 0) ? 0.0 : low;

  // With many trials and few failures, rounding can lift the upper end over 1. The lower
  // end can't fall below 0: with a success, it is at least 6% of the center.
  *ci_high_out = (successes == trials) ? 1.0 : fmin(high, 1.0);
  return 0;
}

/**
 * The bit of a double that says that the number is negative.
 */
static const uint64_t sign_bit = UINT64_C(1) << 63;

/**
 * The place of a number in the order of all doubles.
 *
 * The bits of a double, read as a whole number, grow with it when it is
 * positive, and shrink when it is negative. So the negative ones are turned
 * round, and the positive ones are put above them. -0 comes right before 0.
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
 * The number at a place in the order of all doubles: place_of_value() backwards.
 *
 * @param uint64_t place
 *   The place.
 *
 * @return double
 *   The number.
 */
static double value_at_place(uint64_t place) {
  const uint64_t bits = ((place & sign_bit) != 0) ? (place & ~sign_bit) : ~place;
  double value = 0.0;
  memcpy(&value, &bits, sizeof(value));
  return value;
}

/**
 * Counts the values up to a place in the order of all doubles.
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
    const uint64_t place = place_of_value(values[i]);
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
 * Finds the places of the smallest and the largest value.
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
    const uint64_t place = place_of_value(values[i]);
    range.lowest = (place < range.lowest) ? place : range.lowest;
    range.highest = (place > range.highest) ? place : range.highest;
  }
  return range;
}

/**
 * Says whether the smallest and the largest value are finite, so that every value
 * between them is: the infinities and the NaNs stand at the two ends of the order.
 *
 * @param struct place_range range
 *   The range.
 *
 * @return int
 *   1 when all are finite, otherwise 0.
 */
static int is_range_finite(struct place_range range) {
  const double smallest = value_at_place(range.lowest);
  const double largest = value_at_place(range.highest);
  return (isfinite(smallest) != 0) && (isfinite(largest) != 0);
}

/**
 * Gives the rank of a percentile: percent * count / 100, rounded up (definition 1 of
 * Hyndman and Fan, 1996).
 *
 * @param size_t count
 *   The number of values.
 * @param size_t percent
 *   The percentile, from 1 to 100.
 *
 * @return size_t
 *   The rank, from 1 to count.
 */
static size_t percentile_rank(size_t count, size_t percent) {
  // The hundreds and the rest are counted apart: percent * count may not fit.
  const size_t rank_of_hundreds = (count / 100) * percent;
  const size_t rank_of_rest = ((count % 100) * percent + 99) / 100;
  return rank_of_hundreds + rank_of_rest;
}

/**
 * Finds the value of a rank: it is at the first place that has as many values up to it.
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
    const uint64_t middle = lowest + (highest - lowest) / 2;
    const size_t found = count_values_up_to(values, count, middle);
    if (found >= rank) {
      highest = middle;
    } else {
      lowest = middle + 1;
    }
  }
  return value_at_place(lowest);
}

/** {@inheritdoc} */
int stats_percentile(const double *values, size_t count, size_t percent, double *percentile_out) {
  if (values == NULL || percentile_out == NULL || count == 0) {
    return 1;
  }
  if (percent < 1 || percent > 100) {
    return 1;
  }
  const struct place_range range = find_place_range(values, count);
  if (!is_range_finite(range)) {
    return 1;
  }
  const size_t rank = percentile_rank(count, percent);
  *percentile_out = find_value_of_rank(values, count, rank, range);
  return 0;
}

/**
 * Gives how far below the observed value a tie can be.
 *
 * @param double observed
 *   The observed value.
 * @param double tie_tolerance
 *   The tolerance, for a value of the size 1 or less.
 *
 * @return double
 *   The largest distance of a tie. 0 for an infinite value, which has no neighbours.
 */
static double tie_distance(double observed, double tie_tolerance) {
  if (!isfinite(observed)) {
    return 0.0;
  }
  const double size_of_observed = fabs(observed);
  return tie_tolerance * fmax(1.0, size_of_observed);
}

/**
 * Says whether a simulated value counts as at or above the observed one.
 *
 * @param double simulated
 *   The simulated value.
 * @param double observed
 *   The observed value.
 * @param double largest_distance
 *   How far below the observed value a tie can be.
 *
 * @return int
 *   1 when it does, otherwise 0; a NaN never does.
 */
static int is_at_or_above(double simulated, double observed, double largest_distance) {
  // The difference of two close numbers is exact, so it is compared, and not a limit
  // that would be rounded.
  const double distance = observed - simulated;
  return (simulated >= observed) || (distance <= largest_distance);
}

/** {@inheritdoc} */
double stats_monte_carlo_p_value(double observed, const double *simulated, size_t count, double tie_tolerance) {
  if ((simulated == NULL) || (isnan(observed) != 0)) {
    return NAN;
  }
  if (!is_finite_non_negative(tie_tolerance)) {
    return NAN;
  }
  const double largest_distance = tie_distance(observed, tie_tolerance);
  size_t at_or_above = 0;
  for (size_t i = 0; i < count; i++) {
    if (is_at_or_above(simulated[i], observed, largest_distance)) {
      at_or_above++;
    }
  }

  // The observed value counts as one of the results, so the p-value is never 0
  // (Phipson and Smyth, 2010, section 4).
  const double results_at_or_above = 1.0 + (double)at_or_above;
  const double results = 1.0 + (double)count;
  return results_at_or_above / results;
}
