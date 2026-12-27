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
 * Find the greatest common divisor of two numbers with Euclid's algorithm.
 *
 * @param size_t first
 *   The one number.
 * @param size_t second
 *   The other number.
 *
 * @return size_t
 *   The greatest common divisor; the other number when one of them is 0.
 */
static size_t greatest_common_divisor(size_t first, size_t second) {
  size_t divisor = first;
  size_t rest = second;
  while (rest != 0) {
    size_t next_rest = divisor % rest;
    divisor = rest;
    rest = next_rest;
  }
  return divisor;
}

/**
 * Give the smaller one of two numbers.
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
 * Multiply a number by a fraction, when the result is a whole number.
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
  size_t shared_divisor = greatest_common_divisor(value, denominator);
  size_t reduced_value = value / shared_divisor;
  size_t reduced_denominator = denominator / shared_divisor;
  size_t reduced_numerator = numerator / reduced_denominator;
  if (reduced_value > (SIZE_MAX / reduced_numerator)) {
    return 0;
  }
  return reduced_value * reduced_numerator;
}

/** {@inheritdoc} */
size_t stats_combinations(size_t item_count, size_t chosen_count) {
  if (chosen_count > item_count) {
    return 0;
  }

  // C(n, k) and C(n, n - k) are the same number, and the smaller one of k and n - k
  // takes fewer steps: each step at least doubles the result then.
  size_t left_count = item_count - chosen_count;
  size_t step_count = smaller_size(chosen_count, left_count);
  size_t combinations = 1;
  for (size_t i = 1; i <= step_count; i++) {
    // C(m, i) = C(m - 1, i - 1) * m / i. The last m is n.
    size_t m = item_count - step_count + i;
    combinations = multiply_by_fraction(combinations, m, i);

    // It doesn't fit in a size_t, and the larger C(n, k) doesn't either.
    if (combinations == 0) {
      return 0;
    }
  }
  return combinations;
}

/**
 * Tell whether a number is finite and not negative.
 *
 * @param double value
 *   The number.
 *
 * @return int
 *   1 when it is, otherwise 0.
 */
static int is_finite_non_negative(double value) {
  return isfinite(value) && value >= 0.0;
}

/**
 * Give the term of one bin in Pearson's sum: (O - E)^2 / E.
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
  double deviation = observed_count - expected_count;
  double squared_deviation = deviation * deviation;
  return squared_deviation / expected_count;
}

/** {@inheritdoc} */
double stats_chi_square(const double *observed, const double *expected, size_t count) {
  if (count == 0) {
    return 0.0;
  }

  // The 0 of a perfect fit would hide the caller's mistake.
  if (observed == NULL || expected == NULL) {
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
 * Give Holm's term of a p-value w: w times the number of p-values at or above it.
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
  size_t below = count_p_values_below(p_values, count, p_value);
  size_t at_or_above = count - below;
  return (double)at_or_above * p_value;
}

/**
 * Write the term of every test.
 *
 * @param const double *p_values
 *   The p-values.
 * @param size_t count
 *   The number of tests.
 * @param double *terms_out
 *   Receives the terms, in the order of the p-values.
 */
static void write_holm_terms(const double *p_values, size_t count, double *terms_out) {
  for (size_t i = 0; i < count; i++) {
    terms_out[i] = holm_term(p_values, count, p_values[i]);
  }
}

/**
 * Find the largest term of the p-values at or below one of them.
 *
 * @param const double *p_values
 *   The p-values of every test.
 * @param const double *terms
 *   The term of each one, at least 0.
 * @param size_t count
 *   The number of tests.
 * @param double p_value
 *   The largest p-value whose term counts.
 *
 * @return double
 *   The largest term.
 */
static double largest_term_up_to(const double *p_values, const double *terms, size_t count, double p_value) {
  double largest_term = 0.0;
  for (size_t i = 0; i < count; i++) {
    if (p_values[i] <= p_value && terms[i] > largest_term) {
      largest_term = terms[i];
    }
  }
  return largest_term;
}

/**
 * Replace the term of every test by its adjusted p-value.
 *
 * In the sorted step-down, that is the largest term up to the test's place, and at most
 * 1. Every p-value at or below its own is up to there, and equal ones have the same
 * term, so no sorting is needed. The order doesn't matter either: a term that is replaced
 * already is the largest of a part of the same terms.
 *
 * @param const double *p_values
 *   The p-values.
 * @param double *terms
 *   The terms, which become the adjusted p-values.
 * @param size_t count
 *   The number of tests.
 */
static void adjust_holm_terms(const double *p_values, double *terms, size_t count) {
  for (size_t i = 0; i < count; i++) {
    double largest_term = largest_term_up_to(p_values, terms, count, p_values[i]);
    terms[i] = fmin(largest_term, 1.0);
  }
}

/**
 * Tell whether a number is a probability, from 0 to 1.
 *
 * @param double value
 *   The number.
 *
 * @return int
 *   1 when it is, otherwise 0; a NaN is none.
 */
static int is_probability(double value) {
  return value >= 0.0 && value <= 1.0;
}

/**
 * Tell whether every value is a probability.
 *
 * @param const double *values
 *   The values.
 * @param size_t count
 *   Their number.
 *
 * @return int
 *   1 when all are, otherwise 0.
 */
static int are_probabilities(const double *values, size_t count) {
  for (size_t i = 0; i < count; i++) {
    if (!is_probability(values[i])) {
      return 0;
    }
  }
  return 1;
}

/**
 * Tell whether an address is the place of one of the values.
 *
 * @param const double *values
 *   The values.
 * @param size_t count
 *   Their number.
 * @param const double *address
 *   The address.
 *
 * @return int
 *   1 when it is, otherwise 0.
 */
static int array_holds_address(const double *values, size_t count, const double *address) {
  // C allows < and > only inside one array, but == between any two addresses.
  for (size_t i = 0; i < count; i++) {
    if (&values[i] == address) {
      return 1;
    }
  }
  return 0;
}

/**
 * Tell whether two arrays share a place: then one of them starts inside the other.
 *
 * @param const double *first
 *   The one array.
 * @param const double *second
 *   The other array.
 * @param size_t count
 *   The number of values in each.
 *
 * @return int
 *   1 when they do, otherwise 0.
 */
static int arrays_overlap(const double *first, const double *second, size_t count) {
  return array_holds_address(first, count, second) || array_holds_address(second, count, first);
}

/** {@inheritdoc} */
int stats_holm_adjust(const double *p_values, size_t count, double *adjusted_out) {
  if (count == 0) {
    return 0;
  }
  if (p_values == NULL || adjusted_out == NULL) {
    return 1;
  }

  // Each result needs all p-values, so none of them may be written over.
  if (arrays_overlap(p_values, adjusted_out, count)) {
    return 1;
  }
  if (!are_probabilities(p_values, count)) {
    return 1;
  }
  write_holm_terms(p_values, count, adjusted_out);
  adjust_holm_terms(p_values, adjusted_out, count);
  return 0;
}

/**
 * The z of the Wilson interval at 95% confidence: the 97.5% quantile of the normal
 * distribution, which leaves 2.5% on each side.
 */
#define WILSON_Z_95 1.959963984540054

/**
 * The z^2 in the formulas of the Wilson interval.
 */
#define WILSON_Z_95_SQUARED (WILSON_Z_95 * WILSON_Z_95)

/**
 * Give the correction that both parts of Wilson's interval have: z^2/n.
 *
 * @param double trials
 *   The number of trials, n.
 *
 * @return double
 *   The correction.
 */
static double wilson_correction(double trials) {
  return WILSON_Z_95_SQUARED / trials;
}

/**
 * Give the denominator of both parts of Wilson's interval: 1 + z^2/n.
 *
 * @param double trials
 *   The number of trials, n.
 *
 * @return double
 *   The denominator.
 */
static double wilson_denominator(double trials) {
  double correction = wilson_correction(trials);
  return 1.0 + correction;
}

/**
 * Give the center of Wilson's interval (Wilson 1927):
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
  double correction = wilson_correction(trials);
  double half_correction = correction / 2.0;
  double numerator = proportion + half_correction;
  double denominator = wilson_denominator(trials);
  return numerator / denominator;
}

/**
 * Give the half-width of Wilson's interval (Wilson 1927):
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
  double other_proportion = 1.0 - proportion;
  double variance_of_one_trial = proportion * other_proportion;
  double variance = variance_of_one_trial / trials;

  // What Wilson adds to it: z^2/(4n^2).
  double trials_squared = trials * trials;
  double added_variance_divisor = 4.0 * trials_squared;
  double added_variance = WILSON_Z_95_SQUARED / added_variance_divisor;

  double corrected_variance = variance + added_variance;
  double standard_error = sqrt(corrected_variance);
  double denominator = wilson_denominator(trials);
  double factor = WILSON_Z_95 / denominator;
  return factor * standard_error;
}

/** {@inheritdoc} */
int stats_wilson_interval(size_t successes, size_t trials, double *low_out, double *high_out) {
  if (low_out == NULL || high_out == NULL || low_out == high_out) {
    return 1;
  }
  if (trials == 0 || successes > trials) {
    return 1;
  }
  double proportion = (double)successes / (double)trials;
  double center = wilson_center(proportion, (double)trials);
  double half_width = wilson_half_width(proportion, (double)trials);
  double low = center - half_width;
  double high = center + half_width;

  // Without a success, or with successes only, one end is exactly 0 or 1, and rounding
  // would leave it a last bit beside that.
  *low_out = (successes == 0) ? 0.0 : low;

  // With many trials and few failures, rounding can lift the upper end over 1. The lower
  // end can't fall below 0: with a success, it is at least 6% of the center.
  *high_out = (successes == trials) ? 1.0 : fmin(high, 1.0);
  return 0;
}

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
 * @return int
 *   1 when all are finite, otherwise 0.
 */
static int is_range_finite(struct place_range range) {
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
  if (percent < 0.0 || percent > 100.0) {
    return 0;
  }
  double thousandths = round(percent * THOUSANDTHS_OF_ONE_PERCENT);

  // Most decimals aren't exact in a double. But the nearest double to one with three
  // decimals is what this division gives, so any other number has more of them. A NaN is
  // equal to nothing.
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
 * Find the value of a rank. It is at the first place with at least `rank` values up to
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

/** {@inheritdoc} */
int stats_percentile(const double *values, size_t count, double percent, double *percentile_out) {
  if (values == NULL || percentile_out == NULL || count == 0) {
    return 1;
  }
  uint64_t thousandths = percent_in_thousandths(percent);
  if (thousandths == 0) {
    return 1;
  }
  struct place_range range = find_place_range(values, count);
  if (!is_range_finite(range)) {
    return 1;
  }
  size_t rank = percentile_rank(count, thousandths);
  *percentile_out = find_value_of_rank(values, count, rank, range);
  return 0;
}

/**
 * Give how far below the observed value a tie can be.
 *
 * @param double observed
 *   The observed value.
 * @param double tie_tolerance
 *   The tolerance, for a value of the size 1 or less.
 *
 * @return double
 *   The largest distance of a tie; infinite when it doesn't fit in a double. 0 for an
 *   infinite value, which has no neighbours.
 */
static double tie_distance(double observed, double tie_tolerance) {
  if (!isfinite(observed)) {
    return 0.0;
  }
  double size_of_observed = fabs(observed);
  return tie_tolerance * fmax(1.0, size_of_observed);
}

/**
 * Tell whether a simulated value is above the observed one, equal to it, or a tie a
 * little below it.
 *
 * @param double simulated
 *   The simulated value.
 * @param double observed
 *   The observed value.
 * @param double largest_distance
 *   How far below the observed value a tie can be.
 *
 * @return int
 *   1 when it is, otherwise 0.
 */
static int is_above_or_tied(double simulated, double observed, double largest_distance) {
  // The difference of two close numbers is exact, so it is compared, and not a limit
  // that would be rounded.
  double distance = observed - simulated;
  return simulated >= observed || distance <= largest_distance;
}

/**
 * Count the simulated values at or above the observed one, and the ties.
 *
 * @param const double *simulated
 *   The simulated values.
 * @param size_t count
 *   Their number.
 * @param double observed
 *   The observed value.
 * @param double largest_distance
 *   How far below the observed value a tie can be.
 *
 * @return size_t
 *   The number of those values.
 */
static size_t count_at_or_above(const double *simulated, size_t count, double observed, double largest_distance) {
  size_t at_or_above = 0;
  for (size_t i = 0; i < count; i++) {
    if (is_above_or_tied(simulated[i], observed, largest_distance)) {
      at_or_above++;
    }
  }
  return at_or_above;
}

/**
 * Tell whether one of the values is a NaN.
 *
 * @param const double *values
 *   The values.
 * @param size_t count
 *   Their number.
 *
 * @return int
 *   1 when one is, otherwise 0.
 */
static int array_holds_nan(const double *values, size_t count) {
  for (size_t i = 0; i < count; i++) {
    if (isnan(values[i])) {
      return 1;
    }
  }
  return 0;
}

/** {@inheritdoc} */
double stats_monte_carlo_p_value(double observed, const double *simulated, size_t count, double tie_tolerance) {
  if (simulated == NULL && count > 0) {
    return NAN;
  }

  // A simulation without a result is no evidence, and to count it as below the observed
  // value would make the p-value smaller.
  if (isnan(observed) || array_holds_nan(simulated, count)) {
    return NAN;
  }
  if (!is_finite_non_negative(tie_tolerance)) {
    return NAN;
  }
  double largest_distance = tie_distance(observed, tie_tolerance);
  if (!isfinite(largest_distance)) {
    return NAN;
  }
  size_t at_or_above = count_at_or_above(simulated, count, observed, largest_distance);

  // The observed value counts as one of the results, so the p-value is never 0
  // (Phipson and Smyth, 2010, section 4).
  double results_at_or_above = 1.0 + (double)at_or_above;
  double results = 1.0 + (double)count;
  return results_at_or_above / results;
}
