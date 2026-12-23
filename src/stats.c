/**
 * @file stats.c
 * @brief The exact statistics helpers: binomial coefficients, the
 * chi-square statistic, Holm's procedure, the Wilson score interval,
 * percentiles and p-values from simulations.
 *
 * The combinatorics compute C(n, k) as the product of (n - s + i) / i for i
 * up to s, the smaller of k and n - k, each step reduced
 * by the gcd so its product is the next running value itself and is
 * checked before it is formed; the chi-square statistic sums the bins'
 * squared deviations over their expected counts, Pearson's form, and
 * gives NAN for invalid input;
 * Holm's procedure gives each test's adjusted p-value as the largest
 * term of the sorted step-down over the p-values at or below its own,
 * capped at 1; the Wilson score interval is the formula's center
 * +/- half-width at the 95% normal quantile, both ends clamped to
 * [0, 1]; the percentile is the value of the nearest rank, found by
 * counting instead of sorting; and the p-value counts the simulated
 * values at or above the observed one. Tested with the known answers of
 * tests/.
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

/** {@inheritdoc} */
size_t stats_combinations(size_t n, size_t k) {
  // k > n has no combinations: the standard convention gives 0.
  if (k > n) {
    return 0;
  }

  // C(n, k) and C(n, n - k) are the same number: count to the smaller of the
  // two. The running value at least doubles with each step then, so the loop
  // ends early, with the result or because it does not fit.
  size_t steps = k;
  if (steps > n - k) {
    steps = n - k;
  }

  // The running value: C(n - steps + i, i) after step i, starting at
  // 1 = C(n - steps, 0).
  size_t result = 1;

  // C(n, k) is the product of (n - steps + i) / i. Each step is exact, and its
  // product is checked before it is formed.
  for (size_t i = 1; i <= steps; i++) {
    // The step's factor, the identity C(m, i) = C(m - 1, i - 1) * m / i:
    // result * factor is a multiple of i, so the step's value is
    // result * factor / i, the next running value.
    size_t factor = n - steps + i;

    // Reduce before multiplying, so the product is the next running
    // value itself, at most C(n, k), and never the oversized result *
    // factor: with g = gcd(result, i), result / g is exact, and so is
    // factor / (i / g), because i divides result * factor and the two
    // reduced parts share no factor.
    size_t shared_factor = greatest_common_divisor(result, i);
    size_t reduced_result = result / shared_factor;
    size_t reduced_divisor = i / shared_factor;
    size_t reduced_factor = factor / reduced_divisor;

    // Check the product before forming it: if reduced_result exceeds
    // SIZE_MAX / reduced_factor, the next running value does not fit in
    // size_t, and neither does C(n, k), which the running values grow to.
    if (reduced_result > (SIZE_MAX / reduced_factor)) {
      return 0;
    }

    // The next running value, C(n - steps + i, i): it fits, by the check.
    result = reduced_result * reduced_factor;
  }

  return result;
}

/**
 * Whether a bin's counts are invalid for the chi-square statistic: a
 * count below 0 is not a count, and a non-finite count is not a number
 * the statistic can use, so either count below 0 or not finite makes
 * the bin invalid.
 *
 * @param double observed_count
 *   The bin's observed count.
 * @param double expected_count
 *   The bin's expected count.
 *
 * @return int
 *   1 when either count is below 0 or not finite, otherwise 0.
 */
static int chi_square_bin_has_invalid_counts(double observed_count, double expected_count) {
  if ((!isfinite(observed_count)) || (observed_count < 0.0) || (!isfinite(expected_count)) || (expected_count < 0.0)) {
    return 1;
  }
  return 0;
}

/** {@inheritdoc} */
double stats_chi_square(const double *observed, const double *expected, size_t count) {
  // No bins: the empty sum, 0, whatever the arrays.
  if (count == 0) {
    return 0.0;
  }

  // A NULL array with bins to read is invalid input: the perfect fit's
  // 0 would let a caller's bug read as a valid result, so give NAN.
  if ((observed == NULL) || (expected == NULL)) {
    return NAN;
  }

  // The two findings of the pass: an invalid bin, a negative or
  // non-finite count, and an infinite bin, an expected count of 0 with
  // an observed one above 0.
  int invalid_bin = 0;
  int infinite_bin = 0;

  // The running statistic.
  double statistic = 0.0;

  // One pass over the bins: every bin is checked, wherever the invalid
  // count is, so an empty bin cannot hide later invalid input. A flagged
  // bin goes on uncounted, and the findings decide the result after the
  // loop.
  for (size_t i = 0; i < count; i++) {
    // The bin's counts.
    double observed_count = observed[i];
    double expected_count = expected[i];

    // A count below 0 is not a count, and a non-finite count is not a
    // number the statistic can use: flag the bin as invalid and go on.
    if (chi_square_bin_has_invalid_counts(observed_count, expected_count)) {
      invalid_bin = 1;
      continue;
    }

    // A bin with no expected count: an observed count above 0 is the
    // formula's own limit, so flag the bin as infinite and go on; an
    // observed count of 0 contributes nothing, an empty category.
    if (expected_count == 0.0) {
      if (observed_count > 0.0) {
        infinite_bin = 1;
      }
      continue;
    }

    // The squared deviation, then the term (Pearson's form).
    double deviation = observed_count - expected_count;
    double squared_deviation = deviation * deviation;
    double term = squared_deviation / expected_count;

    // The sum so far.
    statistic = statistic + term;
  }

  // An invalid bin wins wherever it is: NAN, never the perfect fit's 0,
  // and never an infinite bin's INFINITY.
  if (invalid_bin != 0) {
    return NAN;
  }

  // An infinite bin: the statistic is INFINITY, the formula's own limit.
  if (infinite_bin != 0) {
    return INFINITY;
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
 * Find Holm's largest term among the p-values at or below one test's p-value.
 *
 * The term of such a p-value w is w * (count - k), k the number of p-values
 * strictly below w. The largest is the test's adjustment before the cap. This
 * is the value of the sorted step-down, p~(i) = max over j <= i of
 * (count - j + 1) * p(j), because the largest term at a value's first sorted
 * position is the one that carries for its whole group; equal p-values carry
 * the same term.
 *
 * @param const double *p_values
 *   The p-values of every test.
 * @param size_t count
 *   The number of tests.
 * @param double p_value
 *   The p-value of the test being adjusted.
 *
 * @return double
 *   The largest term, at least 0.
 */
static double holm_largest_term(const double *p_values, size_t count, double p_value) {
  // The starting 0 is safe: every term is at least 0, and this test's own
  // p-value always carries one.
  double largest_term = 0.0;
  for (size_t i = 0; i < count; i++) {
    double other_p_value = p_values[i];

    // A p-value above this test's carries no term.
    if (other_p_value > p_value) {
      continue;
    }

    // The term: the p-value times the number of p-values at or above it,
    // itself among them.
    size_t below = count_p_values_below(p_values, count, other_p_value);
    size_t multiplier = count - below;
    double term = (double)multiplier * other_p_value;
    if (term > largest_term) {
      largest_term = term;
    }
  }
  return largest_term;
}

/** {@inheritdoc} */
int stats_holm_adjust(const double *p_values, double *adjusted_out, size_t count) {
  // No tests: nothing to adjust, nothing written, success.
  if (count == 0) {
    return 0;
  }

  // With nowhere to write the result, there is nothing to do but refuse.
  if (adjusted_out == NULL) {
    return 1;
  }

  // A NULL array with tests to read is a caller's bug, not an empty
  // adjustment, so refuse it.
  if (p_values == NULL) {
    return 1;
  }

  // Validate first: every p-value must be a probability, inside [0, 1]
  // and finite. NaN fails every comparison, so the check asks for the
  // closed interval, which refuses NaN too.
  for (size_t i = 0; i < count; i++) {
    double p_value = p_values[i];
    if (!((p_value >= 0.0) && (p_value <= 1.0))) {
      return 1;
    }
  }

  // One adjusted p-value per test, in the input's order.
  for (size_t i = 0; i < count; i++) {
    // This test's p-value: the adjustment takes the p-values at most it.
    double p_value = p_values[i];

    double largest_term = holm_largest_term(p_values, count, p_value);

    // The cap: an adjusted p-value is a p-value, never above 1.
    double adjusted_p_value = largest_term;
    if (adjusted_p_value > 1.0) {
      adjusted_p_value = 1.0;
    }

    adjusted_out[i] = adjusted_p_value;
  }

  return 0;
}

/**
 * The z of the Wilson interval's 95% confidence: the standard normal's
 * two-sided 97.5% quantile, 1.959963984540054, the value the 95%
 * interval tables cite.
 */
#define WILSON_Z_95 1.959963984540054

/**
 * The Wilson interval's center, the formula's first part (Wilson 1927):
 *   center = (p + z^2/(2n)) / (1 + z^2/n)
 * with p the observed proportion k/n, n the trials and z the 95% normal
 * quantile, WILSON_Z_95.
 *
 * @param double proportion
 *   The observed proportion, k/n.
 * @param double trials_as_double
 *   The number of trials, n, as a double.
 *
 * @return double
 *   The center.
 */
static double wilson_center(double proportion, double trials_as_double) {
  // The z^2 over n and the formula's denominator, 1 + z^2/n.
  double z_squared = WILSON_Z_95 * WILSON_Z_95;
  double z_squared_over_n = z_squared / trials_as_double;
  double denominator = 1.0 + z_squared_over_n;

  // The center: the proportion plus half of z^2/n, over the denominator.
  double z_squared_over_2n = z_squared_over_n / 2.0;
  double center_numerator = proportion + z_squared_over_2n;
  double center = center_numerator / denominator;
  return center;
}

/**
 * The Wilson interval's half-width, the formula's second part (Wilson
 * 1927):
 *   half-width = (z / (1 + z^2/n)) * sqrt(p(1 - p)/n + z^2/(4n^2))
 * with p the observed proportion k/n, n the trials and z the 95% normal
 * quantile, WILSON_Z_95.
 *
 * @param double proportion
 *   The observed proportion, k/n.
 * @param double trials_as_double
 *   The number of trials, n, as a double.
 *
 * @return double
 *   The half-width.
 */
static double wilson_half_width(double proportion, double trials_as_double) {
  // The z^2 over n and the formula's denominator, 1 + z^2/n.
  double z_squared = WILSON_Z_95 * WILSON_Z_95;
  double z_squared_over_n = z_squared / trials_as_double;
  double denominator = 1.0 + z_squared_over_n;

  // The variance term, p(1 - p)/n, then z^2/(4n^2): their sum is the
  // square root's inside.
  double complement = 1.0 - proportion;
  double variance_numerator = proportion * complement;
  double variance_term = variance_numerator / trials_as_double;
  double n_squared = trials_as_double * trials_as_double;
  double four_n_squared = 4.0 * n_squared;
  double z_squared_over_4n_squared = z_squared / four_n_squared;
  double inside_root = variance_term + z_squared_over_4n_squared;

  // The half-width: z over the denominator, times the root of the sum.
  double root = sqrt(inside_root);
  double z_over_denominator = WILSON_Z_95 / denominator;
  double half_width = z_over_denominator * root;
  return half_width;
}

/**
 * The clamp of one Wilson end to [0, 1]: the interval of a proportion
 * lies inside [0, 1], and at the edges the formula's own ends are 0 and
 * 1 up to rounding, a last bit outside; the clamp keeps the end exactly
 * inside the range.
 *
 * @param double value
 *   The interval's end.
 *
 * @return double
 *   The end: 0 when below 0, 1 when above 1, itself otherwise.
 */
static double wilson_clamp_to_unit_interval(double value) {
  if (value < 0.0) {
    return 0.0;
  }
  if (value > 1.0) {
    return 1.0;
  }
  return value;
}

/** {@inheritdoc} */
int stats_wilson_interval(size_t successes, size_t trials, double *ci_low_out, double *ci_high_out) {
  // With nowhere to write the result, there is nothing to do but refuse.
  if ((ci_low_out == NULL) || (ci_high_out == NULL)) {
    return 1;
  }

  // No trials leaves the proportion undefined, and the interval with it.
  if (trials == 0) {
    return 1;
  }

  // More successes than trials is not a count.
  if (successes > trials) {
    return 1;
  }

  // The Wilson score interval (Wilson 1927): the observed proportion
  // k/n, then the formula's center and half-width, each in its own
  // helper; the interval is center +/- half-width, both ends clamped to
  // [0, 1].
  double trials_as_double = (double)trials;

  // The observed proportion, k/n.
  double proportion = (double)successes / trials_as_double;

  // The formula's two parts.
  double center = wilson_center(proportion, trials_as_double);
  double half_width = wilson_half_width(proportion, trials_as_double);

  // The interval's ends: the center minus and plus the half-width.
  double ci_low = center - half_width;
  double ci_high = center + half_width;

  // The clamp to [0, 1], one end at a time.
  ci_low = wilson_clamp_to_unit_interval(ci_low);
  ci_high = wilson_clamp_to_unit_interval(ci_high);

  // The edges' exact ends: with no successes the lower end is 0, and
  // with all the successes the upper end is 1. These are the formula's
  // own exact values there, set directly, not a second clamp: rounding
  // leaves a last bit on either side of 0 and 1 at the edges, and the
  // clamp fixes only the side outside [0, 1].
  if (successes == 0) {
    ci_low = 0.0;
  }
  if (successes == trials) {
    ci_high = 1.0;
  }

  *ci_low_out = ci_low;
  *ci_high_out = ci_high;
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
 * @param double value
 *   The number; it must be finite.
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
    found += (place <= last_place) ? 1 : 0;
  }
  return found;
}

/** {@inheritdoc} */
int stats_percentile(const double *values, size_t count, size_t percent, double *percentile_out) {
  if (values == NULL || percentile_out == NULL || count == 0) {
    return 1;
  }
  if (percent < 1 || percent > 100) {
    return 1;
  }

  // The places of the smallest and the largest value.
  uint64_t lowest = UINT64_MAX;
  uint64_t highest = 0;
  for (size_t i = 0; i < count; i++) {
    if (isfinite(values[i]) == 0) {
      return 1;
    }
    const uint64_t place = place_of_value(values[i]);
    lowest = (place < lowest) ? place : lowest;
    highest = (place > highest) ? place : highest;
  }

  // The rank: percent * count / 100, rounded up (definition 1 of Hyndman and
  // Fan, 1996). The hundreds and the rest are counted apart, because percent *
  // count could be too large for a size_t.
  const size_t rank_of_hundreds = (count / 100) * percent;
  const size_t rank_of_rest = ((count % 100) * percent + 99) / 100;
  const size_t rank = rank_of_hundreds + rank_of_rest;

  // The value of this rank is at the first place that has that many values up to
  // it. Each round halves the places that are left, so 64 rounds are enough.
  while (lowest < highest) {
    const uint64_t middle = lowest + (highest - lowest) / 2;
    const size_t found = count_values_up_to(values, count, middle);
    if (found >= rank) {
      highest = middle;
    } else {
      lowest = middle + 1;
    }
  }
  *percentile_out = value_at_place(lowest);
  return 0;
}

/** {@inheritdoc} */
double stats_monte_carlo_p_value(double observed, const double *simulated, size_t count, double tie_tolerance) {
  if (simulated == NULL || isnan(observed) != 0) {
    return NAN;
  }
  if (isfinite(tie_tolerance) == 0 || tie_tolerance < 0.0) {
    return NAN;
  }

  // How far below the observed value a tie can be. An infinite value has no
  // neighbours.
  const double size_of_observed = fabs(observed);
  double largest_distance = 0.0;
  if (isfinite(observed) != 0) {
    largest_distance = tie_tolerance * fmax(1.0, size_of_observed);
  }

  // The difference of two close numbers is exact, so it is compared, and not a
  // limit that would be rounded. A simulated NaN is on neither side.
  size_t at_or_above = 0;
  for (size_t i = 0; i < count; i++) {
    const double distance = observed - simulated[i];
    if (simulated[i] >= observed || distance <= largest_distance) {
      at_or_above++;
    }
  }

  // The observed value counts as one of the results, so the p-value is never 0
  // (Phipson and Smyth, 2010, section 4).
  return (1.0 + (double)at_or_above) / (1.0 + (double)count);
}
