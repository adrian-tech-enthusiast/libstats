/**
 * @file stats.c
 * @brief The exact statistics helpers: binomial coefficients and the
 * chi-square statistic.
 *
 * The combinatorics compute C(n, k) by the incremental product
 * Π (n − k + i) / i, each step reduced by the gcd so its product is the
 * next running value itself and is checked before it is formed; the
 * chi-square statistic sums the bins' squared deviations over their
 * expected counts, Pearson's form, and gives NAN for invalid input.
 * Tested with the known answers of tests/stats_unit_tests.c.
 */

#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include "../include/stats.h"

// The greatest common divisor of a and b, by Euclid's algorithm: the
// remainder of a by b becomes the new b, and b the new a, until b is 0;
// a is then the gcd.
//
// Arguments:
//   a - the first value.
//   b - the second value.
//
// Return value:
//   The greatest common divisor of a and b.
static size_t greatest_common_divisor(size_t a, size_t b) {
  // Each step shrinks b, so the loop ends.
  while (b != 0) {
    size_t remainder = a % b;
    a = b;
    b = remainder;
  }
  return a;
}

/** {@inheritdoc} */
size_t stats_combinations(size_t n, size_t k) {
  // k > n has no combinations: the standard convention gives 0.
  if (k > n) {
    return 0;
  }

  // The running value: C(n − k + i, i) after step i, starting at
  // 1 = C(n − k, 0).
  size_t result = 1;

  // The incremental product C(n, k) = Π (n − k + i) / i, each step exact
  // and its product checked before it is formed.
  for (size_t i = 1; i <= k; i++) {
    // The step's factor, the identity C(m, i) = C(m − 1, i − 1) · m / i:
    // result · factor is a multiple of i, so the step's value is
    // result · factor / i, the next running value.
    size_t factor = n - k + i;

    // Reduce before multiplying, so the product is the next running
    // value itself, at most C(n, k), and never the oversized result ·
    // factor: with g = gcd(result, i), result / g is exact, and so is
    // factor / (i / g), because i divides result · factor and the two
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

    // The next running value, C(n − k + i, i): it fits, by the check.
    result = reduced_result * reduced_factor;
  }

  return result;
}

/** {@inheritdoc} */
double stats_chi_square(const double *observed, const double *expected,
  size_t count) {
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
    if ((!isfinite(observed_count)) || (observed_count < 0.0) ||
      (!isfinite(expected_count)) || (expected_count < 0.0)) {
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
