/**
 * @file stats.h
 * @brief Exact statistics helpers: binomial coefficients and the
 * chi-square statistic.
 *
 * Two functions, neither of which allocates memory or keeps state:
 * stats_combinations computes C(n, k), the number of k-combinations of n
 * items, exactly, or refuses with 0 when k > n or when the result does
 * not fit in size_t, so a count is never a wrapped integer; and
 * stats_chi_square computes Pearson's chi-square statistic over paired
 * observed and expected counts, giving NAN for invalid input so that bad
 * input can never read as a perfect fit's 0.
 */

#ifndef STATS_H
#define STATS_H

#include <stddef.h>

/**
 * The number of k-combinations of n items: C(n, k), the binomial
 * coefficient.
 *
 * Formula: C(n, k) = Π_{i=1..k} (n − k + i) / i, the incremental product
 * of the identity C(m, i) = C(m − 1, i − 1) · m / i. Each step reduces
 * by the gcd of the running value and the divisor, so its product is the
 * next running value itself — at most C(n, k) — and is checked before it
 * is formed; factorials would overflow far too early.
 *
 * k > n gives 0, k == 0 and k == n give 1, and C(0, 0) is 1, as the
 * standard convention has it. 0 also means C(n, k) does not fit in
 * size_t: each step checks its product before forming it, and the
 * running values grow to the result, so the guard fires exactly when the
 * result does not fit.
 *
 * @param size_t n
 *   The number of items.
 * @param size_t k
 *   The size of the combination.
 *
 * @return size_t
 *   C(n, k); 0 when k > n, or when C(n, k) does not fit in size_t.
 *
 * @see https://en.wikipedia.org/wiki/Binomial_coefficient
 */
size_t stats_combinations(size_t n, size_t k);

/**
 * Pearson's chi-square statistic over the bins: the sum, over the bins,
 * of the squared deviation of the observed count from the expected one,
 * over the expected count.
 *
 * Formula: χ² = Σ_i (O_i − E_i)² / E_i, one term per bin, summed in
 * index order. The caller supplies the expected counts; the function
 * computes none.
 *
 * A bin with an expected count of 0 and an observed count of 0
 * contributes 0, an empty category carrying no evidence; a bin with an
 * expected count of 0 and an observed count above 0 gives INFINITY, the
 * formula's own limit.
 *
 * Invalid input gives NAN, never the perfect fit's 0: a NULL array with
 * bins to read, or a negative or non-finite observed or expected count.
 * Every bin is checked, wherever the invalid count is, and NAN wins over
 * INFINITY: an empty bin cannot hide later invalid input. A caller that
 * passed a NULL would otherwise read the perfect fit's 0 as a valid
 * result.
 *
 * @param const double *observed
 *   The observed counts, one per bin, each finite and not below 0; NULL
 *   with bins to read gives NAN.
 * @param const double *expected
 *   The expected counts, one per bin, each finite and not below 0; NULL
 *   with bins to read gives NAN.
 * @param size_t count
 *   The number of bins; 0 gives 0, the empty sum, whatever the arrays.
 *
 * @return double
 *   The statistic; 0 for count 0, NAN for invalid input.
 *
 * @see Pearson, K. (1900). On the criterion that a given system of
 * deviations from the probable in the case of a correlated system of
 * variables. The Philosophical Magazine, 50 (302), 157-175.
 * @see https://en.wikipedia.org/wiki/Pearson%27s_chi-squared_test
 */
double stats_chi_square(const double *observed, const double *expected,
  size_t count);

#endif /* STATS_H */
