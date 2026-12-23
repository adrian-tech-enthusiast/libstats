/**
 * @file stats.h
 * @brief Exact statistics helpers: binomial coefficients, the
 * chi-square statistic, Holm's procedure, the Wilson score interval,
 * percentiles and p-values from simulations.
 *
 * None of the functions allocates memory or keeps state:
 * stats_combinations computes C(n, k), the number of k-combinations of n
 * items, exactly, or refuses with 0 when k > n or when the result does
 * not fit in size_t, so a count is never a wrapped integer;
 * stats_chi_square computes Pearson's chi-square statistic over paired
 * observed and expected counts, giving NAN for invalid input so that bad
 * input can never read as a perfect fit's 0; stats_holm_adjust gives the
 * Holm-adjusted p-value of each test in a family of tests, in the input's
 * order; stats_wilson_interval gives the Wilson score interval of a
 * binomial proportion at 95% confidence, both ends clamped to [0, 1];
 * stats_percentile gives the value at a percentile, one of the values
 * itself; and stats_monte_carlo_p_value gives the p-value of a result
 * against simulated ones, which is never 0. Each statistic names the paper
 * that it follows.
 *
 * @see https://doi.org/10.1080/14786440009463897
 *   Pearson, K. (1900). On the criterion that a given system of
 *   deviations from the probable in the case of a correlated system of
 *   variables is such that it can be reasonably supposed to have arisen
 *   from random sampling. The Philosophical Magazine, 50 (302), 157-175.
 * @see https://www.jstor.org/stable/4615733
 *   Holm, S. (1979). A simple sequentially rejective multiple test
 *   procedure. Scandinavian Journal of Statistics, 6 (2), 65-70.
 * @see https://doi.org/10.1080/01621459.1927.10502953
 *   Wilson, E. B. (1927). Probable inference, the law of succession, and
 *   statistical inference. Journal of the American Statistical
 *   Association, 22 (158), 209-212.
 * @see https://doi.org/10.1080/00031305.1996.10473566
 *   Hyndman, R. J. and Fan, Y. (1996). Sample quantiles in statistical
 *   packages. The American Statistician, 50 (4), 361-365.
 * @see https://doi.org/10.2202/1544-6115.1585
 *   Phipson, B. and Smyth, G. K. (2010). Permutation P-values should never be
 *   zero: calculating exact P-values when permutations are randomly drawn.
 *   Statistical Applications in Genetics and Molecular Biology, 9 (1), article 39.
 * @see https://doi.org/10.1017/CBO9780511802843
 *   Davison, A. C. and Hinkley, D. V. (1997). Bootstrap Methods and their
 *   Application. Cambridge University Press, chapter 4.
 */

#ifndef STATS_H
#define STATS_H

#include <stddef.h>

/**
 * The number of k-combinations of n items: C(n, k), the binomial
 * coefficient.
 *
 * Formula: C(n, k) is the product of (n - s + i) / i over i from 1 to s, by
 * the identity C(m, i) = C(m - 1, i - 1) * m / i, with s the smaller of
 * k and n - k, because C(n, k) = C(n, n - k). Each step reduces
 * by the gcd of the running value and the divisor, so its product is the
 * next running value itself, at most C(n, k), and is checked before it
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
 * Formula: the sum of (O_i - E_i)^2 / E_i, one term per bin, summed in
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
 * @see https://doi.org/10.1080/14786440009463897
 *   Pearson (1900).
 */
double stats_chi_square(const double *observed, const double *expected, size_t count);

/**
 * Holm's procedure over a family of tests' p-values: the Holm-adjusted
 * p-value of each test, in the input's order.
 *
 * Holm's procedure (Holm 1979) corrects a family of tests for its
 * number: the sorted p-values p(1) <= ... <= p(m) get the adjusted
 * values p~(i) = max over j <= i of (m - j + 1) * p(j), capped at 1,
 * and a test is significant when its adjusted p-value is at most the
 * family's chosen alpha. This function gives the same values without
 * the sorted array: a test's adjusted p-value is the largest of
 * (m - k) * w over the p-values w at most its own, k the number of
 * p-values strictly below w, capped at 1. Equal p-values get equal
 * adjusted ones. The output keeps the input's order, one adjusted
 * p-value per test. The function takes count^3 comparisons, which is
 * fine for a family of tens or hundreds of tests and slow for many
 * thousands.
 *
 * A p-value outside [0, 1] or NaN is not a p-value, as is a NULL array
 * with tests to read or nowhere to write the result: the function
 * refuses them and returns 1. It prints nothing. Count 0
 * gives nothing to do, with success, whatever the arrays.
 *
 * @param const double *p_values
 *   The tests' p-values, one per test; each must be inside [0, 1] and
 *   finite. A NULL array with tests to read is a refusal.
 * @param double *adjusted_out
 *   Where the adjusted p-values are written, one per input p-value, in
 *   the input's order; the caller keeps it apart from the input array.
 *   NULL with tests to adjust is a refusal.
 * @param size_t count
 *   The number of tests; 0 gives nothing to do, with success.
 *
 * @return int
 *   0 on success, the adjusted p-values written; otherwise 1 on a
 *   refusal (a p-value outside [0, 1] or NaN, a NULL array with tests
 *   to read, or nowhere to write the result).
 *
 * @see https://www.jstor.org/stable/4615733
 *   Holm (1979).
 */
int stats_holm_adjust(const double *p_values, double *adjusted_out, size_t count);

/**
 * The Wilson score interval of a binomial proportion at 95% confidence.
 *
 * Formula (Wilson 1927): with k the successes in n trials and z =
 * 1.959963984540054, the standard normal's 0.975 quantile, the two-sided
 * 95% normal quantile, the interval is center +/- half-width, where
 *
 *   center = (k/n + z^2/(2n)) / (1 + z^2/n),
 *   half-width = (z / (1 + z^2/n)) * sqrt((k/n)(1 - k/n)/n + z^2/(4n^2)).
 *
 * Both ends are clamped to [0, 1]: the interval of a proportion lies
 * inside [0, 1]. At the edges, with no successes or all of them, the ends
 * are exactly 0 and 1: those are the formula's own exact values there,
 * and rounding leaves a last bit on either side of them, so the
 * function sets them directly.
 *
 * No trials leaves the proportion undefined, more successes than
 * trials is not a count, and a NULL output has nowhere to write: the
 * function refuses all three and returns 1. It prints nothing.
 *
 * @param size_t successes
 *   The number of successes, k; at most the number of trials.
 * @param size_t trials
 *   The number of independent trials, n; at least 1.
 * @param double *ci_low_out
 *   Where the interval's lower end is written.
 * @param double *ci_high_out
 *   Where the interval's upper end is written.
 *
 * @return int
 *   0 on success, both ends written; otherwise 1 on a refusal (no
 *   trials, more successes than trials, or nowhere to write).
 *
 * @see https://doi.org/10.1080/01621459.1927.10502953
 *   Wilson (1927).
 */
int stats_wilson_interval(size_t successes, size_t trials, double *ci_low_out, double *ci_high_out);

/**
 * A percentile of the values, by the nearest rank.
 *
 * The result is the k-th smallest value, with k = percent * count / 100,
 * rounded up: definition 1 of Hyndman and Fan (1996). The rank is counted in
 * whole numbers, so no rounding moves it. The result is always one of the
 * values, and never a mean of two.
 *
 * The function sorts nothing and allocates nothing: it goes through the values
 * at most 65 times, whatever their number is. The array stays as it is.
 *
 * @param const double *values
 *   The values, in any order; each must be finite.
 * @param size_t count
 *   The number of values, at least 1.
 * @param size_t percent
 *   The percentile, from 1 to 100; 100 gives the largest value.
 * @param double *percentile_out
 *   Where the value is written, on success only.
 *
 * @return int
 *   0 on success; otherwise 1 on a refusal (a NULL pointer, no values, a value
 *   that isn't finite, or a percentile outside 1 to 100).
 *
 * @see https://doi.org/10.1080/00031305.1996.10473566
 *   Hyndman and Fan (1996), definition 1.
 */
int stats_percentile(const double *values, size_t count, size_t percent, double *percentile_out);

/**
 * The p-value of an observed value against simulated ones.
 *
 * Formula: p = (1 + b) / (count + 1), with b the number of simulated values at
 * or above the observed one. The observed value counts as one of the results,
 * so p is never 0: no number of simulations can show that. It is the exact
 * p-value of section 4 of Phipson and Smyth (2010).
 *
 * Two values that are equal in mathematics can differ in their last bits. So a
 * simulated value counts too when it is at most tie_tolerance * max(1,
 * |observed|) below the observed one. An infinite observed value ties only with
 * itself.
 *
 * @param double observed
 *   The observed value; a larger one is stronger evidence.
 * @param const double *simulated
 *   The simulated values. A NaN is not at or above the observed value, but it
 *   still counts as a simulation.
 * @param size_t count
 *   The number of simulated values; 0 gives 1.
 * @param double tie_tolerance
 *   The tolerance for a tie, such as 1e-9; finite and not below 0.
 *
 * @return double
 *   The p-value, above 0 and at most 1. NAN for a NULL array, an observed NaN,
 *   or a tolerance that is negative or not finite.
 *
 * @see https://doi.org/10.2202/1544-6115.1585
 *   Phipson and Smyth (2010), section 4.
 * @see https://doi.org/10.1017/CBO9780511802843
 *   Davison and Hinkley (1997), chapter 4.
 */
double stats_monte_carlo_p_value(double observed, const double *simulated, size_t count, double tie_tolerance);

#endif // STATS_H
