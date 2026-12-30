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
 * @file stats.h
 * @brief Statistics: combinations, the chi-square statistic and its bins, Holm's procedure,
 * Wilson's interval, percentiles, the number of events that come, and p-values from simulations.
 *
 * What holds for all functions:
 *
 * - They only calculate. They allocate no memory, keep nothing and print nothing.
 * - With a count of 0, there is nothing to read, and the array may be NULL. Each
 *   function says what it gives then.
 * - With a count above 0, a NULL array is a mistake of the caller. The function
 *   refuses it with the status 1, or gives NAN when it has no status.
 *   stats_next_combination() and stats_pool_bins() have answers of their own for it.
 *
 * Each statistic follows a paper, which stands with it. stats_combinations(),
 * stats_next_combination() and stats_pool_bins() follow none.
 */

#ifndef STATS_H
#define STATS_H

#include <stddef.h>

/**
 * Give the number of ways to choose some of the items: the binomial coefficient
 * C(n, k), with n items and k of them chosen.
 *
 * The order in which they are chosen doesn't count. The result is exact.
 *
 * @param size_t item_count
 *   The number of items, n.
 * @param size_t chosen_count
 *   How many of them are chosen, k.
 *
 * @return size_t
 *   C(n, k); it is 1 for k = 0 and for k = n. 0 when k is larger than n, where there
 *   is no way, and when C(n, k) doesn't fit in a size_t. There is always a way when k is
 *   at most n, so a 0 means then that the number doesn't fit.
 *
 * @see https://en.wikipedia.org/wiki/Binomial_coefficient
 */
size_t stats_combinations(size_t item_count, size_t chosen_count);

/**
 * What came of a step from one combination to the next.
 */
enum stats_step {

  /**
   * The array holds the next combination.
   */
  STATS_STEP_TAKEN,

  /**
   * There is no next one: the array still holds the last combination.
   */
  STATS_STEP_END,

  /**
   * The array holds no combination, and stays as it is.
   */
  STATS_STEP_REFUSED,
};

/**
 * Go from one combination to the next, as a dictionary orders them: the last number moves
 * first.
 *
 * A combination is an array of different numbers, the smallest first. Write the first one,
 * and go on until the end:
 *
 * - From 1, 2, ..., k, with n as the largest number, the steps go through every way to
 *   choose k of the numbers from 1 to n.
 * - From 0, 1, ..., k - 1, with n - 1 as the largest number, they go through the places of
 *   an array with n items.
 *
 * Both have stats_combinations(n, k) combinations, the first one included.
 *
 * @param size_t *combination
 *   The combination, which becomes the next one.
 * @param size_t chosen_count
 *   How many numbers it has, k. With 0, there is only the empty combination, and the array
 *   may be NULL.
 * @param size_t largest
 *   The largest number that a combination may have.
 *
 * @return enum stats_step
 *   STATS_STEP_TAKEN when the array holds the next combination. STATS_STEP_END when it holds
 *   the last one. STATS_STEP_REFUSED for a NULL array, for a number that isn't above the one
 *   before it, and for one above the largest; nothing is written then.
 */
enum stats_step stats_next_combination(size_t *combination, size_t chosen_count, size_t largest);

/**
 * Give Pearson's chi-square statistic: how far observed counts are from expected ones.
 *
 * Formula: the sum of (O - E)^2 / E over the bins, with O the observed count of a bin
 * and E its expected one.
 *
 * - A bin with E = 0 adds 0 when O is 0 too. Otherwise the statistic is INFINITY, the
 *   limit of the formula.
 * - The statistic is INFINITY too when it doesn't fit in a double, or when the square
 *   of a difference O - E doesn't: that is from differences of about 1.3e154 on.
 * - At the other end, the square of a difference below about 1.5e-154 loses digits, and
 *   one below about 1.5e-162 adds 0. No count that somebody made is so small.
 *
 * @param const double *observed
 *   The observed counts, one for each bin; each finite and not negative.
 * @param const double *expected
 *   The expected counts, in the same order; each finite and not negative.
 * @param size_t count
 *   The number of bins.
 *
 * @return double
 *   The statistic, from 0 up; 0 for a count of 0. NAN for a NULL array, and when any
 *   count is negative or not finite, also beside a bin that gives INFINITY.
 *
 * @see https://doi.org/10.1080/14786440009463897
 *   Pearson, K. (1900). On the criterion that a given system of deviations from the
 *   probable in the case of a correlated system of variables is such that it can be
 *   reasonably supposed to have arisen from random sampling. The Philosophical
 *   Magazine, 50 (302), 157-175.
 */
double stats_chi_square(const double *observed, const double *expected, size_t count);

/**
 * Put neighboring bins together, until each pool of them expects enough for a chi-square test.
 *
 * With few expected counts in a bin, one count more or less moves the statistic far. So such
 * bins are put together before the test, and 5 is the usual least count.
 *
 * A pool takes one bin after the other, from the first to the last, as long as it expects
 * fewer than the least count. Then the next pool begins. When the last pool still expects
 * fewer, its sum goes to the pool before it.
 *
 * A sum that is below the least count only because it is rounded counts as enough: 0.1, 0.2,
 * 4.1 and 0.6 fill a pool of 5, although a double makes 4.999999999999999 of them. That is so
 * up to DBL_EPSILON times the sum for each addition. A bin alone is compared as it is.
 *
 * The pools follow from the expected counts alone. The observed counts are put together the
 * same way, before stats_chi_square() gets both arrays with the number of pools:
 *
 *   pooled[pools[bin]] += observed[bin];
 *
 * @param double *expected
 *   The expected counts of the bins, each finite and not negative, and together at most
 *   DBL_MAX / 2. Afterwards, the first places have the expected counts of the pools, and the
 *   others mean nothing.
 * @param size_t bin_count
 *   The number of bins.
 * @param double least_expected
 *   The least count that a pool should expect, such as 5; finite and not negative. With 0,
 *   each bin is a pool of its own.
 * @param size_t *pools_out
 *   Receives the pool of each bin, from 0. It must not overlap the expected counts.
 *
 * @return size_t
 *   The number of pools. When all bins together expect fewer than the least count, it is 1. 0
 *   without a bin, for a NULL array, when an expected count or the least one is negative or
 *   not finite, when the bins together expect more than DBL_MAX / 2, when the two arrays
 *   overlap, or when their bytes don't fit in a size_t; nothing is written then.
 */
size_t stats_pool_bins(double *expected, size_t bin_count, double least_expected, size_t *pools_out);

/**
 * Adjust the p-values of several tests for their number, with Holm's procedure.
 *
 * A test is significant when its adjusted p-value is at or below the level that you
 * choose for all tests together. These are the tests that Holm's procedure rejects.
 *
 * Formula: with the p-values sorted, p(1) <= ... <= p(m), the adjusted value of p(i) is
 * the largest of (m - j + 1) * p(j) over j <= i, and at most 1. Equal p-values get
 * equal adjusted ones.
 *
 * The function doesn't sort: it goes through the p-values twice for each test, so the
 * time grows with the square of their number.
 *
 * @param const double *p_values
 *   The p-values, one for each test; each from 0 to 1.
 * @param size_t count
 *   The number of tests, m.
 * @param double *adjusted_out
 *   Receives the adjusted p-values, in the order of the input. It must not overlap the
 *   input, because each result needs all p-values.
 *
 * @return int
 *   0 on success, also for a count of 0, where nothing is written. 1 when a p-value is
 *   outside 0 to 1 or a NaN, when a pointer is NULL, when the two arrays overlap, or when
 *   their bytes don't fit in a size_t; nothing is written then.
 *
 * @see https://www.jstor.org/stable/4615733
 *   Holm, S. (1979). A simple sequentially rejective multiple test procedure.
 *   Scandinavian Journal of Statistics, 6 (2), 65-70.
 */
int stats_holm_adjust(const double *p_values, size_t count, double *adjusted_out);

/**
 * Adjust the p-values of some of the tests with Holm's procedure, as if there were no other
 * tests.
 *
 * The number of tests in the formula of stats_holm_adjust() is the number of chosen ones. The
 * p-value of another test is never read, so it can be a NaN, and its place in the results
 * stays as it is.
 *
 * @param const double *p_values
 *   The p-values, one for each test; those of the chosen tests from 0 to 1.
 * @param const int *is_chosen
 *   For each test, 0 when it is left out, and any other number when it is chosen.
 * @param size_t count
 *   The number of all tests, the chosen ones and the others.
 * @param double *adjusted_out
 *   Receives the adjusted p-value of each chosen test, at the place of the test. It must not
 *   overlap one of the inputs.
 *
 * @return int
 *   0 on success, also when no test is chosen, where nothing is written. 1 when the p-value of
 *   a chosen test is outside 0 to 1 or a NaN, when a pointer is NULL, when adjusted_out
 *   overlaps an input, or when the bytes of an array don't fit in a size_t; nothing is written
 *   then.
 */
int stats_holm_adjust_chosen(const double *p_values, const int *is_chosen, size_t count, double *adjusted_out);

/**
 * Give Wilson's score interval of a proportion, at 95% confidence.
 *
 * Formula: with k successes in n trials, p = k/n, and z = 1.959963984540054, the 97.5%
 * quantile of the normal distribution, the ends are center - half-width and
 * center + half-width, where
 *
 *   center = (p + z^2/(2n)) / (1 + z^2/n)
 *   half-width = (z / (1 + z^2/n)) * sqrt(p(1 - p)/n + z^2/(4n^2))
 *
 * Both ends are from 0 to 1. Without a success, the lower end is exactly 0, and with
 * successes only, the upper end is exactly 1.
 *
 * @param size_t successes
 *   The number of successes, k; at most the number of trials.
 * @param size_t trials
 *   The number of independent trials, n; at least 1.
 * @param double *low_out
 *   Receives the lower end.
 * @param double *high_out
 *   Receives the upper end.
 *
 * @return int
 *   0 on success. 1 without a trial, with more successes than trials, when a pointer is
 *   NULL, or when both ends have the same place; nothing is written then.
 *
 * @see https://doi.org/10.1080/01621459.1927.10502953
 *   Wilson, E. B. (1927). Probable inference, the law of succession, and statistical
 *   inference. Journal of the American Statistical Association, 22 (158), 209-212.
 */
int stats_wilson_interval(size_t successes, size_t trials, double *low_out, double *high_out);

/**
 * Find a percentile of the values, by the nearest rank.
 *
 * The result is the k-th smallest value, with k = percent * count / 100, rounded up. It
 * is always one of the values, and never a mean of two. The rank is calculated in whole
 * numbers, so no rounding moves it. That is why a percentile has at most three decimals:
 * it is read as a whole number of thousandths.
 *
 * The function doesn't sort: it goes through the values at most 65 times, whatever
 * their number is. The array stays as it is.
 *
 * @param const double *values
 *   The values, in any order; each finite.
 * @param size_t count
 *   The number of values, at least 1.
 * @param double percent
 *   The percentile, from 0.001 to 100, with at most three decimals, such as 97.5; 100
 *   gives the largest value. A calculated one may have more of them by rounding:
 *   100 * 0.07 is 7.000000000000001. Round it first.
 * @param double *percentile_out
 *   Receives the value. It may be a place in the array, because it is written last.
 *
 * @return int
 *   0 on success. 1 without a value, for a percentile outside 0.001 to 100 or with more
 *   than three decimals, for a value that isn't finite, or when a pointer is NULL;
 *   nothing is written then.
 *
 * @see https://doi.org/10.1080/00031305.1996.10473566
 *   Hyndman, R. J. and Fan, Y. (1996). Sample quantiles in statistical packages. The
 *   American Statistician, 50 (4), 361-365. This is their definition 1.
 */
int stats_percentile(const double *values, size_t count, double percent, double *percentile_out);

/**
 * Give the chance of each number of events, when each event has a probability of its own: the
 * Poisson binomial distribution. The events are independent of each other.
 *
 * The events are added one after the other. Afterwards, n events came when n of the others came
 * and the new one didn't, or when n - 1 of the others came and the new one did:
 *
 *   chance(n) = chance(n) * (1 - p) + chance(n - 1) * p
 *
 * The chances are only multiplied and added, and none is negative. So nothing cancels out, and
 * also a small chance is right in nearly all of its digits: to about 2 * count * DBL_EPSILON
 * of itself. Only below about 1e-300 a chance loses digits, and at the end it is 0. With events
 * of one probability, the chances are those of the binomial distribution.
 *
 * The time grows with count times the number of chances.
 *
 * @param const double *probabilities
 *   The probability of each event, from 0 to 1, in any order.
 * @param size_t count
 *   The number of events. With 0, it is certain that none comes.
 * @param size_t largest_event_count
 *   The largest number of events whose chance you need. With count, or more, all chances
 *   together are 1, but for the rounding. With fewer, the missing part is the chance that more
 *   events come.
 * @param double *chances_out
 *   Receives largest_event_count + 1 chances: that no event comes, that exactly one comes, and
 *   so on. More than count events have the chance 0. It must not overlap the probabilities.
 *
 * @return int
 *   0 on success. 1 for a probability that is below 0, above 1 or a NaN, when an array is NULL,
 *   when the two arrays overlap, or when the bytes of one don't fit in a size_t; nothing is
 *   written then.
 *
 * @see https://doi.org/10.1109/TR.1984.5221843
 *   Barlow, R. E. and Heidtmann, K. D. (1984). Computing k-out-of-n system reliability. IEEE
 *   Transactions on Reliability, R-33 (4), 322-323.
 */
int stats_poisson_binomial(const double *probabilities, size_t count, size_t largest_event_count, double *chances_out);

/**
 * Give the p-value of an observed value against simulated ones.
 *
 * Formula: p = (1 + b) / (1 + count), with b the number of simulated values at or above
 * the observed one. The observed value counts as one of the results, so p is never 0:
 * no number of simulations can show that.
 *
 * Two values that are equal in mathematics can differ in their last bits. So a simulated
 * value counts as a tie, and with it in b, when it is at most
 * tie_tolerance * max(1, |observed|) below the observed one. An infinite observed value
 * ties only with itself.
 *
 * @param double observed
 *   The observed value; a larger one is stronger evidence.
 * @param const double *simulated
 *   The simulated values. An infinity is a value like the others, and a NaN is refused:
 *   a simulation without a result is no evidence.
 * @param size_t count
 *   The number of simulated values.
 * @param double tie_tolerance
 *   The tolerance for a tie, such as 1e-9; not negative, and 0 for exact ties only.
 *
 * @return double
 *   The p-value, above 0 and at most 1; 1 for a count of 0. NAN for an observed or a
 *   simulated NaN, a NULL array, or a tolerance that is negative or not finite. For a
 *   finite observed value, NAN also when tie_tolerance * max(1, |observed|) doesn't fit
 *   in a double.
 *
 * @see https://doi.org/10.2202/1544-6115.1585
 *   Phipson, B. and Smyth, G. K. (2010). Permutation P-values should never be zero:
 *   calculating exact P-values when permutations are randomly drawn. Statistical
 *   Applications in Genetics and Molecular Biology, 9 (1), article 39. This is the exact
 *   p-value of its section 4.
 * @see https://doi.org/10.1017/CBO9780511802843
 *   Davison, A. C. and Hinkley, D. V. (1997). Bootstrap Methods and their Application.
 *   Cambridge University Press, chapter 4.
 */
double stats_monte_carlo_p_value(double observed, const double *simulated, size_t count, double tie_tolerance);

/**
 * The simulated values of several tests in one array: first all values of test 0, then all of
 * test 1, and so on. The two numbers have names here, because two arguments of one type could
 * change places without a warning.
 */
struct stats_simulations {

  /**
   * The values. Those of test t begin at values[t * simulation_count].
   *
   * @var const double *values.
   */
  const double *values;

  /**
   * The number of tests.
   *
   * @var size_t test_count.
   */
  size_t test_count;

  /**
   * The number of simulations, which is the number of values of each test.
   *
   * @var size_t simulation_count.
   */
  size_t simulation_count;
};

/**
 * Give the p-value of each of several tests against its simulated values.
 *
 * Each one is that of stats_monte_carlo_p_value(). So a test has no p-value when its observed
 * value or a simulated one is a NaN, or when the tolerance times its observed value doesn't fit
 * in a double: it gets NAN, and the other tests get theirs.
 *
 * @param const double *observed
 *   The observed values, one for each test.
 * @param const struct stats_simulations *simulations
 *   The simulated values of all tests.
 * @param double tie_tolerance
 *   The tolerance for a tie, as for stats_monte_carlo_p_value(), the same for all tests.
 * @param double *p_values_out
 *   Receives the p-values, one for each test. It must not overlap the observed or the
 *   simulated values.
 *
 * @return int
 *   0 on success, also when a test gets NAN, and for 0 tests, where nothing is written. 1 for
 *   a tolerance that is negative or not finite, when a pointer is NULL, when p_values_out
 *   overlaps an input, or when the bytes of an array don't fit in a size_t; nothing is written
 *   then.
 */
int stats_monte_carlo_p_values(const double *observed, const struct stats_simulations *simulations, double tie_tolerance, double *p_values_out);

#endif // STATS_H
