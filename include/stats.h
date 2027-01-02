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
 * Wilson's interval, percentiles, the order of values, the mean and the spread, the number of
 * events that come, and p-values from simulations.
 *
 * What holds for all functions:
 *
 * - They only calculate. They allocate no memory, keep nothing and print nothing. So several
 *   threads can use them at the same time.
 * - Each one says how it ended: stats_status_codes.h has every answer.
 * - When a call is refused, an array stays as it is. A single number becomes NaN, and a count 0, so
 *   that no program goes on with the number from before.
 * - A count is at most as large as an array can be: PTRDIFF_MAX bytes. One that went below 0, as
 *   in row_count - header_count, is above that. The answer is STATS_TOO_LARGE then, before a number
 *   is read.
 * - The status is the first thing to look at: fmax() and fmin() leave a NaN out, and then a refused
 *   call looks like a result.
 * - A single result is written last. So its place may be one of the numbers that the call reads.
 * - An array for results must not share a part with another array of the call, unless its text says
 *   so. The call is refused then, and nothing is written.
 *
 * Each statistic follows a paper, which stands with it. The combinations and the pools of bins
 * follow none.
 *
 * @see stats_periodogram.h
 *   It finds a cycle in a list of events. It stands alone, because it needs memory.
 * @see stats_spread.h
 *   It measures a short row without a call into the library.
 */

#ifndef STATS_H
#define STATS_H

#include <stdbool.h>
#include <stddef.h>
#include "stats_status_codes.h"

/**
 * Give the number of ways to choose some of the items: the binomial coefficient
 * C(n, k), with n items and k of them chosen.
 *
 * The order in which they are chosen doesn't count. The result is exact.
 *
 * @param size_t item_count
 *   The number of items, n; at most PTRDIFF_MAX.
 * @param size_t chosen_count
 *   How many of them are chosen, k.
 * @param size_t *combinations_out
 *   Receives C(n, k). It is 1 for k = 0 and for k = n, and 0 when k is larger than n, because there
 *   is no way then.
 *
 * @return enum stats_status
 *   STATS_OK, or why there is no number: STATS_TOO_LARGE when it doesn't fit in a size_t, and for
 *   more items than PTRDIFF_MAX; STATS_BAD_ARGUMENT without a place for it. Nobody can count so
 *   many, but a count that went below 0 is such a one.
 *
 * @see https://en.wikipedia.org/wiki/Binomial_coefficient
 */
enum stats_status stats_combinations(size_t item_count, size_t chosen_count, size_t *combinations_out);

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
 *   The largest number that a combination may have; at most PTRDIFF_MAX. Without an item, n - 1 is
 *   above that.
 *
 * @return enum stats_step
 *   STATS_STEP_TAKEN when the array holds the next combination. STATS_STEP_END when it holds
 *   the last one. STATS_STEP_REFUSED for a NULL array, for a number that isn't above the one
 *   before it, for one above the largest, for a largest number above PTRDIFF_MAX, and for more
 *   numbers than an array can have; nothing is written then.
 */
enum stats_step stats_next_combination(size_t *combination, size_t chosen_count, size_t largest);

/**
 * Give Pearson's chi-square statistic: how far observed counts are from expected ones.
 *
 * Formula: the sum of (O - E)^2 / E over the bins, with O the observed count of a bin
 * and E its expected one.
 *
 * - A bin with E = 0 adds 0 when O is 0 too. Otherwise the statistic is infinite, which is the
 *   limit of the formula.
 * - The statistic is infinite too when it doesn't fit in a double, or when the square
 *   of a difference O - E doesn't: that is from differences of about 1.3e154 on.
 * - At the other end, the square of a difference below about 1.5e-154 loses digits, and
 *   one below about 1.5e-162 adds 0. No count that somebody made is so small.
 *
 * @param const double *observed
 *   The observed counts, one for each bin; each finite and not negative.
 * @param const double *expected
 *   The expected counts, in the same order; each finite and not negative.
 * @param size_t bin_count
 *   The number of bins, at least 1.
 * @param double *statistic_out
 *   Receives the statistic, from 0 up.
 *
 * @return enum stats_status
 *   STATS_OK, also for an infinite statistic, or why there is none. STATS_BAD_ARGUMENT for a NULL
 *   argument, without a bin, and for a count that is negative. STATS_NOT_FINITE for a count that is
 *   NaN or infinite.
 *
 * @see https://doi.org/10.1080/14786440009463897
 *   Pearson, K. (1900). On the criterion that a given system of deviations from the
 *   probable in the case of a correlated system of variables is such that it can be
 *   reasonably supposed to have arisen from random sampling. The Philosophical
 *   Magazine, 50 (302), 157-175.
 */
enum stats_status stats_chi_square(const double *observed, const double *expected, size_t bin_count, double *statistic_out);

/**
 * The bins of a test, and the pool that each one belongs to.
 */
struct stats_pools {

  /**
   * The pool of each bin, from 0: an array of the caller with bin_count places. stats_pool_bins()
   * writes it.
   *
   * @var size_t *pool_of_bin.
   */
  size_t *pool_of_bin;

  /**
   * The number of bins.
   *
   * @var size_t bin_count.
   */
  size_t bin_count;

  /**
   * The number of pools. stats_pool_bins() writes it, and it is 0 before that.
   *
   * @var size_t pool_count.
   */
  size_t pool_count;
};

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
 * The pools follow from the expected counts alone. stats_pool_counts() then puts the observed
 * counts together in the same way. stats_chi_square_pooled() does all of it in one call.
 *
 * @param double least_expected
 *   The least count that a pool should expect, such as 5; finite and not negative. With 0, each bin
 *   is a pool of its own.
 * @param double *expected
 *   The expected counts of the bins, each finite and not negative, and together at most DBL_MAX /
 *   2. Afterwards, the first places have the expected counts of the pools, and the others mean
 *   nothing.
 * @param struct stats_pools *pools
 *   The bins, with a place for the pool of each one. It receives the pools, and their number: 1
 *   when all bins together expect fewer than the least count.
 *
 * @return enum stats_status
 *   STATS_OK, or why there is no pool. STATS_BAD_ARGUMENT for a NULL pointer, without a bin, for a
 *   count that is negative, and when the two arrays share a part. STATS_NOT_FINITE for a count that
 *   is NaN or infinite. STATS_TOO_LARGE when the bins together expect more than DBL_MAX / 2.
 */
enum stats_status stats_pool_bins(double least_expected, double *expected, struct stats_pools *pools);

/**
 * Put the counts of bins together, as stats_pool_bins() has put their expected ones together.
 *
 * @param const struct stats_pools *pools
 *   The pools, as stats_pool_bins() has written them.
 * @param const double *counts
 *   The counts, such as the observed ones: one for each bin.
 * @param double *pooled_out
 *   Receives the sum of each pool: pool_count numbers.
 *
 * @return enum stats_status
 *   STATS_OK, or STATS_BAD_ARGUMENT: for a NULL pointer, without a pool, for a bin whose pool isn't
 *   below pool_count, and when the sums share a part with the counts or the pools.
 */
enum stats_status stats_pool_counts(const struct stats_pools *pools, const double *counts, double *pooled_out);

/**
 * Give Pearson's chi-square statistic for bins of which some expect too few counts: put neighboring
 * bins together, and compare the pools.
 *
 * The result is that of stats_pool_bins(), stats_pool_counts() and stats_chi_square(), one after
 * the other. It needs no array, and both counts stay as they are.
 *
 * @param double least_expected
 *   The least count that a pool should expect, such as 5; finite and not negative.
 * @param const double *observed
 *   The observed counts, one for each bin; each finite and not negative.
 * @param const double *expected
 *   The expected counts, in the same order; each finite and not negative, and together at most
 *   DBL_MAX / 2.
 * @param size_t bin_count
 *   The number of bins, at least 1.
 * @param double *statistic_out
 *   Receives the statistic, from 0 up.
 * @param size_t *pool_count_out
 *   Receives the number of pools: a table of the chi-square distribution has the statistic at this
 *   number less 1. It may be NULL.
 *
 * @return enum stats_status
 *   STATS_OK, or why there is no statistic: what stats_pool_bins() and stats_chi_square() refuse.
 */
enum stats_status stats_chi_square_pooled(double least_expected, const double *observed, const double *expected, size_t bin_count, double *statistic_out, size_t *pool_count_out);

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
 * The function sorts the places of the tests, and not the p-values themselves. So the time grows a
 * little faster than their number, and the order is an answer too.
 *
 * @param const double *p_values
 *   The p-values, one for each test; each from 0 to 1.
 * @param double *adjusted_out
 *   Receives the adjusted p-values, in the order of the input.
 * @param size_t *order_out
 *   Receives the places of the tests, from the smallest p-value to the largest one; of equal ones,
 *   the first place comes first.
 * @param size_t count
 *   The number of tests, m. With 0, nothing is read or written, and the arrays may be NULL.
 *
 * @return enum stats_status
 *   STATS_OK, or why nothing is written. STATS_NO_PROBABILITY for a p-value outside 0 to 1, or NaN.
 *   STATS_BAD_ARGUMENT for a NULL array, and when two of the arrays share a part.
 *
 * @see https://www.jstor.org/stable/4615733
 *   Holm, S. (1979). A simple sequentially rejective multiple test procedure.
 *   Scandinavian Journal of Statistics, 6 (2), 65-70.
 */
enum stats_status stats_holm_adjust(const double *p_values, double *adjusted_out, size_t *order_out, size_t count);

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
 * @param const bool *is_chosen
 *   For each test, whether it is chosen.
 * @param double *adjusted_out
 *   Receives the adjusted p-value of each chosen test, at the place of the test.
 * @param size_t *order_out
 *   Receives the places of the chosen tests, from the smallest p-value to the largest one. It has
 *   room for all tests, and the places behind the chosen ones stay as they are.
 * @param size_t count
 *   The number of all tests, the chosen ones and the others.
 *
 * @return enum stats_status
 *   STATS_OK, also when no test is chosen, or why nothing is written. STATS_NO_PROBABILITY for the
 *   p-value of a chosen test outside 0 to 1, or NaN. STATS_BAD_ARGUMENT for a NULL array, and when
 *   a place for a result shares a part with another array.
 */
enum stats_status stats_holm_adjust_chosen(const double *p_values, const bool *is_chosen, double *adjusted_out, size_t *order_out, size_t count);

/**
 * Write the places of the values in their order, from the largest value to the smallest one.
 *
 * So values[order_out[0]] is the largest value, and the first k places are those of the k largest
 * ones. The values stay where they are.
 *
 * Of equal values, the first place comes first. So the order is the same on each computer. 0.0 and
 * -0.0 are equal, and an infinite value stands at an end.
 *
 * @param const double *values
 *   The values, in any order. None of them is NaN.
 * @param size_t *order_out
 *   Receives the places, each of 0 to count - 1 once.
 * @param size_t count
 *   The number of values. With 0, nothing is read or written, and the arrays may be NULL.
 *
 * @return enum stats_status
 *   STATS_OK, or why nothing is written. STATS_NOT_FINITE for a value that is NaN.
 *   STATS_BAD_ARGUMENT for a NULL array, and when the two arrays share a part.
 */
enum stats_status stats_order_from_largest(const double *values, size_t *order_out, size_t count);

/**
 * Write the places of the values in their order, from the smallest value to the largest one.
 *
 * It is stats_order_from_largest() the other way round, but for equal values: the first place comes
 * first here too.
 *
 * @param const double *values
 *   The values, in any order. None of them is NaN.
 * @param size_t *order_out
 *   Receives the places, each of 0 to count - 1 once.
 * @param size_t count
 *   The number of values. With 0, nothing is read or written, and the arrays may be NULL.
 *
 * @return enum stats_status
 *   STATS_OK, or why nothing is written: what stats_order_from_largest() refuses.
 */
enum stats_status stats_order_from_smallest(const double *values, size_t *order_out, size_t count);

/**
 * A range between two numbers. They have names here, because two results of one type could change
 * places without a warning.
 */
struct stats_interval {

  /**
   * The lower end.
   *
   * @var double low.
   */
  double low;

  /**
   * The upper end.
   *
   * @var double high.
   */
  double high;
};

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
 *   The number of independent trials, n; at least 1, and at most PTRDIFF_MAX.
 * @param struct stats_interval *interval_out
 *   Receives both ends.
 *
 * @return enum stats_status
 *   STATS_OK. STATS_BAD_ARGUMENT without a trial, with more successes than trials, and without a
 *   place for the interval. STATS_TOO_LARGE for more trials than PTRDIFF_MAX: nobody can count so
 *   many, but a count that went below 0 is such a one.
 *
 * @see https://doi.org/10.1080/01621459.1927.10502953
 *   Wilson, E. B. (1927). Probable inference, the law of succession, and statistical
 *   inference. Journal of the American Statistical Association, 22 (158), 209-212.
 */
enum stats_status stats_wilson_interval(size_t successes, size_t trials, struct stats_interval *interval_out);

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
 * @param double percent
 *   The percentile, from 0.001 to 100, with at most three decimals, such as 97.5; 100 gives the
 *   largest value. A calculated one may have more of them by rounding: 100 * 0.07 is
 *   7.000000000000001. Round it first.
 * @param const double *values
 *   The values, in any order; each finite.
 * @param size_t count
 *   The number of values, at least 1.
 * @param double *percentile_out
 *   Receives the value, which may replace one of the array.
 *
 * @return enum stats_status
 *   STATS_OK, or why there is no percentile. STATS_BAD_ARGUMENT for a NULL pointer, without a
 *   value, and for a percentile outside 0.001 to 100 or with more than three decimals.
 *   STATS_NOT_FINITE for a value that is NaN or infinite.
 *
 * @see https://doi.org/10.1080/00031305.1996.10473566
 *   Hyndman, R. J. and Fan, Y. (1996). Sample quantiles in statistical packages. The
 *   American Statistician, 50 (4), 361-365. This is their definition 1.
 */
enum stats_status stats_percentile(double percent, const double *values, size_t count, double *percentile_out);

/**
 * What a list of numbers has in the middle, and how far they lie around it.
 *
 * There are two variances, and their names say which one it is:
 *
 * - The population's one divides by the number of values, n. It is right when the list has all the
 *   values that the question is about, and it is the one that scalers and normalizing layers use.
 * - The sample's one divides by n - 1. It is right when the values are some of many, and their mean
 *   is only an estimate too.
 */
struct stats_summary {

  /**
   * The number of values. A summary with 0 of them was never made.
   *
   * @var size_t count.
   */
  size_t count;

  /**
   * The mean of the values: their sum, as num_sum() of libnum gives it, divided by their number.
   *
   * @var double mean.
   */
  double mean;

  /**
   * What the rounding of the mean leaves: the mean of all distances from it. For values far from 0,
   * it can be as large as the distances themselves.
   *
   * @var double mean_correction.
   */
  double mean_correction;

  /**
   * The mean of the squared distances from the mean.
   *
   * @var double population_variance.
   */
  double population_variance;

  /**
   * The square root of population_variance. It is exactly 0 when all values are equal, so look at
   * it before you divide by it.
   *
   * @var double population_deviation.
   */
  double population_deviation;

  /**
   * The sum of the squared distances from the mean, divided by the number of values less 1. NaN for
   * a single value.
   *
   * @var double sample_variance.
   */
  double sample_variance;

  /**
   * The square root of sample_variance. NaN for a single value.
   *
   * @var double sample_deviation.
   */
  double sample_deviation;
};

/**
 * Give the mean of some values, their variance and their standard deviation.
 *
 * Formula: with n values, m = (1/n) * sum_i x_i, and the variance is (1/n) * sum_i (x_i - m)^2,
 * less the square of (1/n) * sum_i (x_i - m).
 *
 * This is the corrected two-pass algorithm. The last part would be 0 without rounding. It takes
 * away what the rounding of the mean adds, so the variance is also right for values that are far
 * from 0 and close to each other.
 *
 * When all values are equal, the mean is that value, and the variances and the deviations are
 * exactly 0.
 *
 * @param const double *values
 *   The values, each finite.
 * @param size_t count
 *   The number of values, at least 1.
 * @param struct stats_summary *summary_out
 *   Receives the results.
 *
 * @return enum stats_status
 *   STATS_OK, or why there is no summary. STATS_BAD_ARGUMENT for a NULL pointer, and without a
 *   value. STATS_NOT_FINITE for a value that is NaN or infinite, and when the sum of the values or
 *   of the squares doesn't fit in a double.
 *
 * @see https://doi.org/10.1080/00031305.1983.10483115
 *   Chan, T. F., Golub, G. H. and LeVeque, R. J. (1983). Algorithms for computing the sample
 *   variance: analysis and recommendations. The American Statistician, 37 (3), 242-247.
 */
enum stats_status stats_summarize(const double *values, size_t count, struct stats_summary *summary_out);

/**
 * One column of a table that has its rows one after the other. The numbers have names here, because
 * arguments of one type could change places without a warning.
 */
struct stats_column {

  /**
   * The table: row 0, then row 1, and so on.
   *
   * @var const double *values.
   */
  const double *values;

  /**
   * The number of rows.
   *
   * @var size_t row_count.
   */
  size_t row_count;

  /**
   * The number of values in a row.
   *
   * @var size_t column_count.
   */
  size_t column_count;

  /**
   * The column that is meant, from 0.
   *
   * @var size_t column.
   */
  size_t column;
};

/**
 * Give the mean of one column of a table, its variance and its standard deviation.
 *
 * @param const struct stats_column *column
 *   The column.
 * @param struct stats_summary *summary_out
 *   Receives the results, which are those of stats_summarize() for the values of the column.
 *
 * @return enum stats_status
 *   STATS_OK, or why there is no summary: what stats_summarize() refuses, and STATS_BAD_ARGUMENT
 *   for a column that the table doesn't have.
 */
enum stats_status stats_summarize_column(const struct stats_column *column, struct stats_summary *summary_out);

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
 * also a small chance is right in nearly all of its digits: to about 2 * event_count * DBL_EPSILON
 * of itself. Only below about 1e-300 a chance loses digits, and at the end it is 0. With events
 * of one probability, the chances are those of the binomial distribution.
 *
 * The time grows with the number of events times the number of chances.
 *
 * @param const double *probabilities
 *   The probability of each event, from 0 to 1, in any order.
 * @param size_t event_count
 *   The number of events. With 0, it is certain that none comes, and the array may be NULL.
 * @param double *chances_out
 *   Receives the chances: that no event comes, that exactly one comes, and so on. More than
 *   event_count events have the chance 0.
 * @param size_t chance_count
 *   How many chances there are, at least 1: the length of the array. With event_count + 1, or more,
 *   all chances together are 1, but for the rounding. With fewer, the missing part is the chance
 *   that more events come.
 *
 * @return enum stats_status
 *   STATS_OK, or why nothing is written. STATS_NO_PROBABILITY for a probability outside 0 to 1, or
 *   NaN. STATS_BAD_ARGUMENT for a NULL array, without a place for a chance, and when the two arrays
 *   share a part.
 *
 * @see https://doi.org/10.1109/TR.1984.5221843
 *   Barlow, R. E. and Heidtmann, K. D. (1984). Computing k-out-of-n system reliability. IEEE
 *   Transactions on Reliability, R-33 (4), 322-323.
 */
enum stats_status stats_poisson_binomial(const double *probabilities, size_t event_count, double *chances_out, size_t chance_count);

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
 *   The number of simulated values. With 0, the p-value is 1, and the array may be NULL.
 * @param double tie_tolerance
 *   The tolerance for a tie, such as 1e-9; not negative, and 0 for exact ties only.
 * @param double *p_value_out
 *   Receives the p-value, above 0 and at most 1.
 *
 * @return enum stats_status
 *   STATS_OK, or why there is no p-value. STATS_NOT_FINITE when the observed value or a simulated
 *   one is NaN, and when the tolerance times a finite observed value doesn't fit in a double.
 *   STATS_BAD_ARGUMENT for a NULL pointer, and for a tolerance that is negative, NaN or infinite.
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
enum stats_status stats_monte_carlo_p_value(double observed, const double *simulated, size_t count, double tie_tolerance, double *p_value_out);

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
 * value or a simulated one is NaN, or when the tolerance times its observed value doesn't fit
 * in a double: it gets NaN, and the other tests get theirs.
 *
 * @param const double *observed
 *   The observed values, one for each test.
 * @param const struct stats_simulations *simulations
 *   The simulated values of all tests.
 * @param double tie_tolerance
 *   The tolerance for a tie, as for stats_monte_carlo_p_value(), the same for all tests.
 * @param double *p_values_out
 *   Receives the p-values, one for each test.
 *
 * @return enum stats_status
 *   STATS_OK, also when a test gets NaN, and for 0 tests. Otherwise STATS_BAD_ARGUMENT, and nothing
 *   is written: for a NULL pointer, for a tolerance that is negative, NaN or infinite, and when the
 *   p-values share a part with another array.
 */
enum stats_status stats_monte_carlo_p_values(const double *observed, const struct stats_simulations *simulations, double tie_tolerance, double *p_values_out);

#endif // STATS_H
