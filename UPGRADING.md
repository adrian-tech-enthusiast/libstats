# Upgrading libstats

What a program has to change for each new major version of libstats, with the newest first.

## From version 2 to version 3

The numbers are the same as before, bit for bit.

**Look at each comparison with 1 first.** A function that refused a call gave 1 for every reason.
Now it says which one it was, so `status == 1` finds only some of the refusals. A comparison with 0
is still right, because `STATS_OK` is 0.

| Version 2 | Version 3 |
|---|---|
| `if (stats_percentile(values, count, 95, &value) != 0)` | `if (stats_percentile(95, values, count, &value) != STATS_OK)`: the percentile comes first now, and the compiler reports each old call |
| `stats_holm_adjust(p_values, count, adjusted)` | `stats_holm_adjust(p_values, adjusted, order, count)`: the count comes last, and the order of the tests is an answer too; the compiler reports each old call |
| `const int *is_chosen` of `stats_holm_adjust_chosen()` | `const bool *is_chosen`, and `order` before the count; the compiler reports each old call |
| `stats_wilson_interval(successes, trials, &low, &high)` | `stats_wilson_interval(successes, trials, &interval)`, with `interval.low` and `interval.high` of a `struct stats_interval` |
| `stats_poisson_binomial(p, count, most, chances)` | `stats_poisson_binomial(p, count, chances, most + 1)`: the last number is the length of the array |
| `size_t ways = stats_combinations(n, k);`, and 0 when it doesn't fit | `stats_combinations(n, k, &ways)`, and `STATS_TOO_LARGE`; 0 only means that there is no way |
| `double statistic = stats_chi_square(o, e, bins);`, and NaN for a wrong call | `stats_chi_square(o, e, bins, &statistic)`, and a status; the statistic is NaN too |
| `stats_chi_square()` without a bin gave 0 | It gives `STATS_BAD_ARGUMENT`: a perfect fit of nothing hides a mistake |
| `double p = stats_monte_carlo_p_value(x, simulated, count, tolerance);` | `stats_monte_carlo_p_value(x, simulated, count, tolerance, &p)`, and a status |
| A refused percentile or interval left the variable as it was | It becomes NaN, so that nobody goes on with an earlier number |
| `size_t pool_count = stats_pool_bins(e, bins, 5.0, pool_of_bin);` | `struct stats_pools pools = {.pool_of_bin = pool_of_bin, .bin_count = bins};` and `stats_pool_bins(5.0, e, &pools)`; the number is `pools.pool_count` |

These are shorter now, and give the same numbers:

| Version 2 | Version 3 |
|---|---|
| a loop that adds the observed counts to their pools | `stats_pool_counts(&pools, observed, pooled)` |
| `stats_pool_bins()`, that loop and `stats_chi_square()` | `stats_chi_square_pooled(5.0, observed, expected, bins, &statistic, &pool_count)` |
| a sort of your own, to find the largest values and their places | `stats_order_from_largest(values, order, count)` |
| a loop for the mean, and another one for the variance | `stats_summarize(values, count, &summary)` |

The library has four headers now. Install all of them.

The file of the library has its main version in its name now: `libstats.so.3`, with `libstats.so`
as a link to it. The README has both commands. A program that is linked again looks for
`libstats.so.3` then, and never starts with another main version.

## From version 1 to version 2

| Version 1 | Version 2 |
|---|---|
| `stats_holm_adjust(p_values, adjusted_out, count)` | `stats_holm_adjust(p_values, count, adjusted_out)`; the compiler reports each old call |
| `stats_holm_adjust()` with one array for the input and the output gave wrong numbers | It returns 1: use two arrays |
| `stats_wilson_interval()` with one variable for both ends lost the lower end | It returns 1: use two variables |
| `stats_monte_carlo_p_value()` with `NULL` and a count of 0 gave `NAN` | It gives 1 |
| `stats_monte_carlo_p_value()` counted every value as a tie when the product of the tolerance and the observed value didn't fit in a `double` | It gives `NAN` |
| `stats_monte_carlo_p_value()` counted a simulated `NaN` as a value below the observed one, which made the p-value smaller | It gives `NAN`: a simulation without a result is no evidence |
| `stats_percentile()` took a `size_t`, and C cut 97.5 to 97 | It takes a `double` with at most three decimals; a whole number needs no change |

All other calls give the same results, bit for bit.
