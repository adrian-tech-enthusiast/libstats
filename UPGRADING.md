# Upgrading libstats

What a program has to change for each new major version of libstats, with the newest first.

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
