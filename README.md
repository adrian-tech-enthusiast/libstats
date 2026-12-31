# libstats

| **Language** | **Coverage** |
|---|---|
| ![C11](.github/language.svg) | [![coverage](.github/coverage.svg)](https://github.com/adrian-tech-enthusiast/libstats/actions/workflows/unit-tests.yml) |

A C library for statistics: combinations, the chi-square statistic, the Holm adjustment for several
tests, the Wilson interval, percentiles, how many of several events come, and p-values from
simulations. The statistics follow published papers, such as
[Holm's of 1979](https://www.jstor.org/stable/4615733) and
[Wilson's of 1927](https://doi.org/10.1080/01621459.1927.10502953).

## Features

- **Combinations without overflow:** `stats_combinations()` gives C(n, k) exactly, or 0 when it
  doesn't fit in a `size_t`. Each step is reduced and checked before it is multiplied.
- **Every combination in its turn:** `stats_next_combination()` goes from one to the next, and tells
  the last one from an array that holds no combination.
- **A chi-square that shows bad input:** a NULL array, or a count that is negative or not finite,
  gives `NAN`, never the 0 of a perfect fit.
- **Bins that expect enough:** `stats_pool_bins()` puts neighboring bins together, until each pool
  expects the least count that you ask for, such as 5. A sum that only the rounding keeps below it
  counts as enough.
- **Holm's adjustment for several tests:** each test gets its adjusted p-value, in the order of the
  input, and equal p-values get equal ones. `stats_holm_adjust_chosen()` takes some of the tests and
  leaves the places of the others as they are.
- **An interval inside [0, 1]:** both ends of the Wilson interval, the one at 95% confidence, stay
  there for every count.
- **Percentiles at the right rank:** `stats_percentile()` counts the rank in whole numbers, so no
  rounding moves it, and the result is always one of the values.
- **How many events come:** `stats_poisson_binomial()` gives the chance that none, one, two or more
  events come, when each one has a probability of its own. Nothing is subtracted, so also a small
  chance is right in nearly all of its digits.
- **P-values that are never 0:** `stats_monte_carlo_p_value()` counts the simulations at or above
  the observed value, and that value as one of the results. It sees a tie also when the last bits
  differ. A simulation without a result (a `NaN`) gives no p-value. `stats_monte_carlo_p_values()`
  does it for several tests, whose simulated values stand in one array.
- **No allocation and no state:** every function only calculates, with `double`, or exactly with
  whole numbers.

## Standards and papers

| Source | What the library takes from it | Where |
|---|---|---|
| Karl Pearson, [On the criterion that a given system of deviations from the probable in the case of a correlated system of variables is such that it can be reasonably supposed to have arisen from random sampling](https://doi.org/10.1080/14786440009463897) (Philosophical Magazine, 1900) | the chi-square statistic | `stats_chi_square()` |
| Sture Holm, [A simple sequentially rejective multiple test procedure](https://www.jstor.org/stable/4615733) (Scandinavian Journal of Statistics, 1979) | the procedure, as one adjusted p-value for each test | `stats_holm_adjust()`, `stats_holm_adjust_chosen()` |
| Edwin B. Wilson, [Probable inference, the law of succession, and statistical inference](https://doi.org/10.1080/01621459.1927.10502953) (Journal of the American Statistical Association, 1927) | the interval of a proportion | `stats_wilson_interval()` |
| Rob J. Hyndman and Yanan Fan, [Sample quantiles in statistical packages](https://doi.org/10.1080/00031305.1996.10473566) (The American Statistician, 1996), definition 1 | the percentile by the nearest rank | `stats_percentile()` |
| R. E. Barlow and K. D. Heidtmann, [Computing k-out-of-n system reliability](https://doi.org/10.1109/TR.1984.5221843) (IEEE Transactions on Reliability, 1984) | the chances of each number of events, one event after the other | `stats_poisson_binomial()` |
| Belinda Phipson and Gordon K. Smyth, [Permutation p-values should never be zero](https://doi.org/10.2202/1544-6115.1585) (Statistical Applications in Genetics and Molecular Biology, 2010; also on [arXiv](https://arxiv.org/abs/1603.05766)), section 4 | the p-value (b + 1) / (m + 1) | `stats_monte_carlo_p_value()`, `stats_monte_carlo_p_values()` |
| Anthony C. Davison and David V. Hinkley, [Bootstrap methods and their application](https://doi.org/10.1017/CBO9780511802843) (Cambridge University Press, 1997), chapter 4 | the same p-value | `stats_monte_carlo_p_value()`, `stats_monte_carlo_p_values()` |

What is different:

- Holm's procedure rejects one test after the other. Here each test gets its adjusted p-value, and
  those at or below your level are the tests that the procedure rejects.
- The Wilson interval has one level of confidence, 95%.
- Section 4 of Phipson and Smyth assumes that no two values are equal. `stats_monte_carlo_p_value()`
  counts a value that is equal, or closer than your tolerance.

Three functions follow no paper. `stats_combinations()` computes the definition of C(n, k),
`stats_next_combination()` takes the combinations in the order of a dictionary, and
`stats_pool_bins()` fills one pool of bins after the other.

## Requirements

You need a C11 compiler, such as `gcc` or `clang`. This library comes first:

| Library | Version | What it does here |
|---|---|---|
| [liballocator](https://github.com/adrian-tech-enthusiast/liballocator#installation) | [3.3.0](https://github.com/adrian-tech-enthusiast/liballocator/releases/tag/v3.3.0) or later | tells whether results would be written over what they are made from |

The build also needs this one, which is only a header. `.github/build.sh` fetches it. A program that
uses libstats doesn't need it:

| Library | Version | What it does here |
|---|---|---|
| [libnum](https://github.com/adrian-tech-enthusiast/libnum#installation) | [1.9.0](https://github.com/adrian-tech-enthusiast/libnum/releases/tag/v1.9.0) or later | answers small questions about numbers |

The library allocates nothing.

Only the tests need [libtest](https://github.com/adrian-tech-enthusiast/libtest), and
`.github/build.sh` fetches it.

## Installation

The newest version is on the
[releases page](https://github.com/adrian-tech-enthusiast/libstats/releases). These commands install
version 2.6.0:

1. Download the library and its header:

   ```bash
   VERSION=v2.6.0
   sudo curl -fL https://github.com/adrian-tech-enthusiast/libstats/releases/download/$VERSION/libstats.so -o /usr/local/lib/libstats.so
   sudo curl -fL https://raw.githubusercontent.com/adrian-tech-enthusiast/libstats/$VERSION/include/stats.h -o /usr/local/include/stats.h
   ```

2. Tell the system where it is. The second command prints the path when it is found:

   ```bash
   sudo ldconfig
   ldconfig -p | grep libstats.so
   ```

To put the library into your program instead, download `libstats.a` from the same release, and
`liballocator.a` from the one of liballocator, and link them in this order, with the mathematics
library behind them:

```bash
gcc -o my_program my_program.c libstats.a liballocator.a -lm
```

To build the library yourself, clone the repository, run `.github/build.sh`, and then
`sudo .github/build.sh install`, which writes to `/usr/local`, or to the folder in `PREFIX`.

## Usage

### Example 1: combinations and a chi-square statistic

It counts the combinations of 6 out of 49, and computes a chi-square statistic over two categories:

```c
#include <stdio.h>
#include <stats.h>

int main(void) {
  size_t combination_count = stats_combinations(49, 6);
  printf("C(49, 6) = %zu\n", combination_count);

  // How often each of two categories came, and how often it was expected.
  const double observed[] = {6.0, 2.0};
  const double expected[] = {4.0, 4.0};
  double chi_square = stats_chi_square(observed, expected, 2);
  printf("chi-square = %.1f\n", chi_square);
  return 0;
}
```

It prints:

```text
C(49, 6) = 13983816
chi-square = 2.0
```

### Example 2: compare a result with simulated ones

A game was won with 9 points, and ten simulated games had the points below:

```c
#include <stdio.h>
#include <stats.h>

int main(void) {
  const double simulated[] = {4.0, 7.0, 5.0, 9.0, 3.0, 6.0, 5.0, 8.0, 2.0, 6.0};

  // 90 percent of the simulated games had this many points or fewer.
  double percentile = 0.0;
  if (stats_percentile(simulated, 10, 90, &percentile) != 0) {
    return 1;
  }
  printf("90th percentile = %.1f\n", percentile);

  // How often chance alone gives 9 points or more.
  double p_value = stats_monte_carlo_p_value(9.0, simulated, 10, 1e-9);
  printf("p-value = %.3f\n", p_value);
  return 0;
}
```

It prints:

```text
90th percentile = 8.0
p-value = 0.182
```

### Example 3: every pair of some players

It prints who plays against whom, when each of four players meets each other one once. The numbers
are places in the array, so the largest one is 3:

```c
#include <stdio.h>
#include <stats.h>

int main(void) {
  const char *const players[] = {"Ana", "Ben", "Cleo", "Dan"};
  size_t pair[] = {0, 1};
  enum stats_step step = STATS_STEP_TAKEN;
  while (step == STATS_STEP_TAKEN) {
    printf("%s and %s\n", players[pair[0]], players[pair[1]]);
    step = stats_next_combination(pair, 2, 3);
  }

  // Anything but the end is a mistake in the array.
  return (step == STATS_STEP_END) ? 0 : 1;
}
```

It prints:

```text
Ana and Ben
Ana and Cleo
Ana and Dan
Ben and Cleo
Ben and Dan
Cleo and Dan
```

### Example 4: the p-values of several tests

Two games were won, with 9 and with 5 points. For each one, there are four simulated games, and all
eight results stand in one array:

```c
#include <stdio.h>
#include <stats.h>

int main(void) {
  const double points[] = {9.0, 5.0};
  const double simulated_points[] = {
    4.0, 7.0, 5.0, 8.0, // The first game.
    6.0, 3.0, 5.0, 2.0, // The second one.
  };
  const struct stats_simulations simulations = {
    .values = simulated_points,
    .test_count = 2,
    .simulation_count = 4,
  };
  double p_values[2];
  if (stats_monte_carlo_p_values(points, &simulations, 1e-9, p_values) != 0) {
    return 1;
  }
  printf("p-values = %.1f and %.1f\n", p_values[0], p_values[1]);
  return 0;
}
```

It prints:

```text
p-values = 0.2 and 0.6
```

### Example 5: some of the tests in Holm's procedure

Three tests ran, and the second one is only reported. So the other two are adjusted as if it hadn't
run:

```c
#include <stdio.h>
#include <stats.h>

int main(void) {
  const double p_values[] = {0.01, 0.04, 0.03};
  const int is_chosen[] = {1, 0, 1};
  double adjusted[3] = {0.0};
  if (stats_holm_adjust_chosen(p_values, is_chosen, 3, adjusted) != 0) {
    return 1;
  }
  printf("adjusted = %.2f and %.2f\n", adjusted[0], adjusted[2]);
  return 0;
}
```

It prints:

```text
adjusted = 0.02 and 0.03
```

### Example 6: how many of three machines fail

Three machines fail within a year with the probabilities 10%, 20% and 50%, each one on its own:

```c
#include <stdio.h>
#include <stats.h>

int main(void) {
  const double probabilities[] = {0.1, 0.2, 0.5};
  double chances[4];
  if (stats_poisson_binomial(probabilities, 3, 3, chances) != 0) {
    return 1;
  }
  for (size_t n = 0; n <= 3; n++) {
    printf("%zu fail: %.2f\n", n, chances[n]);
  }
  return 0;
}
```

It prints:

```text
0 fail: 0.36
1 fail: 0.49
2 fail: 0.14
3 fail: 0.01
```

### Compiling

Save an example as `my_program.c`, and link it with the library:

```bash
gcc -o my_program my_program.c -lstats
```

## API

Each function is described in [`include/stats.h`](include/stats.h). Those that write their result
return a status: 0 is success, and 1 is a refused call, which writes nothing.
`stats_next_combination()` has three answers, and `stats_pool_bins()` gives the number of pools,
which is 0 for a refused call. No function prints anything.

### `stats_combinations()`

```c
size_t stats_combinations(size_t item_count, size_t chosen_count);
```

Returns C(n, k), the number of ways to choose k of n items.

More chosen items than there are give 0; none and all of them give 1. For any other call, 0 means
that C(n, k) doesn't fit in a `size_t`: the result is exact or refused, never a wrapped integer.

### `stats_next_combination()`

```c
enum stats_step stats_next_combination(size_t *combination, size_t chosen_count, size_t largest);
```

Changes an array that holds a combination, different numbers with the smallest first, into the next
one, as a dictionary orders them: 1 2 3 becomes 1 2 4. Write the first one yourself: 1, 2, ..., k
for the numbers from 1 to n, with n as the largest, or 0, 1, ..., k − 1 for the places of an array
with n items, with n − 1 as the largest.

| Answer | What it means |
|---|---|
| `STATS_STEP_TAKEN` | the array holds the next combination |
| `STATS_STEP_END` | the array still holds the last one |
| `STATS_STEP_REFUSED` | the array holds no combination, and stays as it is |

A NULL array, a number that isn't above the one before it, and one above the largest are refused.
`chosen_count == 0` has only the empty combination, so the first step is the end, also with NULL.

### `stats_chi_square()`

```c
double stats_chi_square(const double *observed, const double *expected, size_t count);
```

Returns Pearson's chi-square statistic over the bins, the sum of (O − E)² / E, one term per bin.

`count == 0` gives 0, the empty sum, whatever the arrays. A NULL array with bins to read, or a
negative or non-finite observed or expected count, gives `NAN`, never the perfect fit's 0. A bin
with an expected count of 0 contributes 0 when its observed count is 0, and gives `INFINITY` when
its observed count is above 0. A statistic that doesn't fit in a `double` is `INFINITY` too, and so
is one with a difference of more than about 1.3e154, whose square doesn't fit. A difference of less
than about 1.5e-162 adds 0.

### `stats_pool_bins()`

```c
size_t stats_pool_bins(double *expected, size_t bin_count, double least_expected, size_t *pools_out);
```

Puts neighboring bins together, until each pool of them expects at least `least_expected`, and
returns the number of pools. With few expected counts in a bin, one count more or less moves the
chi-square statistic far; 5 is the usual least count.

A pool takes one bin after the other, from the first to the last, as long as it expects fewer. When
the last pool still expects fewer, its sum goes to the pool before it. Afterwards, the first places
of `expected` have the counts of the pools, and `pools_out` has the pool of each bin, from 0.

A sum that is below the least count only because it is rounded counts as enough: 0.1, 0.2, 4.1 and
0.6 fill a pool of 5, although a `double` makes 4.999999999999999 of them.

Put the observed counts together the same way, and give both arrays to `stats_chi_square()`:

```c
const double observed[] = {3.0, 1.0, 4.0, 8.0, 4.0};
double expected[] = {1.0, 4.0, 6.0, 7.0, 2.0};
size_t pools[5];
size_t pool_count = stats_pool_bins(expected, 5, 5.0, pools); // 3 pools, which expect 5, 6 and 9.
double statistic = NAN;

// Without a pool, nothing was written to pools, and there is no statistic.
if (pool_count > 0) {
  double pooled[5] = {0.0};
  for (size_t bin = 0; bin < 5; bin++) {
    pooled[pools[bin]] += observed[bin]; // 4, 4 and 12.
  }
  statistic = stats_chi_square(pooled, expected, pool_count);
}
```

When all bins together expect fewer than `least_expected`, there is one pool. No bin, a NULL array,
an expected count or a least one that is negative or not finite, counts whose sum is above
`DBL_MAX / 2`, and two arrays that overlap give 0, and nothing is written. So look
at the 0 before you read `pools`. `stats_chi_square()` gives 0 for no pool, which looks like a
perfect fit.

### `stats_holm_adjust()`

```c
int stats_holm_adjust(const double *p_values, size_t count, double *adjusted_out);
```

Writes Holm's (1979) adjusted p-values of a family of tests, in the input's order, and returns 0.
Each test's adjusted p-value is the largest of (count − k) · w over the p-values w at or below its
own, k the number of p-values strictly below w, capped at 1: the step-down form with ties, so equal
p-values get equal adjusted ones.

Nothing is sorted: the function goes through all p-values twice for each test, so four times as many
tests take sixteen times as long. On a PC, 10,000 tests take less than a second, and 40,000 take
some seconds.

`count == 0` gives success and writes nothing, whatever the arrays. A p-value outside [0, 1] or NaN,
a NULL array with tests to read, a NULL output, and an output that overlaps the input are refused.

### `stats_holm_adjust_chosen()`

```c
int stats_holm_adjust_chosen(const double *p_values, const int *is_chosen, size_t count, double *adjusted_out);
```

Writes the adjusted p-values of the chosen tests, those with another number than 0 in `is_chosen`,
as if there were no other tests, and returns 0. `count` is the number of all tests. The p-value of a
test that isn't chosen is never read, and its place in `adjusted_out` stays as it is.

`count == 0`, and a choice without a test, give success and write nothing. A chosen p-value outside
[0, 1] or NaN, a NULL array with tests, and an output that overlaps an input are refused.

### `stats_wilson_interval()`

```c
int stats_wilson_interval(size_t successes, size_t trials, double *low_out, double *high_out);
```

Writes the two ends of the Wilson score interval of a binomial proportion at 95% confidence, and
returns 0. With z the 97.5% quantile of the normal distribution, `1.959963984540054`, they are
center ± half-width, and both are in [0, 1].

0 trials, more successes than trials, a NULL output and one place for both ends are refused.

### `stats_percentile()`

```c
int stats_percentile(const double *values, size_t count, double percent, double *percentile_out);
```

Writes the k-th smallest value, with k = percent · count / 100 rounded up, and returns 0: the
nearest rank. The array stays as it is.

The percentile is from 0.001 to 100, with at most three decimals, so 2.5 and 97.5 are the ends of a
95% interval. 0 values, any other percentile, a value that isn't finite and a NULL pointer are
refused.

### `stats_poisson_binomial()`

```c
int stats_poisson_binomial(const double *probabilities, size_t count, size_t largest_event_count, double *chances_out);
```

Writes the chances that 0, 1, 2, ..., `largest_event_count` of the events come, and returns 0. Each
of the `count` events has a probability of its own, and they are independent of each other. This is
the Poisson binomial distribution; with events of one probability, it is the binomial one.

`chances_out` needs `largest_event_count + 1` places. With `count` or more as the largest number,
all chances together are 1, but for the rounding, and more than `count` events have the chance 0.
With a smaller number, the missing part is the chance that more events come.

The events are added one after the other, and nothing is subtracted from a chance. So each one is
right to about 2 · `count` · `DBL_EPSILON` of itself; only below about 1e-300 it loses digits.

`count == 0` gives the chance 1 for no event, whatever the array. A probability outside [0, 1] or
NaN, a NULL array with events, a NULL output, an output that overlaps the input, and arrays whose
bytes don't fit in a `size_t` are refused.

### `stats_monte_carlo_p_value()`

```c
double stats_monte_carlo_p_value(double observed, const double *simulated, size_t count, double tie_tolerance);
```

Returns (1 + b) / (count + 1), with b the number of simulated values at or above the observed one,
or at most `tie_tolerance` · max(1, |observed|) below it (Davison and Hinkley, 1997; Phipson and
Smyth, 2010).

`count == 0` gives 1, whatever the array. A NULL array with values to read, an observed or a
simulated NaN, and a tolerance that is negative or not finite give `NAN`. So does a tolerance that
is too large for a finite observed value: its product with max(1, |observed|) has to fit in a
`double`.

### `stats_monte_carlo_p_values()`

```c
int stats_monte_carlo_p_values(const double *observed, const struct stats_simulations *simulations, double tie_tolerance, double *p_values_out);
```

Writes the p-value of each test, the one that `stats_monte_carlo_p_value()` gives, and returns 0.
`struct stats_simulations` describes the simulated values of all tests:

| Field | What it is |
|---|---|
| `values` | the values, first all of test 0, then all of test 1; those of test t begin at `values[t * simulation_count]` |
| `test_count` | the number of tests |
| `simulation_count` | the number of simulations, which is the number of values of each test |

A test with an observed or a simulated NaN gets `NAN`, and so does one whose observed value is too
large for the tolerance, as above. The other tests get their p-values. A tolerance that is negative
or not finite, a NULL pointer with something to read or to write, an output that overlaps an input,
and arrays whose bytes don't fit in a `size_t` are refused.
`test_count == 0` gives success and writes nothing.

## How it is built

Each file in `src/` has one subject, and no file calls another one:

| File | What it does |
|---|---|
| `combinations.c` | counts the ways to choose some of the items, and goes through them |
| `chi_square.c` | compares counts with the expected ones |
| `pool_bins.c` | puts bins together that expect too few counts |
| `holm.c` | adjusts the p-values of several tests, of all or of the chosen ones |
| `wilson.c` | gives the interval of a proportion |
| `percentile.c` | finds a percentile without sorting |
| `poisson_binomial.c` | gives the chances of how many events come |
| `p_value.c` | compares a result with simulated ones, for one test or for several |

What they share comes from other libraries.
[libnum](https://github.com/adrian-tech-enthusiast/libnum) has the questions about numbers, such as
whether one is finite and not negative. It is one header, so its functions are compiled into this
library. `allocator_blocks_overlap()` of liballocator tells whether two arrays share a byte.

Holm's procedure stands once in `holm.c`, for a family of tests. For `stats_holm_adjust()`, the
family is every test, and for `stats_holm_adjust_chosen()` the chosen ones.

The way of `stats_percentile()` in `percentile.c` is the longest one. It reads the percentile as
thousandths, so that its rank is a whole number. It finds the smallest and the largest value.
Between them, it halves the range again and again and counts the values up to its middle, until one
number is left. So nothing is sorted or allocated, and the values stay as they are.

## Upgrading

[UPGRADING.md](UPGRADING.md) says what a program has to change for each new major version.

## Contributing

Bug reports and pull requests are welcome.

1. Fork the repository, and create a branch for your change.
2. Make the change with a test for it, and run `.github/build.sh`, which builds the library and runs
   the tests.
3. Open a pull request that says what you changed and why.

What you send in comes under Apache-2.0 too, as section 5 of the license says.

## License

[Apache License 2.0](LICENSE), from version 2.6.0 on. You may use, change and pass on the library,
also in a program that is closed or sold. The license, the copyright lines and [NOTICE](NOTICE) have
to stay with it, and a file that you change has to say so. The versions before stay under the GNU
General Public License v3.0.

To credit the library, name it with its author and its address:

> libstats by Adrián Morelos,
> https://github.com/adrian-tech-enthusiast/libstats

[CITATION.cff](CITATION.cff) has the same for a program that writes a list of references.

## Contact

Mr. Adrián Morelos, <adrian.tech.enthusiast@gmail.com>
