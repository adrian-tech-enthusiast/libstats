# libstats

| **Language** | **Coverage** |
|---|---|
| ![C11](.github/language.svg) | [![coverage](.github/coverage.svg)](https://github.com/adrian-tech-enthusiast/libstats/actions/workflows/unit-tests.yml) |

A C library for statistics: combinations, the chi-square statistic, the Holm adjustment for several
tests, the Wilson interval, percentiles, the order of values, the mean and the spread, how many of
several events come, p-values from simulations, and the search for a cycle. The statistics follow
published papers, such as [Holm's of 1979](https://www.jstor.org/stable/4615733) and
[Wilson's of 1927](https://doi.org/10.1080/01621459.1927.10502953).

## Features

- **Combinations without overflow:** `stats_combinations()` gives C(n, k) exactly, or says that it
  doesn't fit in a `size_t`. Each step is reduced and checked before it is multiplied.
- **Every combination in its turn:** `stats_next_combination()` goes from one to the next, and tells
  the last one from an array that holds no combination.
- **A chi-square that shows bad input:** a NULL array, or a count that is negative or not finite, is
  refused, and the statistic is NaN then, never the 0 of a perfect fit.
- **Bins that expect enough:** `stats_chi_square_pooled()` puts neighboring bins together, until
  each pool expects the least count that you ask for, such as 5, and compares the pools. A sum that
  only the rounding keeps below it counts as enough.
- **Holm's adjustment for several tests:** each test gets its adjusted p-value, in the order of the
  input, and equal p-values get equal ones. `stats_holm_adjust_chosen()` takes some of the tests and
  leaves the places of the others as they are. 40,000 tests take a few milliseconds.
- **The order of values:** `stats_order_from_largest()` and `stats_order_from_smallest()` write the
  places of the values, and the values stay where they are. Equal ones come in the order of their
  places, so the result is the same on each computer.
- **An interval inside [0, 1]:** both ends of the Wilson interval, the one at 95% confidence, stay
  there for every count.
- **Percentiles at the right rank:** `stats_percentile()` counts the rank in whole numbers, so no
  rounding moves it, and the result is always one of the values.
- **The mean and the spread:** `stats_summarize()` corrects what the rounding of the mean does to
  the variance, and gives both variances under names that say which one it is.
  `stats_summarize_column()` does it for a column of a table, and `stats_measure_spread()` is the
  short form for many short rows, compiled into the caller.
- **How many events come:** `stats_poisson_binomial()` gives the chance that none, one, two or more
  events come, when each one has a probability of its own. Nothing is subtracted, so also a small
  chance is right in nearly all of its digits.
- **P-values that are never 0:** `stats_monte_carlo_p_value()` counts the simulations at or above
  the observed value, and that value as one of the results. It sees a tie also when the last bits
  differ. A simulation without a result (a `NaN`) gives no p-value. `stats_monte_carlo_p_values()`
  does it for several tests, whose simulated values stand in one array.
- **A cycle in a list of events:** `stats_periodogram_find_strongest()` says in which rhythm they
  come back best, such as each seventh day.
- **A reason for each refusal:** a function that refuses a call says why, and there is a sentence
  for each reason.
- **No allocation and no state:** every function only calculates, with `double`, or exactly with
  whole numbers. So several threads can use them at the same time. Only the periodogram needs
  memory, and there each thread needs an object of its own.

## Standards and papers

| Source | What the library takes from it | Where |
|---|---|---|
| Karl Pearson, [On the criterion that a given system of deviations from the probable in the case of a correlated system of variables is such that it can be reasonably supposed to have arisen from random sampling](https://doi.org/10.1080/14786440009463897) (Philosophical Magazine, 1900) | the chi-square statistic | `stats_chi_square()`, `stats_chi_square_pooled()` |
| Sture Holm, [A simple sequentially rejective multiple test procedure](https://www.jstor.org/stable/4615733) (Scandinavian Journal of Statistics, 1979) | the procedure, as one adjusted p-value for each test | `stats_holm_adjust()`, `stats_holm_adjust_chosen()` |
| Edwin B. Wilson, [Probable inference, the law of succession, and statistical inference](https://doi.org/10.1080/01621459.1927.10502953) (Journal of the American Statistical Association, 1927) | the interval of a proportion | `stats_wilson_interval()` |
| Rob J. Hyndman and Yanan Fan, [Sample quantiles in statistical packages](https://doi.org/10.1080/00031305.1996.10473566) (The American Statistician, 1996), definition 1 | the percentile by the nearest rank | `stats_percentile()` |
| Tony F. Chan, Gene H. Golub and Randall J. LeVeque, [Algorithms for computing the sample variance: analysis and recommendations](https://doi.org/10.1080/00031305.1983.10483115) (The American Statistician, 1983) | the corrected two-pass algorithm for the variance | `stats_summarize()`, `stats_summarize_column()`, `stats_measure_spread()` |
| R. E. Barlow and K. D. Heidtmann, [Computing k-out-of-n system reliability](https://doi.org/10.1109/TR.1984.5221843) (IEEE Transactions on Reliability, 1984) | the chances of each number of events, one event after the other | `stats_poisson_binomial()` |
| Belinda Phipson and Gordon K. Smyth, [Permutation p-values should never be zero](https://doi.org/10.2202/1544-6115.1585) (Statistical Applications in Genetics and Molecular Biology, 2010; also on [arXiv](https://arxiv.org/abs/1603.05766)), section 4 | the p-value (b + 1) / (m + 1) | `stats_monte_carlo_p_value()`, `stats_monte_carlo_p_values()` |
| Anthony C. Davison and David V. Hinkley, [Bootstrap methods and their application](https://doi.org/10.1017/CBO9780511802843) (Cambridge University Press, 1997), chapter 4 | the same p-value | `stats_monte_carlo_p_value()`, `stats_monte_carlo_p_values()` |
| Arthur Schuster, [On the investigation of hidden periodicities with application to a supposed 26 day period of meteorological phenomena](https://doi.org/10.1029/TM003i001p00013) (Terrestrial Magnetism, 1898) | the periodogram | `stats_periodogram_find_power()`, `stats_periodogram_find_strongest()` |

What is different:

- Holm's procedure rejects one test after the other. Here each test gets its adjusted p-value, and
  those at or below your level are the tests that the procedure rejects.
- The Wilson interval has one level of confidence, 95%.
- Section 4 of Phipson and Smyth assumes that no two values are equal. `stats_monte_carlo_p_value()`
  counts a value that is equal, or closer than your tolerance.

The others follow no paper: `stats_combinations()` computes the definition of C(n, k),
`stats_next_combination()` takes the combinations in the order of a dictionary, `stats_pool_bins()`
fills one pool of bins after the other, `stats_pool_counts()` puts other counts into the same pools,
and the two functions for an order sort the places with a heap.

## Requirements

You need a C11 compiler, such as `gcc` or `clang`. This library comes first:

| Library | Version | What it does here |
|---|---|---|
| [liballocator](https://github.com/adrian-tech-enthusiast/liballocator#installation) | [4.3.0](https://github.com/adrian-tech-enthusiast/liballocator/releases/tag/v4.3.0) or later | gives the memory of a periodogram, and tells whether results would be written over what they are made from |

The build also needs this one, which is only headers. `.github/build.sh` fetches it. A program needs
it too when it includes `stats_spread.h`, and not for the other headers:

| Library | Version | What it does here |
|---|---|---|
| [libnum](https://github.com/adrian-tech-enthusiast/libnum#installation) | [2.2.1](https://github.com/adrian-tech-enthusiast/libnum/releases/tag/v2.2.1) or later | answers small questions about numbers |

Only a periodogram needs memory.

Only the tests need [libtest](https://github.com/adrian-tech-enthusiast/libtest), and
`.github/build.sh` fetches it.

## Installation

The newest version is on the
[releases page](https://github.com/adrian-tech-enthusiast/libstats/releases). These commands install
version 3.1.1:

1. Download the library and its four headers:

   ```bash
   VERSION=v3.1.1
   sudo curl -fL https://github.com/adrian-tech-enthusiast/libstats/releases/download/$VERSION/libstats.so.3 -o /usr/local/lib/libstats.so.3
   sudo ln -sf libstats.so.3 /usr/local/lib/libstats.so
   for header in stats stats_status_codes stats_periodogram stats_spread; do
     sudo curl -fL https://raw.githubusercontent.com/adrian-tech-enthusiast/libstats/$VERSION/include/$header.h -o /usr/local/include/$header.h
   done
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
#include <stdlib.h>
#include <stats.h>

int main(void) {
  size_t combination_count = 0;
  enum stats_status status = stats_combinations(49, 6, &combination_count);
  if (status != STATS_OK) {
    const char *reason = stats_status_text(status);
    fprintf(stderr, "%s\n", reason);
    return EXIT_FAILURE;
  }
  printf("C(49, 6) = %zu\n", combination_count);

  // How often each of two categories came, and how often it was expected.
  const double observed[] = {6.0, 2.0};
  const double expected[] = {4.0, 4.0};
  double chi_square = 0.0;
  status = stats_chi_square(observed, expected, 2, &chi_square);
  if (status != STATS_OK) {
    const char *reason = stats_status_text(status);
    fprintf(stderr, "Error: %s\n", reason);
    return EXIT_FAILURE;
  }
  printf("chi-square = %.1f\n", chi_square);
  return EXIT_SUCCESS;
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
#include <stdlib.h>
#include <stats.h>

int main(void) {
  const double simulated[] = {4.0, 7.0, 5.0, 9.0, 3.0, 6.0, 5.0, 8.0, 2.0, 6.0};

  // 90 percent of the simulated games had this many points or fewer.
  double percentile = 0.0;
  enum stats_status status = stats_percentile(90, simulated, 10, &percentile);
  if (status != STATS_OK) {
    const char *reason = stats_status_text(status);
    fprintf(stderr, "Error: %s\n", reason);
    return EXIT_FAILURE;
  }
  printf("90th percentile = %.1f\n", percentile);

  // How often chance alone gives 9 points or more.
  double p_value = 0.0;
  status = stats_monte_carlo_p_value(9.0, simulated, 10, 1e-9, &p_value);
  if (status != STATS_OK) {
    const char *reason = stats_status_text(status);
    fprintf(stderr, "Error: %s\n", reason);
    return EXIT_FAILURE;
  }
  printf("p-value = %.3f\n", p_value);
  return EXIT_SUCCESS;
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
#include <stdlib.h>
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
  if (step != STATS_STEP_END) {
    fprintf(stderr, "Error: the array holds no pair of places in rising order.\n");
    return EXIT_FAILURE;
  }
  return EXIT_SUCCESS;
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
#include <stdlib.h>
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
  enum stats_status status = stats_monte_carlo_p_values(points, &simulations, 1e-9, p_values);
  if (status != STATS_OK) {
    const char *reason = stats_status_text(status);
    fprintf(stderr, "Error: %s\n", reason);
    return EXIT_FAILURE;
  }
  printf("p-values = %.1f and %.1f\n", p_values[0], p_values[1]);
  return EXIT_SUCCESS;
}
```

It prints:

```text
p-values = 0.2 and 0.6
```

### Example 5: some of the tests in Holm's procedure

Three tests ran, and the second one is only reported. So the other two are adjusted as if it hadn't
run. The order says which of them has the smallest p-value:

```c
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <stats.h>

int main(void) {
  const double p_values[] = {0.01, 0.04, 0.03};
  const bool is_chosen[] = {true, false, true};
  double adjusted[3] = {0.0};
  size_t order[3] = {0};
  enum stats_status status = stats_holm_adjust_chosen(p_values, is_chosen, adjusted, order, 3);
  if (status != STATS_OK) {
    const char *reason = stats_status_text(status);
    fprintf(stderr, "Error: %s\n", reason);
    return EXIT_FAILURE;
  }
  printf("adjusted = %.2f and %.2f\n", adjusted[0], adjusted[2]);
  printf("test %zu has the smallest p-value\n", order[0] + 1);
  return EXIT_SUCCESS;
}
```

It prints:

```text
adjusted = 0.02 and 0.03
test 1 has the smallest p-value
```

### Example 6: how many of three machines fail

Three machines fail within a year with the probabilities 10%, 20% and 50%, each one on its own:

```c
#include <stdio.h>
#include <stdlib.h>
#include <stats.h>

int main(void) {
  const double probabilities[] = {0.1, 0.2, 0.5};
  double chances[4];
  enum stats_status status = stats_poisson_binomial(probabilities, 3, chances, 4);
  if (status != STATS_OK) {
    const char *reason = stats_status_text(status);
    fprintf(stderr, "Error: %s\n", reason);
    return EXIT_FAILURE;
  }
  for (size_t n = 0; n <= 3; n++) {
    printf("%zu fail: %.2f\n", n, chances[n]);
  }
  return EXIT_SUCCESS;
}
```

It prints:

```text
0 fail: 0.36
1 fail: 0.49
2 fail: 0.14
3 fail: 0.01
```

### Example 7: put bins together that expect too few

With few expected counts in a bin, one count more or less moves the chi-square statistic far. So the
bins are put together until each pool expects at least 5:

```c
#include <stdio.h>
#include <stdlib.h>
#include <stats.h>

int main(void) {
  const double observed[] = {3.0, 1.0, 4.0, 8.0, 4.0};
  const double expected[] = {1.0, 4.0, 6.0, 7.0, 2.0};
  double statistic = 0.0;
  size_t pool_count = 0;
  enum stats_status status = stats_chi_square_pooled(5.0, observed, expected, 5, &statistic, &pool_count);
  if (status != STATS_OK) {
    const char *reason = stats_status_text(status);
    fprintf(stderr, "Error: %s\n", reason);
    return EXIT_FAILURE;
  }
  printf("%zu pools, chi-square = %.2f\n", pool_count, statistic);
  return EXIT_SUCCESS;
}
```

It prints:

```text
3 pools, chi-square = 1.87
```

To see the pools themselves, call `stats_pool_bins()` and `stats_pool_counts()`.

### Example 8: the three best of some players

The order gives the places of the values, so the names can stay in an array of their own:

```c
#include <stdio.h>
#include <stdlib.h>
#include <stats.h>

int main(void) {
  const char *const players[] = {"Ana", "Ben", "Cleo", "Dan", "Eva"};
  const double points[] = {12.0, 31.0, 7.0, 31.0, 20.0};
  size_t order[5];
  enum stats_status status = stats_order_from_largest(points, order, 5);
  if (status != STATS_OK) {
    const char *reason = stats_status_text(status);
    fprintf(stderr, "Error: %s\n", reason);
    return EXIT_FAILURE;
  }
  for (size_t i = 0; i < 3; i++) {
    printf("%zu. %s with %.0f points\n", i + 1, players[order[i]], points[order[i]]);
  }
  return EXIT_SUCCESS;
}
```

It prints:

```text
1. Ben with 31 points
2. Dan with 31 points
3. Eva with 20 points
```

### Example 9: the mean and the spread of a sample

Five parts were weighed out of a whole box, so the deviation is the one of a sample:

```c
#include <stdio.h>
#include <stdlib.h>
#include <stats.h>

int main(void) {
  const double grams[] = {10.1, 9.8, 10.3, 9.9, 10.4};
  struct stats_summary summary;
  enum stats_status status = stats_summarize(grams, 5, &summary);
  if (status != STATS_OK) {
    const char *reason = stats_status_text(status);
    fprintf(stderr, "Error: %s\n", reason);
    return EXIT_FAILURE;
  }
  printf("mean = %.2f, deviation = %.3f\n", summary.mean, summary.sample_deviation);
  return EXIT_SUCCESS;
}
```

It prints:

```text
mean = 10.10, deviation = 0.255
```

For all parts that there are, `population_deviation` is the right one.

### Example 10: a cycle in a list of events

A machine stopped on these days of four weeks, counted from 0. The question is whether there is a
rhythm:

```c
#include <stdio.h>
#include <stdlib.h>
#include <stats_periodogram.h>

int main(void) {
  const size_t days[] = {0, 7, 8, 14, 21};
  struct stats_periodogram *periodogram = NULL;
  enum stats_status status = stats_periodogram_create(28, &periodogram);
  if (status != STATS_OK) {
    const char *reason = stats_status_text(status);
    fprintf(stderr, "Error: %s\n", reason);
    return EXIT_FAILURE;
  }
  struct stats_cycle cycle;
  status = stats_periodogram_find_strongest(periodogram, days, 5, &cycle);
  stats_periodogram_destroy(&periodogram);
  if (status != STATS_OK) {
    const char *reason = stats_status_text(status);
    fprintf(stderr, "Error: %s\n", reason);
    return EXIT_FAILURE;
  }
  printf("%zu cycles in 28 days, power = %.2f\n", cycle.frequency, cycle.power);
  return EXIT_SUCCESS;
}
```

It prints:

```text
4 cycles in 28 days, power = 0.79
```

So the machine stops about each seventh day. Whether such a power is too large for chance is a
question for simulations: search in many lists of random days too, and take
`stats_monte_carlo_p_value()`.

### Compiling

Save an example as `my_program.c`, and link it with the library:

```bash
gcc -o my_program my_program.c -lstats
```

## API

Each function is described in [`include/stats.h`](include/stats.h),
[`include/stats_spread.h`](include/stats_spread.h) or
[`include/stats_periodogram.h`](include/stats_periodogram.h):

| Function | What it does |
|---|---|
| `enum stats_status stats_combinations(size_t item_count, size_t chosen_count, size_t *combinations_out)` | counts the ways to choose some of the items: C(n, k) |
| `enum stats_step stats_next_combination(size_t *combination, size_t chosen_count, size_t largest)` | goes from one combination to the next, as a dictionary orders them |
| `enum stats_status stats_chi_square(const double *observed, const double *expected, size_t bin_count, double *statistic_out)` | gives Pearson's chi-square statistic |
| `enum stats_status stats_pool_bins(double least_expected, double *expected, struct stats_pools *pools)` | puts neighboring bins together, until each pool expects enough |
| `enum stats_status stats_pool_counts(const struct stats_pools *pools, const double *counts, double *pooled_out)` | puts other counts, such as the observed ones, into the same pools |
| `enum stats_status stats_chi_square_pooled(double least_expected, const double *observed, const double *expected, size_t bin_count, double *statistic_out, size_t *pool_count_out)` | pools the bins and compares them, in one call and without an array |
| `enum stats_status stats_holm_adjust(const double *p_values, double *adjusted_out, size_t *order_out, size_t count)` | adjusts the p-values of several tests with Holm's procedure, and gives their order |
| `enum stats_status stats_holm_adjust_chosen(const double *p_values, const bool *is_chosen, double *adjusted_out, size_t *order_out, size_t count)` | does it for some of the tests, as if there were no others |
| `enum stats_status stats_order_from_largest(const double *values, size_t *order_out, size_t count)` | writes the places of the values, from the largest one to the smallest |
| `enum stats_status stats_order_from_smallest(const double *values, size_t *order_out, size_t count)` | writes them from the smallest one to the largest |
| `enum stats_status stats_wilson_interval(size_t successes, size_t trials, struct stats_interval *interval_out)` | gives Wilson's interval of a proportion, at 95% confidence |
| `enum stats_status stats_percentile(double percent, const double *values, size_t count, double *percentile_out)` | finds a percentile by the nearest rank |
| `enum stats_status stats_summarize(const double *values, size_t count, struct stats_summary *summary_out)` | gives the mean, both variances and both standard deviations |
| `enum stats_status stats_summarize_column(const struct stats_column *column, struct stats_summary *summary_out)` | does it for one column of a table |
| `struct stats_spread stats_measure_spread(const double *values, size_t count)` | gives the mean, its correction and the variance of a population, without a call into the library; all three are NaN where `stats_summarize()` refuses |
| `enum stats_status stats_poisson_binomial(const double *probabilities, size_t event_count, double *chances_out, size_t chance_count)` | gives the chances that none, one, two or more events come |
| `enum stats_status stats_monte_carlo_p_value(double observed, const double *simulated, size_t count, double tie_tolerance, double *p_value_out)` | compares a result with simulated ones: (1 + b) / (1 + count) |
| `enum stats_status stats_monte_carlo_p_values(const double *observed, const struct stats_simulations *simulations, double tie_tolerance, double *p_values_out)` | does it for several tests |
| `enum stats_status stats_periodogram_create(size_t length, struct stats_periodogram **periodogram_out)` | makes a periodogram for sequences of one length |
| `void stats_periodogram_destroy(struct stats_periodogram **periodogram)` | gives its memory back, and sets the pointer to `NULL`; `NULL` does nothing |
| `enum stats_status stats_periodogram_find_power(const struct stats_periodogram *periodogram, size_t frequency, const size_t *places, size_t event_count, double *power_out)` | gives the power of one frequency |
| `enum stats_status stats_periodogram_find_strongest(const struct stats_periodogram *periodogram, const size_t *places, size_t event_count, struct stats_cycle *cycle_out)` | finds the frequency with the largest power |

The headers also have these types:

| Name | What it is |
|---|---|
| `enum stats_step` | What `stats_next_combination()` answers: `STATS_STEP_TAKEN`, `STATS_STEP_END` or `STATS_STEP_REFUSED`. |
| `struct stats_pools` | The pool of each bin, the number of bins and the number of pools. |
| `struct stats_interval` | The lower and the upper end of a range. |
| `struct stats_summary` | The count, the mean, the variances and the deviations. |
| `struct stats_spread` | The mean, its correction and the variance of a population. |
| `struct stats_column` | One column of a table that has its rows one after the other. |
| `struct stats_simulations` | The simulated values of several tests in one array. |
| `struct stats_periodogram` | What the lists of one length need. Its fields are for the library only. |
| `struct stats_cycle` | A frequency and its power. |

[`include/stats_status_codes.h`](include/stats_status_codes.h) has every reason for a refused call,
and `stats_status_text()`, which gives the sentence for one. A single number becomes NaN then, a
count 0, and an array stays as it is. No function prints anything.

A function that gets a count refuses one that no array can have, before it reads a number. A count
that went below 0, such as the rows without the headers, is such a one: `STATS_TOO_LARGE`.

## How it is built

Each file in `src/` has one subject. Two of them serve others: `counts.c` the files for bins, and
`order.c` the one for Holm's procedure:

| File | What it does |
|---|---|
| `combinations.c` | counts the ways to choose some of the items, and goes through them |
| `chi_square.c` | compares counts with the expected ones |
| `chi_square_pooled.c` | does it for pools of bins, in one pass |
| `counts.c` | looks at the counts of bins, and calculates the term of one bin |
| `pool_bins.c` | puts bins together that expect too few counts, and other counts in the same way |
| `holm.c` | adjusts the p-values of several tests, of all or of the chosen ones |
| `order.c` | writes the places of values in their order |
| `wilson.c` | gives the interval of a proportion |
| `percentile.c` | finds a percentile without sorting |
| `summary.c` | gives the mean and the spread of a list or of a column, with the parts in `stats_spread.h` |
| `poisson_binomial.c` | gives the chances of how many events come |
| `p_value.c` | compares a result with simulated ones, for one test or for several |
| `periodogram.c` | finds a cycle in a list of events |
| `status_codes.c` | the sentence for each status |

What they share comes from other libraries.
[libnum](https://github.com/adrian-tech-enthusiast/libnum) has the questions about numbers, such as
whether one is finite and not negative. They stand in headers, so they are compiled into this
library. `allocator_are_apart()` of liballocator tells whether results would share a byte
with what is read.

The algorithm for the mean and the variance stands once, in `include/stats_spread.h`. Its functions
are `static inline`, so a program that measures many short rows doesn't pay for a call each time.
`summary.c` uses the same ones. Those whose names begin with `stats_internal_` are for the library
only. The results have the same bits as those of the library when the program is compiled with
`-ffp-contract=off`, as the library is. Without it, a compiler may join a product and the sum behind
it into one step, which rounds once and not twice.

Holm's procedure stands once in `holm.c`, for a family of tests. For `stats_holm_adjust()`, the
family is every test, and for `stats_holm_adjust_chosen()` the chosen ones. The places of the tests
are sorted, and then one pass is enough.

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
