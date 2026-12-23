# libstats

| **Language** | **Coverage** |
|---|---|
| ![C11](.github/language.svg) | [![coverage](.github/coverage.svg)](https://github.com/adrian-tech-enthusiast/libstats/actions/workflows/unit-tests.yml) |

A C library with four functions for statistics: the number of combinations, the chi-square
statistic, the Holm adjustment for several tests, and the Wilson interval. The number of
combinations is exact. The other three calculate with `double`.

## Features

- **Combinations without overflow:** `stats_combinations()` gives C(n, k) exactly, or 0 when it
  doesn't fit in a `size_t`. Each step is reduced and checked before it is multiplied.
- **A chi-square that shows bad input:** a NULL array, or a count that is negative or not finite,
  gives `NAN`, never the 0 of a perfect fit.
- **Holm's adjustment for several tests:** each test gets its adjusted p-value, in the order of the
  input, and equal p-values get equal ones.
- **An interval inside [0, 1]:** both ends of the Wilson interval stay there for every count.
- **No allocation and no state:** all four only calculate.

## Requirements

You need a C compiler, such as `gcc` or `clang`.

## Installation

The newest version is on the
[releases page](https://github.com/adrian-tech-enthusiast/libstats/releases). These commands install
version 1.0.0:

1. Download the library and its header:

   ```bash
   VERSION=v1.0.0
   sudo curl -fL https://github.com/adrian-tech-enthusiast/libstats/releases/download/$VERSION/libstats.so -o /usr/local/lib/libstats.so
   sudo curl -fL https://raw.githubusercontent.com/adrian-tech-enthusiast/libstats/$VERSION/include/stats.h -o /usr/local/include/stats.h
   ```

2. Tell the system where it is. The second command prints the path when it is found:

   ```bash
   sudo ldconfig
   ldconfig -p | grep libstats.so
   ```

To put the library into your program instead, link `libstats.a` from the same release. To build both
yourself, clone the repository and run `.github/build.sh install`, which writes to `/usr/local`, or
to the folder in `PREFIX`.

## Usage

### Example

It counts the combinations of 6 out of 49, and computes a chi-square statistic over two categories:

```c
#include <stats.h>
#include <stdio.h>

int main(void) {
  printf("C(49, 6) = %zu\n", stats_combinations(49, 6));

  // How often each of two categories came, and how often it was expected.
  const double observed[] = {6.0, 2.0};
  const double expected[] = {4.0, 4.0};
  printf("chi-square = %.1f\n", stats_chi_square(observed, expected, 2));
  return 0;
}
```

It prints:

```text
C(49, 6) = 13983816
chi-square = 2.0
```

### Compiling

Save an example as `my_program.c`, and link it with the library:

```bash
gcc -o my_program my_program.c -lstats
```

## API

Each function is described in [`include/stats.h`](include/stats.h).

### `size_t stats_combinations(size_t n, size_t k)`

Returns C(n, k), the number of k-combinations of n items.

`k > n` gives 0, `k == 0` and `k == n` give 1, and `C(0, 0)` is 1. The value 0 also means C(n, k)
does not fit in `size_t`: the result is exact or refused, never a wrapped integer.

### `double stats_chi_square(const double *observed, const double *expected, size_t count)`

Returns Pearson's chi-square statistic over the bins, the sum of (O − E)² / E, one term per bin.

`count == 0` gives 0, the empty sum, whatever the arrays. A NULL array with bins to read, or a
negative or non-finite observed or expected count, gives `NAN`, never the perfect fit's 0. A bin
with an expected count of 0 contributes 0 when its observed count is 0, and gives `INFINITY` when
its observed count is above 0.

### `int stats_holm_adjust(const double *p_values, double *adjusted_out, size_t count)`

Returns Holm's (1979) adjusted p-values of a family of tests, in the input's order. Each test's
adjusted p-value is the largest of (count − k) · w over the p-values w at or below its own, k the
number of p-values strictly below w, capped at 1: the step-down form with ties, so equal p-values
get equal adjusted ones.

`count == 0` gives success and writes nothing, whatever the arrays. A p-value outside [0, 1] or NaN,
a NULL array with tests to read, and a NULL output are refused with 1, and nothing is printed.

### `int stats_wilson_interval(size_t successes, size_t trials, double *ci_low_out, double *ci_high_out)`

Returns the Wilson score interval of a binomial proportion at 95% confidence: with z the standard
normal's 0.975 quantile, `1.959963984540054`, the interval is center ± half-width, both ends clamped
to [0, 1].

0 trials, more successes than trials and a NULL output are refused with 1, and nothing is printed.

## Contributing

Bug reports and pull requests are welcome.

1. Fork the repository, and create a branch for your change.
2. Make the change with a test for it, and run `.github/build.sh`, which builds the library and runs
   the tests.
3. Open a pull request that says what you changed and why.

## License

This library is licensed under the GNU General Public License v3.0. See [LICENSE](LICENSE).

## Contact

Mr. Adrián Morelos, <adrian.tech.enthusiast@gmail.com>
