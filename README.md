## LibStats: A Small C Library of Exact Statistics Helpers.

`LibStats` provides four exact statistics helpers for C programs. `stats_combinations` computes the binomial coefficient C(n, k), the number of k-combinations of n items, exactly, or refuses with 0 when k > n or when the result does not fit in `size_t`, so a count is never a wrapped integer. `stats_chi_square` computes Pearson's chi-square statistic, the sum of (O − E)² / E over the bins, and gives `NAN` for invalid input, so bad input can never read as a perfect fit's 0. `stats_holm_adjust` gives the Holm-adjusted p-value of each test in a family of tests, in the input's order, the step-down form of Holm's (1979) procedure capped at 1, and refuses a p-value that is not a probability. `stats_wilson_interval` gives the Wilson score interval of a binomial proportion at 95% confidence, both ends clamped to [0, 1].

### Key Features

- **Exact binomial coefficients**: C(n, k) is built step by step with C(m, i) = C(m − 1, i − 1) · m / i, each step reduced by the gcd and its product checked before it is formed, so the result is exact or refused with 0.
- **A chi-square statistic that cannot mistake bad input for a perfect fit**: a NULL array with bins to read, or a negative or non-finite count, gives `NAN`, never 0.
- **Holm's procedure for a family of tests**: each test's adjusted p-value is the step-down's largest term over the p-values at or below its own, capped at 1, so equal p-values keep equal adjustments and the input's order is kept.
- **An interval that cannot leave [0, 1]**: the Wilson score interval's ends are clamped to [0, 1], so they are never below 0 or above 1 at any count.
- **No allocation, no state**: all four functions are pure computations, safe in hot loops.

### Prerequisites

Ensure you have a C compiler installed on your system, such as `gcc` or `clang`.

### Installation

To make sure you obtain the most updated stable version
of the [shared library](https://en.wikipedia.org/wiki/Library_(computing)#Shared_libraries) (a .so in
Unix/Linux), you'll download it from
its [official GitHub repository](https://github.com/adrian-tech-enthusiast/libstats).

First, confirm the latest version available in
their [releases page](https://github.com/adrian-tech-enthusiast/libstats/releases). At the time of this writing,
the most current stable version is `1.0.0`.

1. The following command will download the `1.0.0` release and save the shared library file at
   /usr/local/lib/libstats.so, which will make this library available system-wide:

    ```bash
    sudo curl -L "https://github.com/adrian-tech-enthusiast/libstats/releases/download/v1.0.0/libstats.so" -o /usr/local/lib/libstats.so
    ```

2. Next, we need to tell the loader it is available for use, so let us update the cache, invoke the `ldconfig` utility,
   which configures the system's dynamic loader. This configuration ensures that the loader will find the newly
   published library:

    ```bash
    sudo ldconfig;
    ```

   That should create a link to our shared library and update the cache so it is available for immediate use. To verify
   you can run:

    ```bash
    ldconfig -p | grep stats
    ```

3. Copy the library header file (`stats.h`) to where it can be included in one of the C compiler's search path.
   Typical locations are `/usr/include` and `/usr/local/include`:

    ```bash
    sudo curl -L "https://raw.githubusercontent.com/adrian-tech-enthusiast/libstats/v1.0.0/include/stats.h" -o /usr/local/include/stats.h;
    ```

   This allows the library header file to be included in your C project as follows:

    ```c
    #include <stdio.h>  /* standard input/output functions */
    #include <stats.h>  /* LibStats functions */
    ```

   Without this `#include`, the compiler would complain about missing declarations for the functions provided by the
   library.

4. Finally, in order to compile your code with the library, add the link flag to the library during the compilation of
   your C project:

    ```bash
    gcc -o my_program my_program.c -lstats
    ```

### Example Usage

```c
#include <stdio.h>
#include <stdlib.h>
#include <stats.h>

int main(void) {
  // The number of 6-combinations of 49 items: C(49, 6).
  size_t combinations = stats_combinations(49, 6);
  printf("C(49, 6) = %zu\n", combinations);
  if (combinations != 13983816) {
    fprintf(stderr, "Error: unexpected count.\n");
    return EXIT_FAILURE;
  }

  // Pearson's chi-square statistic over two categories.
  const double observed[] = {6.0, 2.0};
  const double expected[] = {4.0, 4.0};
  double statistic = stats_chi_square(observed, expected, 2);
  printf("chi-square = %.1f\n", statistic);
  if (statistic != 2.0) {
    fprintf(stderr, "Error: unexpected statistic.\n");
    return EXIT_FAILURE;
  }

  return EXIT_SUCCESS;
}
```

To compile your program, you might use a command like this, depending on your setup:

```bash
gcc -o my_program my_program.c -lstats
```

Replace `my_program.c` with the name of your source file. Make sure that the libstats is correctly linked.

### API

#### size_t stats_combinations(size_t n, size_t k)

Returns C(n, k), the number of k-combinations of n items.

`k > n` gives 0, `k == 0` and `k == n` give 1, and `C(0, 0)` is 1. The value 0 also means C(n, k) does not fit in
`size_t`: the result is exact or refused, never a wrapped integer.

#### double stats_chi_square(const double *observed, const double *expected, size_t count)

Returns Pearson's chi-square statistic over the bins, the sum of (O − E)² / E, one term per bin.

`count == 0` gives 0, the empty sum, whatever the arrays. A NULL array with bins to read, or a negative or non-finite
observed or expected count, gives `NAN`, never the perfect fit's 0. A bin with an expected count of 0 contributes 0 when
its observed count is 0, and gives `INFINITY` when its observed count is above 0.

#### int stats_holm_adjust(const double *p_values, double *adjusted_out, size_t count)

Returns Holm's (1979) adjusted p-values of a family of tests, in the input's order. Each test's adjusted p-value is the
largest of (count − k) · w over the p-values w at or below its own, k the number of p-values strictly below w, capped at
1 — the step-down form with ties, so equal p-values get equal adjusted ones.

`count == 0` gives success and writes nothing, whatever the arrays. A p-value outside [0, 1] or NaN, a NULL array with
tests to read, and a NULL output are refused: one error line to stderr and 1.

#### int stats_wilson_interval(size_t successes, size_t trials, double *ci_low_out, double *ci_high_out)

Returns the Wilson score interval of a binomial proportion at 95% confidence: with z the standard normal's 0.975
quantile, `1.959963984540054`, the interval is center ± half-width, both ends clamped to [0, 1].

0 trials, more successes than trials and a NULL output are refused: one error line to stderr and 1.

### License

This library is licensed under the `GNU General Public License v3.0` License. See the LICENSE file for details.
