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
 * @file chi_square_unit_tests.c
 * @brief The unit tests of stats_chi_square().
 *
 * Each statistic is worked out by hand, and is exact in a double: a whole number or a
 * fraction whose denominator is a power of 2. So the checks have no tolerance.
 */

#include <math.h>
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>
#include <test.h>
#include "../include/stats.h"
#include "chi_square_unit_tests.h"

/**
 * Room for the name of a check.
 */
#define NAME_SIZE 256

/**
 * The largest number of bins in a case.
 */
#define MOST_BINS 4

/**
 * Some bins and their statistic.
 */
struct chi_square_case {

  /**
   * What the case is, for the line of the check.
   *
   * @var const char *name.
   */
  const char *name;

  /**
   * The number of bins.
   *
   * @var size_t count.
   */
  size_t count;

  /**
   * The observed count of each bin.
   *
   * @var double observed[MOST_BINS].
   */
  double observed[MOST_BINS];

  /**
   * The expected count of each bin.
   *
   * @var double expected[MOST_BINS].
   */
  double expected[MOST_BINS];

  /**
   * The statistic.
   *
   * @var double statistic.
   */
  double statistic;
};

/**
 * The cases: ordinary counts, then bins without an expected count, then counts so large
 * that their difference or its square leaves the range of a double, and then invalid
 * counts. An invalid count wins over every other bin, wherever it is.
 */
static const struct chi_square_case chi_square_cases[] = {
  {"no bins", 0, {1.0}, {2.0}, 0.0},
  {"one bin", 1, {10.0}, {5.0}, 5.0},
  {"two bins", 2, {6.0, 2.0}, {4.0, 4.0}, 2.0},
  {"four bins", 4, {7.0, 9.0, 8.0, 8.0}, {8.0, 8.0, 8.0, 8.0}, 0.25},
  {"large deviations", 2, {3.0, 9.0}, {6.0, 6.0}, 3.0},
  {"a perfect fit", 3, {5.0, 10.0, 15.0}, {5.0, 10.0, 15.0}, 0.0},
  {"nothing expected and nothing observed", 2, {0.0, 2.0}, {0.0, 1.0}, 1.0},
  {"nothing expected and something observed", 2, {3.0, 1.0}, {0.0, 4.0}, INFINITY},
  {"the largest square that fits", 1, {0x1.0p512}, {0x1.0p511}, 0x1.0p511},
  {"a square that doesn't fit", 2, {0x1.0p513, 1.0}, {0x1.0p512, 1.0}, INFINITY},
  {"a sum that doesn't fit", 2, {0x1.8p511, 0x1.8p511}, {0x1.0p-1, 0x1.0p-1}, INFINITY},
  {"a negative observed count", 2, {-1.0, 2.0}, {1.0, 2.0}, NAN},
  {"a negative expected count", 2, {1.0, 2.0}, {1.0, -2.0}, NAN},
  {"an infinite observed count", 2, {INFINITY, 2.0}, {1.0, 2.0}, NAN},
  {"an infinite expected count", 2, {1.0, 2.0}, {INFINITY, 2.0}, NAN},
  {"an observed count that is NaN", 2, {1.0, NAN}, {1.0, 2.0}, NAN},
  {"an expected count that is NaN", 2, {1.0, 2.0}, {1.0, NAN}, NAN},
  {"an invalid observed count after an infinite bin", 2, {1.0, -1.0}, {0.0, 1.0}, NAN},
  {"an invalid observed count before an infinite bin", 2, {-1.0, 1.0}, {1.0, 0.0}, NAN},
  {"an invalid expected count after an infinite bin", 2, {1.0, 1.0}, {0.0, INFINITY}, NAN},
  {"an invalid expected count before an infinite bin", 2, {1.0, 1.0}, {INFINITY, 0.0}, NAN},
  {"an invalid count after a square that doesn't fit", 2, {0x1.0p513, 1.0}, {0x1.0p512, -1.0}, NAN},
};

/**
 * Check the statistic of every case.
 *
 * @return int
 *   The number of failed checks.
 */
static int check_cases(void) {
  int failures = 0;
  for (size_t i = 0; i < sizeof(chi_square_cases) / sizeof(chi_square_cases[0]); i++) {
    const struct chi_square_case *bins = &chi_square_cases[i];
    double statistic = stats_chi_square(bins->observed, bins->expected, bins->count);
    char name[NAME_SIZE];
    snprintf(name, sizeof(name), "stats_chi_square(): %s", bins->name);
    failures += unit_test_value(name, statistic, bins->statistic, 0.0);
  }
  return failures;
}

/**
 * Check a NULL for each array: with bins to read, it gives NAN, and without, 0.
 *
 * @return int
 *   The number of failed checks.
 */
static int check_missing_arrays(void) {
  const double counts[] = {1.0, 2.0};
  double without_observed = stats_chi_square(NULL, counts, 2);
  double without_expected = stats_chi_square(counts, NULL, 2);
  double without_bins = stats_chi_square(NULL, NULL, 0);
  int failures = unit_test_value("stats_chi_square(): no observed counts", without_observed, NAN, 0.0);
  failures += unit_test_value("stats_chi_square(): no expected counts", without_expected, NAN, 0.0);
  failures += unit_test_value("stats_chi_square(): no arrays and no bins", without_bins, 0.0, 0.0);
  return failures;
}

/** {@inheritdoc} */
int run_chi_square_unit_tests(void) {
  int failures = check_cases();
  failures += check_missing_arrays();
  return (failures == 0) ? EXIT_SUCCESS : EXIT_FAILURE;
}
