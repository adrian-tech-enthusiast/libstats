/**
 * @file pool_bins_unit_tests.c
 * @brief The unit tests of stats_pool_bins().
 *
 * Each pool is worked out by hand, and its count is exact in a double. So the checks have no
 * tolerance.
 */

#include <float.h>
#include <math.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>
#include <test.h>
#include "../include/stats.h"
#include "pool_bins_unit_tests.h"

/**
 * The bins of each case.
 */
#define BIN_COUNT 5

/**
 * Some bins and their pools.
 */
struct pool_case {

  /**
   * What is special about them.
   *
   * @var const char *name.
   */
  const char *name;

  /**
   * The expected counts of the bins.
   *
   * @var double bins[BIN_COUNT].
   */
  double bins[BIN_COUNT];

  /**
   * The least count.
   *
   * @var double least_expected.
   */
  double least_expected;

  /**
   * The number of pools.
   *
   * @var size_t pool_count.
   */
  size_t pool_count;

  /**
   * The expected counts of the pools, as many as there are.
   *
   * @var double pool_counts[BIN_COUNT].
   */
  double pool_counts[BIN_COUNT];

  /**
   * The pool of each bin.
   *
   * @var size_t pools[BIN_COUNT].
   */
  size_t pools[BIN_COUNT];
};

/**
 * The cases. In the one about the sum, each of the two last bins is too small to change a 6 on
 * its own, and both together make it larger by its last bit.
 */
static const struct pool_case pool_cases[] = {
  {"bins that expect enough stay alone", {5, 6, 7, 8, 9}, 5, 5, {5, 6, 7, 8, 9}, {0, 1, 2, 3, 4}},
  {"bins at the start fill a pool to exactly the least count", {1, 2, 2, 9, 6}, 5, 3, {5, 9, 6}, {0, 0, 0, 1, 2}},
  {"a pool ends with the bin that makes it large enough", {4, 6, 3, 7, 8}, 5, 3, {10, 10, 8}, {0, 0, 1, 1, 2}},
  {"the last bin goes to the pool before it", {6, 7, 8, 9, 1}, 5, 4, {6, 7, 8, 10}, {0, 1, 2, 3, 3}},
  {"a last bin of exactly the least count stays alone", {6, 7, 8, 9, 5}, 5, 5, {6, 7, 8, 9, 5}, {0, 1, 2, 3, 4}},
  {"a last pool of two bins goes to the one before it", {6, 7, 8, 1, 2}, 5, 3, {6, 7, 11}, {0, 1, 2, 2, 2}},
  {"the pool before the last one can be the first", {1, 7, 1, 1, 2}, 5, 1, {12}, {0, 0, 0, 0, 0}},
  {"bins that expect nothing need a neighbor", {0, 0, 5, 0, 0}, 5, 1, {5}, {0, 0, 0, 0, 0}},
  {"all bins together expect too little", {1, 0.5, 1, 0.5, 1}, 5, 1, {4}, {0, 0, 0, 0, 0}},
  {"a least count of 0 leaves each bin alone", {0, 0, 1, 0, 2}, 0, 5, {0, 0, 1, 0, 2}, {0, 1, 2, 3, 4}},
  {"a least count with a fraction", {0.25, 0.25, 0.5, 0.25, 0.5}, 0.5, 3, {0.5, 0.5, 0.75}, {0, 0, 1, 2, 2}},
  {"the last pool is added as one sum", {6, 6, 6, 4e-16, 4e-16}, 5, 3, {6, 6, 6 + 4 * DBL_EPSILON}, {0, 1, 2, 2, 2}},
};

/**
 * Put the bins of each case together.
 *
 * @return int
 *   The number of failed checks.
 */
static int check_pools(void) {
  int failures = 0;
  for (size_t i = 0; i < sizeof(pool_cases) / sizeof(pool_cases[0]); i++) {
    const struct pool_case *known = &pool_cases[i];
    double expected[BIN_COUNT];
    size_t pools[BIN_COUNT];
    memcpy(expected, known->bins, sizeof(expected));
    size_t pool_count = stats_pool_bins(expected, BIN_COUNT, known->least_expected, pools);
    int difference = memcmp(pools, known->pools, sizeof(pools));
    failures += unit_test_report(known->name, pool_count == known->pool_count && difference == 0, "each bin has its pool");
    failures += unit_test_array(known->name, expected, known->pool_counts, known->pool_count, 0.0);
  }
  return failures;
}

/**
 * Check the smallest numbers of bins.
 *
 * @return int
 *   The number of failed checks.
 */
static int check_few_bins(void) {
  double alone[] = {2.0};
  double two[] = {2.0, 5.0};
  size_t pools[2] = {9, 9};
  size_t without_bins = stats_pool_bins(NULL, 0, 5.0, NULL);
  size_t with_one = stats_pool_bins(alone, 1, 5.0, pools);
  int failures = unit_test_report("stats_pool_bins()", without_bins == 0, "no bins have no pool, also without the arrays");
  failures += unit_test_report("stats_pool_bins()", with_one == 1 && pools[0] == 0 && pools[1] == 9, "one bin is one pool, whatever it expects");
  size_t with_two = stats_pool_bins(two, 2, 5.0, pools);
  failures += unit_test_report("stats_pool_bins()", with_two == 1 && pools[1] == 0, "two bins can be one pool");
  return failures + unit_test_value("the pool of two bins", two[0], 7.0, 0.0);
}

/**
 * Check that a wrong number is refused, and that nothing is written then.
 *
 * @param double count
 *   The count of the last bin.
 * @param double least_expected
 *   The least count.
 * @param const char *name
 *   Which number is wrong.
 *
 * @return int
 *   The number of failed checks.
 */
static int check_refused_number(double count, double least_expected, const char *name) {
  const double before[] = {1.0, 6.0, count};
  const size_t pools_before[] = {7, 8, 9};
  double expected[3];
  size_t pools[3];
  memcpy(expected, before, sizeof(expected));
  memcpy(pools, pools_before, sizeof(pools));
  size_t pool_count = stats_pool_bins(expected, 3, least_expected, pools);
  int pool_change = memcmp(pools, pools_before, sizeof(pools));
  int failures = unit_test_report(name, pool_count == 0 && pool_change == 0, "it is refused, and no pool is written");
  return failures + unit_test_array(name, expected, before, 3, 0.0);
}

/**
 * Check every refusal.
 *
 * @return int
 *   The number of failed checks.
 */
static int check_refusals(void) {
  int failures = check_refused_number(-1.0, 5.0, "a negative last count");
  failures += check_refused_number(NAN, 5.0, "a last count that isn't a number");
  failures += check_refused_number(INFINITY, 5.0, "an infinite last count");
  failures += check_refused_number(6.0, -5.0, "a negative least count");
  failures += check_refused_number(6.0, NAN, "a least count that isn't a number");
  failures += check_refused_number(6.0, INFINITY, "an infinite least count");

  double expected[] = {6.0};
  size_t pools[] = {9};
  size_t without_counts = stats_pool_bins(NULL, 1, 5.0, pools);
  size_t without_pools = stats_pool_bins(expected, 1, 5.0, NULL);
  failures += unit_test_report("stats_pool_bins()", without_counts == 0 && pools[0] == 9, "no expected counts are refused");
  return failures + unit_test_report("stats_pool_bins()", without_pools == 0, "no place for the pools is refused");
}

/** {@inheritdoc} */
int run_pool_bins_unit_tests(void) {
  int failures = check_pools();
  failures += check_few_bins();
  failures += check_refusals();
  return (failures == 0) ? EXIT_SUCCESS : EXIT_FAILURE;
}
