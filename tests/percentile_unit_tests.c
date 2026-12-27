/**
 * @file percentile_unit_tests.c
 * @brief The unit tests of stats_percentile().
 *
 * The arrays hold the numbers from 1 to their count, so the k-th smallest value
 * is k, and each expected value is a rank worked out by hand.
 */

#include <float.h>
#include <math.h>
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <test.h>
#include "../include/stats.h"
#include "percentile_unit_tests.h"

/**
 * The most values in one array.
 */
#define LARGEST_COUNT 180

/**
 * How many values the arrays have that are hard to order.
 */
#define ORDERED_COUNT 5

/**
 * The step from one place of an array to the next one, for the mixed order. It is a
 * prime number that divides none of the counts, so each place is visited once.
 */
#define MIXING_STEP 103

/**
 * Room for the name of a check.
 */
#define NAME_SIZE 256

/**
 * A result that no case expects: a refused call must leave it.
 */
#define UNTOUCHED (-77.0)

/**
 * One percentile of the numbers from 1 to count.
 */
struct percentile_answer {
  /**
   * The number of values.
   *
   * @var size_t count.
   */
  size_t count;

  /**
   * The percentile, 1 to 100.
   *
   * @var size_t percent.
   */
  size_t percent;

  /**
   * The rank, and so the value: percent * count / 100, rounded up.
   *
   * @var double expected.
   */
  double expected;
};

/**
 * The known answers. In the last two rows, a double gives the wrong rank: it
 * makes 0.07 * 100 and 0.55 * 180 a little more than 7 and 99.
 */
static const struct percentile_answer percentile_answers[] = {
  {1, 1, 1.0}, {1, 50, 1.0}, {1, 95, 1.0}, {1, 100, 1.0},
  {19, 1, 1.0}, {19, 50, 10.0}, {19, 95, 19.0}, {19, 100, 19.0},
  {20, 1, 1.0}, {20, 50, 10.0}, {20, 95, 19.0}, {20, 100, 20.0},
  {21, 1, 1.0}, {21, 50, 11.0}, {21, 95, 20.0}, {21, 100, 21.0},
  {100, 1, 1.0}, {100, 50, 50.0}, {100, 95, 95.0}, {100, 100, 100.0},
  {100, 7, 7.0},
  {180, 55, 99.0},
};

/**
 * One array with values that are hard to order.
 */
struct percentile_order_case {
  /**
   * What the case is, for the pass or fail line.
   *
   * @var const char *name.
   */
  const char *name;

  /**
   * The values.
   *
   * @var double values[ORDERED_COUNT].
   */
  double values[ORDERED_COUNT];

  /**
   * The values from the smallest to the largest.
   *
   * @var double sorted[ORDERED_COUNT].
   */
  double sorted[ORDERED_COUNT];
};

/**
 * Negative numbers, equal ones, neighbours, and the smallest and largest doubles.
 */
static const struct percentile_order_case percentile_order_cases[] = {
  {"negative and positive values", {2.5, -3.0, 0.0, -0.5, 7.0}, {-3.0, -0.5, 0.0, 2.5, 7.0}},
  {"equal values", {4.0, 1.0, 4.0, 1.0, 4.0}, {1.0, 1.0, 4.0, 4.0, 4.0}},
  {"one value five times", {-2.0, -2.0, -2.0, -2.0, -2.0}, {-2.0, -2.0, -2.0, -2.0, -2.0}},
  {"neighbours", {1.0 + DBL_EPSILON, 1.0, 1.0 - DBL_EPSILON, 1.0 + 2.0 * DBL_EPSILON, 0.5}, {0.5, 1.0 - DBL_EPSILON, 1.0, 1.0 + DBL_EPSILON, 1.0 + 2.0 * DBL_EPSILON}},
  {"the ends of the range", {DBL_MAX, -DBL_TRUE_MIN, DBL_TRUE_MIN, -DBL_MAX, 0.0}, {-DBL_MAX, -DBL_TRUE_MIN, 0.0, DBL_TRUE_MIN, DBL_MAX}},
};

/**
 * Tell whether a percentile of an array is right, and the array stays as it was.
 *
 * @param const double *values
 *   The values, at most LARGEST_COUNT.
 * @param const struct percentile_answer *answer
 *   The number of values, the percentile and the expected value.
 *
 * @return int
 *   1 when both are right, otherwise 0.
 */
static int is_percentile_right(const double *values, const struct percentile_answer *answer) {
  double before[LARGEST_COUNT];
  size_t size = answer->count * sizeof(double);
  memcpy(before, values, size);
  double percentile = UNTOUCHED;
  int status = stats_percentile(values, answer->count, answer->percent, &percentile);
  int difference = memcmp(before, values, size);
  return status == 0 && percentile == answer->expected && difference == 0;
}

/**
 * Check one percentile of an array.
 *
 * @param const char *order
 *   How the values stand in the array.
 * @param const double *values
 *   The values, at most LARGEST_COUNT.
 * @param const struct percentile_answer *answer
 *   The number of values, the percentile and the expected value.
 *
 * @return int
 *   0 when the check passed, otherwise 1.
 */
static int check_percentile(const char *order, const double *values, const struct percentile_answer *answer) {
  int is_right = is_percentile_right(values, answer);
  char name[NAME_SIZE];
  snprintf(name, sizeof(name), "%zu percent of %zu %s values is %g", answer->percent, answer->count, order, answer->expected);
  return unit_test_report("stats_percentile()", is_right, name);
}

/**
 * Check one known answer with the numbers in rising, in falling and in mixed order.
 *
 * @param const struct percentile_answer *answer
 *   The number of values, the percentile and the expected value.
 *
 * @return int
 *   The number of failed checks.
 */
static int check_known_answer(const struct percentile_answer *answer) {
  double rising[LARGEST_COUNT];
  double falling[LARGEST_COUNT];
  double mixed[LARGEST_COUNT];
  for (size_t i = 0; i < answer->count; i++) {
    double value = (double)(i + 1);
    rising[i] = value;
    falling[answer->count - 1 - i] = value;
    mixed[(i * MIXING_STEP) % answer->count] = value;
  }
  int failures = check_percentile("rising", rising, answer);
  failures += check_percentile("falling", falling, answer);
  failures += check_percentile("mixed", mixed, answer);
  return failures;
}

/**
 * Check every rank of an array that is hard to order.
 *
 * @param const struct percentile_order_case *values
 *   The array.
 *
 * @return int
 *   0 when the check passed, otherwise 1.
 */
static int check_order(const struct percentile_order_case *values) {
  int is_right = 1;
  for (size_t rank = 1; rank <= ORDERED_COUNT; rank++) {
    // Of five values, 20 percent is the smallest, and 100 percent the largest.
    struct percentile_answer answer = {.count = ORDERED_COUNT, .percent = 20 * rank, .expected = values->sorted[rank - 1]};
    is_right = is_right && is_percentile_right(values->values, &answer);
  }
  return unit_test_report("stats_percentile()", is_right, values->name);
}

/**
 * Check one refused call: it returns 1, and leaves the result as it was.
 *
 * @param const double *values
 *   The values.
 * @param size_t count
 *   Their number.
 * @param size_t percent
 *   The percentile.
 * @param const char *name
 *   What is refused.
 *
 * @return int
 *   0 when the call was refused, otherwise 1.
 */
static int check_refused(const double *values, size_t count, size_t percent, const char *name) {
  double percentile = UNTOUCHED;
  int status = stats_percentile(values, count, percent, &percentile);
  return unit_test_report("stats_percentile()", status == 1 && percentile == UNTOUCHED, name);
}

/**
 * Check every call that must be refused.
 *
 * @return int
 *   The number of failed checks.
 */
static int check_refusals(void) {
  const double values[] = {1.0, 2.0, 3.0};
  const double with_nan[] = {1.0, 2.0, NAN};
  const double with_infinity[] = {INFINITY, 2.0, 3.0};
  const double with_negative_infinity[] = {1.0, -INFINITY, 3.0};
  int failures = check_refused(NULL, 3, 50, "no array is refused");
  failures += check_refused(values, 0, 50, "no values are refused");
  failures += check_refused(values, 3, 0, "0 percent is refused");
  failures += check_refused(values, 3, 101, "101 percent is refused");
  failures += check_refused(with_nan, 3, 50, "NaN is refused");
  failures += check_refused(with_infinity, 3, 50, "+infinity is refused");
  failures += check_refused(with_negative_infinity, 3, 50, "-infinity is refused");
  int status = stats_percentile(values, 3, 50, NULL);
  failures += unit_test_report("stats_percentile()", status == 1, "no place for the result is refused");
  return failures;
}

/**
 * Check that the result may be written into the array, over the very value that it is: a
 * smaller or a larger one that is written before the search is over changes the answer.
 *
 * @return int
 *   The number of failed checks.
 */
static int check_output_in_array(void) {
  double largest_first[] = {3.0, 1.0, 2.0};
  double smallest_first[] = {1.0, 3.0, 2.0};
  int largest_status = stats_percentile(largest_first, 3, 100, &largest_first[0]);
  int smallest_status = stats_percentile(smallest_first, 3, 1, &smallest_first[0]);
  int is_largest_right = largest_status == 0 && largest_first[0] == 3.0;
  int is_smallest_right = smallest_status == 0 && smallest_first[0] == 1.0;
  int failures = unit_test_report("stats_percentile()", is_largest_right, "the largest value may be written over itself");
  failures += unit_test_report("stats_percentile()", is_smallest_right, "the smallest value may be written over itself");
  return failures;
}

/** {@inheritdoc} */
int run_percentile_unit_tests(void) {
  int failures = 0;
  for (size_t i = 0; i < sizeof(percentile_answers) / sizeof(percentile_answers[0]); i++) {
    failures += check_known_answer(&percentile_answers[i]);
  }
  for (size_t i = 0; i < sizeof(percentile_order_cases) / sizeof(percentile_order_cases[0]); i++) {
    failures += check_order(&percentile_order_cases[i]);
  }
  failures += check_refusals();
  failures += check_output_in_array();
  return (failures == 0) ? EXIT_SUCCESS : EXIT_FAILURE;
}
