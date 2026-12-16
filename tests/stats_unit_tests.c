/**
 * @file stats_unit_tests.c
 * @brief The unit tests of the stats functions.
 *
 * They check the combinatorics against the known answers — the standard
 * counts, the small values of Pascal's triangle and the edge values —
 * the overflow boundary, the Pascal identity and the symmetry; and the
 * chi-square statistic against the hand-computed exact answers, the
 * perfect fit, the empty case, the invalid input and the
 * expectation-zero cases.
 */

#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include "../include/stats.h"
#include "stats_unit_tests.h"

// The upper bound of the small-n identity checks: n runs up to it.
#define SMALL_N 13

// The known answers of the combinatorics, with their sources: the large
// values are the standard counts C(52, 5) = 2,598,960 (a poker hand from
// 52 cards) and C(49, 6) = 13,983,816 (the number of 6-combinations of
// 49 items), with C(43, 5) = 962,598 and C(43, 2) = 903, the number of
// pairs of 43 items, beside them; the rest are small values read off
// Pascal's triangle, including the edge values k = 0, k = n, C(0, 0)
// and k > n.
struct combination_answer {
  size_t n;
  size_t k;
  size_t expected;
};

static const struct combination_answer combination_answers[] = {
  { 43, 5, 962598 },
  { 43, 2, 903 },
  { 52, 5, 2598960 },
  { 49, 6, 13983816 },
  { 5, 2, 10 },
  { 10, 3, 120 },
  { 5, 0, 1 },
  { 43, 43, 1 },
  { 0, 0, 1 },
  { 3, 5, 0 },
  { 0, 3, 0 },
};

// The counts of the table above.
static const size_t combination_answer_count =
  sizeof(combination_answers) / sizeof(combination_answers[0]);

// The counts of the chi-square known answers, hand-computed. Every
// expected statistic is exact in binary — an integer, or a dyadic
// fraction with a power-of-two denominator — so each term's division and
// the sum are exact, and the test compares exactly.
static const double two_categories_observed[] = {6.0, 2.0};
static const double two_categories_expected[] = {4.0, 4.0};
static const double four_categories_observed[] = {7.0, 9.0, 8.0, 8.0};
static const double four_categories_expected[] = {8.0, 8.0, 8.0, 8.0};
static const double large_deviations_observed[] = {3.0, 9.0};
static const double large_deviations_expected[] = {6.0, 6.0};
static const double one_bin_observed[] = {10.0};
static const double one_bin_expected[] = {5.0};
static const double perfect_fit_observed[] = {5.0, 10.0, 15.0};
static const double perfect_fit_expected[] = {5.0, 10.0, 15.0};
static const double empty_category_observed[] = {0.0, 2.0};
static const double empty_category_expected[] = {0.0, 2.0};

// A known-answer row: the observed counts, the expected counts, their
// number, the expected statistic and the case's name.
struct chi_square_answer {
  const double *observed;
  const double *expected;
  size_t count;
  double expected_statistic;
  const char *case_name;
};

// The chi-square known answers: the hand-computed statistic of each pair
// of count arrays.
static const struct chi_square_answer chi_square_answers[] = {
  { two_categories_observed, two_categories_expected, 2, 2.0,
    "two categories, symmetric deviations" },
  { four_categories_observed, four_categories_expected, 4, 0.25,
    "four categories near uniform" },
  { large_deviations_observed, large_deviations_expected, 2, 3.0,
    "two categories, large deviations" },
  { one_bin_observed, one_bin_expected, 1, 5.0,
    "one bin" },
  { perfect_fit_observed, perfect_fit_expected, 3, 0.0,
    "the perfect fit" },
  { empty_category_observed, empty_category_expected, 2, 0.0,
    "an empty category with no observation" },
};

// The counts of the table above.
static const size_t chi_square_answer_count =
  sizeof(chi_square_answers) / sizeof(chi_square_answers[0]);

// Check the known answers: each C(n, k) must match its expected count
// exactly.
//
// Outputs:
//   One PASS or FAIL line per row.
//
// Return value:
//   0 when every row passed, otherwise 1.
static int check_combination_known_answers(void) {
  int failures = 0;
  for (size_t i = 0; i < combination_answer_count; i++) {
    size_t n = combination_answers[i].n;
    size_t k = combination_answers[i].k;
    size_t value = stats_combinations(n, k);

    // The exact comparison: a count either matches its known answer or
    // not.
    if (value == combination_answers[i].expected) {
      printf("PASS: C(%zu, %zu) = %zu\n", n, k, combination_answers[i].expected);
    } else {
      printf("FAIL: C(%zu, %zu) (expected %zu, got %zu)\n", n, k,
        combination_answers[i].expected, value);
      failures++;
    }
  }
  return failures;
}

// Check the overflow boundary: C(66, 33), the largest central binomial
// coefficient that fits in size_t, must be exact, and C(68, 34), the
// next, does not fit and gives 0 — the documented meaning of 0 besides
// k > n.
//
// Outputs:
//   One PASS or FAIL line per case.
//
// Return value:
//   0 when every check passed, otherwise 1.
static int check_combination_overflow(void) {
  int failures = 0;

  // The largest central binomial coefficient that fits: exact.
  size_t fits = stats_combinations(66, 33);
  if (fits == UINT64_C(7219428434016265740)) {
    printf("PASS: C(66, 33) fits exactly\n");
  } else {
    printf("FAIL: C(66, 33) (expected 7219428434016265740, got %zu)\n", fits);
    failures++;
  }

  // The next central binomial coefficient: it does not fit, and gives 0.
  size_t overflows = stats_combinations(68, 34);
  if (overflows == 0) {
    printf("PASS: C(68, 34) gives 0\n");
  } else {
    printf("FAIL: C(68, 34) (expected 0, got %zu)\n", overflows);
    failures++;
  }

  return failures;
}

// Check the Pascal identity C(n, k) = C(n − 1, k − 1) + C(n − 1, k) over
// the small n: every row of the triangle must be the sum of the two
// above it.
//
// Outputs:
//   One PASS or FAIL line.
//
// Return value:
//   0 when the check passed, otherwise 1.
static int check_pascal_identity(void) {
  size_t mismatches = 0;
  for (size_t n = 1; n <= SMALL_N; n++) {
    for (size_t k = 1; k <= n - 1; k++) {
      size_t value = stats_combinations(n, k);
      size_t upper = stats_combinations(n - 1, k - 1);
      size_t lower = stats_combinations(n - 1, k);
      size_t sum = upper + lower;
      if (value != sum) {
        mismatches++;
      }
    }
  }
  if (mismatches == 0) {
    printf("PASS: the Pascal identity over n <= %d\n", SMALL_N);
    return 0;
  }
  printf("FAIL: the Pascal identity (%zu mismatches)\n", mismatches);
  return 1;
}

// Check the symmetry C(n, k) = C(n, n − k) over the small n: the
// incremental product must give the same value whichever end of the
// triangle it climbs.
//
// Outputs:
//   One PASS or FAIL line.
//
// Return value:
//   0 when the check passed, otherwise 1.
static int check_symmetry(void) {
  size_t mismatches = 0;
  for (size_t n = 0; n <= SMALL_N; n++) {
    for (size_t k = 0; k <= n; k++) {
      size_t value = stats_combinations(n, k);
      size_t mirror = stats_combinations(n, n - k);
      if (value != mirror) {
        mismatches++;
      }
    }
  }
  if (mismatches == 0) {
    printf("PASS: the symmetry over n <= %d\n", SMALL_N);
    return 0;
  }
  printf("FAIL: the symmetry (%zu mismatches)\n", mismatches);
  return 1;
}

// Check the chi-square known answers: each statistic must match its
// hand-computed value exactly.
//
// Outputs:
//   One PASS or FAIL line per row.
//
// Return value:
//   0 when every row passed, otherwise 1.
static int check_chi_square_known_answers(void) {
  int failures = 0;
  for (size_t i = 0; i < chi_square_answer_count; i++) {
    double statistic = stats_chi_square(chi_square_answers[i].observed,
      chi_square_answers[i].expected, chi_square_answers[i].count);

    // The exact comparison: every expected value is exact in binary.
    if (statistic == chi_square_answers[i].expected_statistic) {
      printf("PASS: %s\n", chi_square_answers[i].case_name);
    } else {
      printf("FAIL: %s (expected %.20g, got %.20g)\n",
        chi_square_answers[i].case_name, chi_square_answers[i].expected_statistic,
        statistic);
      failures++;
    }
  }
  return failures;
}

// Check the empty case: count 0 gives the empty sum, 0, whatever the
// arrays.
//
// Outputs:
//   One PASS or FAIL line.
//
// Return value:
//   0 when the check passed, otherwise 1.
static int check_chi_square_empty(void) {
  // The empty sum, with and without arrays.
  static const double counts[] = {1.0};
  double empty = stats_chi_square(NULL, NULL, 0);
  double empty_with_arrays = stats_chi_square(counts, counts, 0);
  if ((empty == 0.0) && (empty_with_arrays == 0.0)) {
    printf("PASS: the empty sum is 0\n");
    return 0;
  }
  printf("FAIL: the empty sum (expected 0, got %.20g and %.20g)\n",
    empty, empty_with_arrays);
  return 1;
}

// Check the invalid-input cases: each must give NAN, never the perfect
// fit's 0, so a caller's bug cannot read as a valid result: a NULL
// array with bins to read, a negative count, a non-finite count, in
// either array, and an empty bin that must not hide an invalid count, in
// either order.
//
// Outputs:
//   One PASS or FAIL line per case.
//
// Return value:
//   0 when every check passed, otherwise 1.
static int check_chi_square_invalid(void) {
  int failures = 0;

  // The valid counts, for the NULL cases.
  static const double valid_counts[] = {1.0, 2.0};

  // A negative count, in either array.
  static const double negative_observed[] = {-1.0, 2.0};
  static const double negative_expected[] = {1.0, -2.0};

  // A non-finite count, in either array: INFINITY and NaN.
  static const double infinite_observed[] = {INFINITY, 2.0};
  static const double nan_expected[] = {1.0, NAN};

  // The NULL arrays with bins to read.
  double null_observed_result = stats_chi_square(NULL, valid_counts, 2);
  double null_expected_result = stats_chi_square(valid_counts, NULL, 2);
  if (isnan(null_observed_result) && isnan(null_expected_result)) {
    printf("PASS: the NULL arrays with bins give NAN\n");
  } else {
    printf("FAIL: the NULL arrays with bins (expected NAN, got %.20g and %.20g)\n",
      null_observed_result, null_expected_result);
    failures++;
  }

  // The negative counts.
  double negative_observed_result =
    stats_chi_square(negative_observed, valid_counts, 2);
  double negative_expected_result =
    stats_chi_square(valid_counts, negative_expected, 2);
  if (isnan(negative_observed_result) && isnan(negative_expected_result)) {
    printf("PASS: the negative counts give NAN\n");
  } else {
    printf("FAIL: the negative counts (expected NAN, got %.20g and %.20g)\n",
      negative_observed_result, negative_expected_result);
    failures++;
  }

  // The non-finite counts.
  double infinite_result = stats_chi_square(infinite_observed, valid_counts, 2);
  double nan_result = stats_chi_square(valid_counts, nan_expected, 2);
  if (isnan(infinite_result) && isnan(nan_result)) {
    printf("PASS: the non-finite counts give NAN\n");
  } else {
    printf("FAIL: the non-finite counts (expected NAN, got %.20g and %.20g)\n",
      infinite_result, nan_result);
    failures++;
  }

  // The empty bin must not hide an invalid count, in either order: the
  // statistic gives NAN, not INFINITY, wherever the invalid count is.
  static const double empty_bin_first_observed[] = {1.0, -1.0};
  static const double empty_bin_first_expected[] = {0.0, 1.0};
  static const double empty_bin_last_observed[] = {-1.0, 1.0};
  static const double empty_bin_last_expected[] = {1.0, 0.0};

  double empty_bin_first_result =
    stats_chi_square(empty_bin_first_observed, empty_bin_first_expected, 2);
  double empty_bin_last_result =
    stats_chi_square(empty_bin_last_observed, empty_bin_last_expected, 2);
  if (isnan(empty_bin_first_result) && isnan(empty_bin_last_result)) {
    printf("PASS: the empty bin hides no invalid count, in either order\n");
  } else {
    printf("FAIL: the empty bin hiding an invalid count (expected NAN, got %.20g and %.20g)\n",
      empty_bin_first_result, empty_bin_last_result);
    failures++;
  }

  return failures;
}

// Check the expectation-zero case the formula's limit: a bin with an
// expected count of 0 and an observed count above 0 gives INFINITY. (The
// matching bin with an observed count of 0 is in the known-answer table,
// where it contributes 0.)
//
// Outputs:
//   One PASS or FAIL line.
//
// Return value:
//   0 when the check passed, otherwise 1.
static int check_chi_square_zero_expected(void) {
  static const double observed[] = {3.0, 1.0};
  static const double expected[] = {0.0, 4.0};

  double statistic = stats_chi_square(observed, expected, 2);
  if (isinf(statistic) && (statistic > 0.0)) {
    printf("PASS: an observed count where none is expected gives INFINITY\n");
    return 0;
  }
  printf("FAIL: the expectation-zero case (expected INFINITY, got %.20g)\n",
    statistic);
  return 1;
}

/** {@inheritdoc} */
int run_stats_unit_tests(void) {
  int failures = 0;

  // The combinatorics' known answers, the overflow boundary and the
  // small-n checks.
  failures += check_combination_known_answers();
  failures += check_combination_overflow();
  failures += check_pascal_identity();
  failures += check_symmetry();

  // The chi-square statistic.
  failures += check_chi_square_known_answers();
  failures += check_chi_square_empty();
  failures += check_chi_square_invalid();
  failures += check_chi_square_zero_expected();

  if (failures == 0) {
    return EXIT_SUCCESS;
  }
  return EXIT_FAILURE;
}
