/**
 * @file stats_unit_tests.c
 * @brief The unit tests of the stats functions.
 *
 * They check the combinatorics against the known answers (the standard
 * counts, the small values of Pascal's triangle and the edge values),
 * the overflow boundary, the Pascal identity and the symmetry; the
 * chi-square statistic against the hand-computed exact answers, the
 * perfect fit, the empty case, the invalid input and the
 * expectation-zero cases; Holm's procedure against the hand-computed
 * adjusted p-values, the ties, the cap at 1 and the kept order, its
 * refusals, the empty case, and its bounds and order over every row;
 * and the Wilson interval against the ends computed at 50-digit
 * precision, the edges' exactly-0 and exactly-1 ends, the refusals, and
 * the symmetry, containment and narrowing properties.
 */

#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <test.h>
#include "../include/stats.h"
#include "stats_unit_tests.h"

/**
 * Room for the name of a check: its text, and some numbers.
 */
#define REPORT_NAME_SIZE 256

/**
 * The upper bound of the small-n identity checks: n runs up to it.
 */
#define SMALL_N 13

/**
 * The known answers of the combinatorics, with their sources: the large
 * values are the standard counts C(52, 5) = 2,598,960 (a poker hand from
 * 52 cards) and C(49, 6) = 13,983,816 (the number of 6-combinations of
 * 49 items), with C(43, 5) = 962,598 and C(43, 2) = 903, the number of
 * pairs of 43 items, beside them; the rest are small values read off
 * Pascal's triangle, including the edge values k = 0, k = n, C(0, 0)
 * and k > n.
 */
struct combination_answer {
  /**
   * The number of items to choose from.
   *
   * @var size_t n.
   */
  size_t n;

  /**
   * The number of items chosen.
   *
   * @var size_t k.
   */
  size_t k;

  /**
   * The number of ways to choose them: C(n, k).
   *
   * @var size_t expected.
   */
  size_t expected;
};

/**
 * The rows of the known answers.
 */
static const struct combination_answer combination_answers[] = {
  {43, 5, 962598},
  {43, 2, 903},
  {52, 5, 2598960},
  {49, 6, 13983816},
  {5, 2, 10},
  {10, 3, 120},
  {5, 0, 1},
  {43, 43, 1},
  {0, 0, 1},
  {3, 5, 0},
  {0, 3, 0},
};

/**
 * The counts of the table above.
 */
static const size_t combination_answer_count = sizeof(combination_answers) / sizeof(combination_answers[0]);

/**
 * The counts of the chi-square known answers, hand-computed. Every
 * expected statistic is exact in binary, an integer or a dyadic
 * fraction with a power-of-two denominator, so each term's division and
 * the sum are exact, and the test compares exactly.
 */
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

/**
 * A known-answer row: the observed counts, the expected counts, their
 * number, the expected statistic and the case's name.
 */
struct chi_square_answer {
  /**
   * The observed counts, one per category.
   *
   * @var const double *observed.
   */
  const double *observed;

  /**
   * The expected counts, in the same order.
   *
   * @var const double *expected.
   */
  const double *expected;

  /**
   * The number of categories.
   *
   * @var size_t count.
   */
  size_t count;

  /**
   * The chi-square statistic of these counts.
   *
   * @var double expected_statistic.
   */
  double expected_statistic;

  /**
   * The case's name, for the test's output.
   *
   * @var const char *case_name.
   */
  const char *case_name;
};

/**
 * The chi-square known answers: the hand-computed statistic of each pair
 * of count arrays.
 */
static const struct chi_square_answer chi_square_answers[] = {
  {two_categories_observed, two_categories_expected, 2, 2.0, "two categories, symmetric deviations"},
  {four_categories_observed, four_categories_expected, 4, 0.25, "four categories near uniform"},
  {large_deviations_observed, large_deviations_expected, 2, 3.0, "two categories, large deviations"},
  {one_bin_observed, one_bin_expected, 1, 5.0, "one bin"},
  {perfect_fit_observed, perfect_fit_expected, 3, 0.0, "the perfect fit"},
  {empty_category_observed, empty_category_expected, 2, 0.0, "an empty category with no observation"},
};

/**
 * The counts of the table above.
 */
static const size_t chi_square_answer_count = sizeof(chi_square_answers) / sizeof(chi_square_answers[0]);

/**
 * The known answers of Holm's procedure, hand-computed from Holm 1979's
 * sorted step-down, p~(i) = max over j <= i of (m - j + 1) * p(j), capped
 * at 1. Every p-value is dyadic, a power-of-two fraction, and the
 * multipliers are the small test counts, so every term and the largest
 * are exact in binary, and the test compares exactly. The rows carry
 * the ties, the cap at 1 and the kept order: in the reversed row the
 * smallest p-value sits last, so the output's order is the input's, not
 * the sorted one.
 */
static const double one_test_p_values[] = {0.25};
static const double one_test_adjusted[] = {0.25};

/**
 * Two tests, the smallest first.
 */
static const double two_tests_p_values[] = {0.0625, 0.5};
static const double two_tests_adjusted[] = {0.125, 0.5};

/**
 * Two tests whose adjustments meet.
 */
static const double meeting_point_p_values[] = {0.125, 0.25};
static const double meeting_point_adjusted[] = {0.25, 0.25};

/**
 * Three tests, with the running largest term over them.
 */
static const double three_step_p_values[] = {0.125, 0.25, 0.375};
static const double three_step_adjusted[] = {0.375, 0.5, 0.5};

/**
 * Three equal p-values.
 */
static const double equal_p_values[] = {0.25, 0.25, 0.25};
static const double equal_adjusted[] = {0.75, 0.75, 0.75};

/**
 * A tie among them.
 */
static const double tie_among_p_values[] = {0.5, 0.25, 0.25};
static const double tie_adjusted[] = {0.75, 0.75, 0.75};

/**
 * The cap at 1.
 */
static const double capped_p_values[] = {0.5, 0.5, 0.5};
static const double capped_adjusted[] = {1.0, 1.0, 1.0};

/**
 * A family that is ordered already.
 */
static const double ordered_p_values[] = {0.015625, 0.03125, 0.0625};
static const double ordered_adjusted[] = {0.046875, 0.0625, 0.0625};

/**
 * The same family reversed.
 */
static const double reversed_p_values[] = {0.0625, 0.03125, 0.015625};
static const double reversed_adjusted[] = {0.0625, 0.0625, 0.046875};

/**
 * Six tests.
 */
static const double six_tests_p_values[] = {0.03125, 0.5, 0.125, 0.0625, 0.25, 0.375};
static const double six_tests_adjusted[] = {0.1875, 0.75, 0.5, 0.3125, 0.75, 0.75};

/**
 * A p-value of 0.
 */
static const double zero_p_values[] = {0.0, 0.5};
static const double zero_adjusted[] = {0.0, 0.5};
static const double one_p_values[] = {1.0, 0.25};
static const double one_adjusted[] = {1.0, 0.5};

/**
 * A known-answer row: the tests' p-values, their number, the expected
 * adjusted p-values and the case's name.
 */
struct holm_answer {
  /**
   * The p-values to adjust.
   *
   * @var const double *p_values.
   */
  const double *p_values;

  /**
   * The number of p-values.
   *
   * @var size_t count.
   */
  size_t count;

  /**
   * The adjusted p-values, in the same order.
   *
   * @var const double *expected_adjusted.
   */
  const double *expected_adjusted;

  /**
   * The case's name, for the test's output.
   *
   * @var const char *case_name.
   */
  const char *case_name;
};

/**
 * The Holm known answers: the hand-computed adjusted p-values of each
 * row of p-values above.
 */
static const struct holm_answer holm_answers[] = {
  {one_test_p_values, 1, one_test_adjusted, "a single test"},
  {two_tests_p_values, 2, two_tests_adjusted, "two tests, the smallest first"},
  {meeting_point_p_values, 2, meeting_point_adjusted, "two tests, the adjustments meeting"},
  {three_step_p_values, 3, three_step_adjusted, "three tests, the running max over them"},
  {equal_p_values, 3, equal_adjusted, "three equal p-values"},
  {tie_among_p_values, 3, tie_adjusted, "a tie among them"},
  {capped_p_values, 3, capped_adjusted, "the cap at 1"},
  {ordered_p_values, 3, ordered_adjusted, "an already-ordered family"},
  {reversed_p_values, 3, reversed_adjusted, "the same family reversed"},
  {six_tests_p_values, 6, six_tests_adjusted, "six tests"},
  {zero_p_values, 2, zero_adjusted, "a p-value of 0"},
  {one_p_values, 2, one_adjusted, "a p-value of 1"},
};

/**
 * The counts of the table above.
 */
static const size_t holm_answer_count = sizeof(holm_answers) / sizeof(holm_answers[0]);

/**
 * A refusal case of Holm's procedure: one p-value the procedure must
 * refuse, and the case's name.
 */
struct holm_refusal_case {
  /**
   * The p-value that must be refused.
   *
   * @var double p_value.
   */
  double p_value;

  /**
   * The case's name, for the test's output.
   *
   * @var const char *case_name.
   */
  const char *case_name;
};

/**
 * The refusals: a p-value outside [0, 1], which is not a probability,
 * or NaN, which fails every comparison, so the closed-interval check
 * refuses it too. Each must return 1.
 */
static const struct holm_refusal_case holm_refusal_cases[] = {
  {-0.125, "a p-value below 0"},
  {1.125, "a p-value above 1"},
  {NAN, "a p-value that is NaN"},
  {INFINITY, "an infinite p-value"},
};

/**
 * The counts of the table above.
 */
static const size_t holm_refusal_case_count = sizeof(holm_refusal_cases) / sizeof(holm_refusal_cases[0]);

/**
 * The largest row of the Holm table above: six tests. The tests'
 * adjusted-p-value arrays hold at most this many p-values.
 */
#define HOLM_TEST_COUNT_LIMIT 6

/**
 * The known answers of the Wilson interval: the formula's ends at fixed
 * counts, computed at 50-digit decimal precision with z = 1.959963984540054,
 * the standard normal's 0.975 quantile, and rounded here to 17
 * significant digits, the most a double carries. The ends pass through
 * sqrt, so the tests compare within the relative tolerance below, never
 * exactly.
 */
struct wilson_answer {
  /**
   * The number of successes.
   *
   * @var size_t successes.
   */
  size_t successes;

  /**
   * The number of trials.
   *
   * @var size_t trials.
   */
  size_t trials;

  /**
   * The interval's lower end.
   *
   * @var double expected_low.
   */
  double expected_low;

  /**
   * The interval's upper end.
   *
   * @var double expected_high.
   */
  double expected_high;

  /**
   * The case's name, for the test's output.
   *
   * @var const char *case_name.
   */
  const char *case_name;
};

/**
 * The Wilson known answers: the interval's ends at fixed counts, from
 * the middle of the range to near its edge.
 */
static const struct wilson_answer wilson_answers[] = {
  {50, 100, 0.40383153036599562, 0.59616846963400438, "half the trials"},
  {10, 100, 0.055229137060675088, 0.17436566150491345, "one tenth of the trials"},
  {1, 10, 0.017876213095072906, 0.40415002679523848, "one success in ten trials"},
  {999, 1000, 0.99435744140204207, 0.99982345362937397, "near all the trials"},
};

/**
 * The counts of the table above.
 */
static const size_t wilson_answer_count = sizeof(wilson_answers) / sizeof(wilson_answers[0]);

/**
 * The Wilson edge answers: the edges of the proportion's range, no
 * successes and all of them, at the smallest trials and at 7, 10 and
 * 100. At the edges the ends are exactly 0 and 1, the formula's own
 * exact values there, and the tests assert them exactly; the other
 * end compares within the absolute tolerance below.
 *
 * In the last three cases the formula alone leaves [0, 1] by a last bit:
 * below 0 for no success in 27 trials, above 1 for all 16 trials, and above
 * 1 for one failure in 2661600919529221 trials. Only the last one keeps
 * what the clamp gives, because it is none of the two exact edges.
 */
static const struct wilson_answer wilson_edge_answers[] = {
  {0, 1, 0.0, 0.79345068562276255, "no success in the smallest family"},
  {1, 1, 0.20654931437723742, 1.0, "the single success"},
  {0, 7, 0.0, 0.35433043506668738, "no success in 7 trials"},
  {7, 7, 0.64566956493331262, 1.0, "all 7 trials"},
  {0, 10, 0.0, 0.2775327998628892, "no success in 10 trials"},
  {10, 10, 0.72246720013711074, 1.0, "all 10 trials"},
  {0, 100, 0.0, 0.036993498206985678, "no success in 100 trials"},
  {100, 100, 0.96300650179301428, 1.0, "all 100 trials"},
  {0, 27, 0.0, 0.12455502974186707, "no success in 27 trials"},
  {16, 16, 0.80639231946556356, 1.0, "all 16 trials"},
  {2661600919529220, 2661600919529221, 0.99999999999999789, 0.99999999999999989, "one failure in 2661600919529221 trials"},
};

/**
 * The counts of the table above.
 */
static const size_t wilson_edge_answer_count = sizeof(wilson_edge_answers) / sizeof(wilson_edge_answers[0]);

/**
 * The comparison tolerance of the Wilson interval's known answers: the
 * ends pass through sqrt, which may differ in the last bit across
 * computers, so they compare within a relative 1e-12.
 */
#define WILSON_RELATIVE_TOLERANCE 1e-12

/**
 * The comparison tolerance of the Wilson edge endpoints: the ends of
 * the edge cases that are not the exact edges' 0 and 1 compare within
 * an absolute 1e-12.
 */
#define WILSON_ABSOLUTE_TOLERANCE 1e-12

/**
 * A Wilson symmetry case: the interval's counts and the case's name. The
 * mirrored pair, the same trials with the mirrored successes, n - k, is
 * computed from the row, as the combinations' symmetry check computes
 * its mirror.
 */
struct wilson_symmetry_case {
  /**
   * The number of successes.
   *
   * @var size_t successes.
   */
  size_t successes;

  /**
   * The number of trials.
   *
   * @var size_t trials.
   */
  size_t trials;

  /**
   * The case's name, for the test's output.
   *
   * @var const char *case_name.
   */
  const char *case_name;
};

/**
 * The symmetry cases: two distinct mirrored pairs, and one pair mirrored
 * by itself.
 */
static const struct wilson_symmetry_case wilson_symmetry_cases[] = {
  {10, 100, "ten of a hundred, mirrored by ninety of a hundred"},
  {1, 10, "one of ten, mirrored by nine of ten"},
  {50, 100, "fifty of a hundred, mirrored by itself"},
};

/**
 * The counts of the table above.
 */
static const size_t wilson_symmetry_case_count = sizeof(wilson_symmetry_cases) / sizeof(wilson_symmetry_cases[0]);

/**
 * A Wilson containment case: the interval's counts and the case's name.
 */
struct wilson_containment_case {
  /**
   * The number of successes.
   *
   * @var size_t successes.
   */
  size_t successes;

  /**
   * The number of trials.
   *
   * @var size_t trials.
   */
  size_t trials;

  /**
   * The case's name, for the test's output.
   *
   * @var const char *case_name.
   */
  const char *case_name;
};

/**
 * The containment cases: a low, a middle and a high observed
 * proportion; each interval must hold its own k/n.
 */
static const struct wilson_containment_case wilson_containment_cases[] = {
  {10, 100, "ten of a hundred"},
  {1, 10, "one success in ten trials"},
  {999, 1000, "nine hundred ninety-nine of a thousand"},
};

/**
 * The counts of the table above.
 */
static const size_t wilson_containment_case_count = sizeof(wilson_containment_cases) / sizeof(wilson_containment_cases[0]);

/**
 * Check the known answers: each C(n, k) must match its expected count
 * exactly.
 *
 * Prints one line per row.
 *
 * @return int
 *   0 when every row passed, otherwise 1.
 */
static int check_combination_known_answers(void) {
  int failures = 0;
  for (size_t i = 0; i < combination_answer_count; i++) {
    size_t n = combination_answers[i].n;
    size_t k = combination_answers[i].k;
    size_t value = stats_combinations(n, k);

    // The exact comparison: a count either matches its known answer or
    // not.
    char name[REPORT_NAME_SIZE];
    snprintf(name, sizeof(name), "C(%zu, %zu) is %zu (%zu)", n, k, combination_answers[i].expected, value);
    failures += unit_test_report("stats_combinations()", value == combination_answers[i].expected, name);
  }
  return failures;
}

/**
 * Check the overflow boundary: C(66, 33), the largest central binomial
 * coefficient that fits in size_t, must be exact, and C(68, 34), the
 * next, does not fit and gives 0, the documented meaning of 0 besides
 * k > n.
 *
 * Prints one line per case.
 *
 * @return int
 *   0 when every check passed, otherwise 1.
 */
static int check_combination_overflow(void) {
  int failures = 0;

  // The largest central binomial coefficient that fits: exact.
  size_t fits = stats_combinations(66, 33);
  char name[REPORT_NAME_SIZE];
  snprintf(name, sizeof(name), "C(66, 33) is 7219428434016265740 (%zu)", fits);
  failures += unit_test_report("stats_combinations()", fits == UINT64_C(7219428434016265740), name);

  // The next central binomial coefficient: it does not fit, and gives 0.
  size_t overflows = stats_combinations(68, 34);
  snprintf(name, sizeof(name), "C(68, 34) gives 0 (%zu)", overflows);
  failures += unit_test_report("stats_combinations()", overflows == 0, name);

  return failures;
}

/**
 * Check the largest n, SIZE_MAX, with a k near it and a k near 0: C(n, k) and
 * C(n, n - k) are the same number, so both must come back at once.
 *
 * A count over all of k would take centuries here, and never end for the
 * largest k.
 *
 * @return int
 *   0 when every check passed, otherwise 1.
 */
static int check_combination_largest_n(void) {
  // The k, and the C(SIZE_MAX, k) that belongs to it; 0 where it does not fit.
  const size_t chosen[] = {SIZE_MAX, SIZE_MAX - 1, SIZE_MAX - 2, SIZE_MAX / 2, 2, 1, 0};
  const size_t expected[] = {1, SIZE_MAX, 0, 0, 0, SIZE_MAX, 1};
  const size_t chosen_count = sizeof(chosen) / sizeof(chosen[0]);

  int failures = 0;
  for (size_t i = 0; i < chosen_count; i++) {
    size_t value = stats_combinations(SIZE_MAX, chosen[i]);
    char name[REPORT_NAME_SIZE];
    snprintf(name, sizeof(name), "C(%zu, %zu) is %zu (%zu)", SIZE_MAX, chosen[i], expected[i], value);
    failures += unit_test_report("stats_combinations()", value == expected[i], name);
  }
  return failures;
}

/**
 * Check the Pascal identity C(n, k) = C(n - 1, k - 1) + C(n - 1, k) over
 * the small n: every row of the triangle must be the sum of the two
 * above it.
 *
 * Prints one line.
 *
 * @return int
 *   0 when the check passed, otherwise 1.
 */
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
  char name[REPORT_NAME_SIZE];
  snprintf(name, sizeof(name), "the Pascal identity over n <= %d (%zu mismatches)", SMALL_N, mismatches);
  return unit_test_report("stats_combinations()", mismatches == 0, name);
}

/**
 * Check the symmetry C(n, k) = C(n, n - k) over the small n: the
 * incremental product must give the same value whichever end of the
 * triangle it climbs.
 *
 * Prints one line.
 *
 * @return int
 *   0 when the check passed, otherwise 1.
 */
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
  char name[REPORT_NAME_SIZE];
  snprintf(name, sizeof(name), "the symmetry over n <= %d (%zu mismatches)", SMALL_N, mismatches);
  return unit_test_report("stats_combinations()", mismatches == 0, name);
}

/**
 * Check the chi-square known answers: each statistic must match its
 * hand-computed value exactly.
 *
 * Prints one line per row.
 *
 * @return int
 *   0 when every row passed, otherwise 1.
 */
static int check_chi_square_known_answers(void) {
  int failures = 0;
  for (size_t i = 0; i < chi_square_answer_count; i++) {
    double statistic = stats_chi_square(chi_square_answers[i].observed, chi_square_answers[i].expected, chi_square_answers[i].count);

    // The exact comparison: every expected value is exact in binary.
    char name[REPORT_NAME_SIZE];
    snprintf(name, sizeof(name), "stats_chi_square(): %s", chi_square_answers[i].case_name);
    failures += unit_test_value(name, statistic, chi_square_answers[i].expected_statistic, 0.0);
  }
  return failures;
}

/**
 * Check the empty case: count 0 gives the empty sum, 0, whatever the
 * arrays.
 *
 * Prints one line per case.
 *
 * @return int
 *   The number of checks that failed.
 */
static int check_chi_square_empty(void) {
  // The empty sum, with and without arrays.
  static const double counts[] = {1.0};
  double empty = stats_chi_square(NULL, NULL, 0);
  double empty_with_arrays = stats_chi_square(counts, counts, 0);
  int failures = 0;
  failures += unit_test_value("stats_chi_square(): the empty sum without arrays is 0", empty, 0.0, 0.0);
  failures += unit_test_value("stats_chi_square(): the empty sum with arrays is 0", empty_with_arrays, 0.0, 0.0);
  return failures;
}

/**
 * Check the invalid-input cases: each must give NAN, never the perfect
 * fit's 0, so a caller's bug cannot read as a valid result: a NULL
 * array with bins to read, a negative count, a non-finite count, in
 * either array, and an empty bin that must not hide an invalid count, in
 * either order.
 *
 * Prints one line per case.
 *
 * @return int
 *   0 when every check passed, otherwise 1.
 */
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
  failures += unit_test_value("stats_chi_square(): a NULL array of observed counts with bins gives NAN", null_observed_result, NAN, 0.0);
  failures += unit_test_value("stats_chi_square(): a NULL array of expected counts with bins gives NAN", null_expected_result, NAN, 0.0);

  // The negative counts.
  double negative_observed_result = stats_chi_square(negative_observed, valid_counts, 2);
  double negative_expected_result = stats_chi_square(valid_counts, negative_expected, 2);
  failures += unit_test_value("stats_chi_square(): a negative observed count gives NAN", negative_observed_result, NAN, 0.0);
  failures += unit_test_value("stats_chi_square(): a negative expected count gives NAN", negative_expected_result, NAN, 0.0);

  // The non-finite counts.
  double infinite_result = stats_chi_square(infinite_observed, valid_counts, 2);
  double nan_result = stats_chi_square(valid_counts, nan_expected, 2);
  failures += unit_test_value("stats_chi_square(): an infinite observed count gives NAN", infinite_result, NAN, 0.0);
  failures += unit_test_value("stats_chi_square(): an expected count that is NaN gives NAN", nan_result, NAN, 0.0);

  // The empty bin must not hide an invalid count, in either order: the
  // statistic gives NAN, not INFINITY, wherever the invalid count is.
  static const double empty_bin_first_observed[] = {1.0, -1.0};
  static const double empty_bin_first_expected[] = {0.0, 1.0};
  static const double empty_bin_last_observed[] = {-1.0, 1.0};
  static const double empty_bin_last_expected[] = {1.0, 0.0};

  double empty_bin_first_result = stats_chi_square(empty_bin_first_observed, empty_bin_first_expected, 2);
  double empty_bin_last_result = stats_chi_square(empty_bin_last_observed, empty_bin_last_expected, 2);
  failures += unit_test_value("stats_chi_square(): an empty bin first hides no invalid count", empty_bin_first_result, NAN, 0.0);
  failures += unit_test_value("stats_chi_square(): an empty bin last hides no invalid count", empty_bin_last_result, NAN, 0.0);

  return failures;
}

/**
 * Check an infinite expected count beside a bin that expects nothing, in
 * either order: the invalid count wins, so the statistic is NAN and not
 * the empty bin's INFINITY.
 *
 * Prints one line per order.
 *
 * @return int
 *   The number of checks that failed.
 */
static int check_chi_square_infinite_expected(void) {
  static const double observed[] = {1.0, 1.0};
  static const double infinite_first[] = {INFINITY, 0.0};
  static const double infinite_last[] = {0.0, INFINITY};
  double first_result = stats_chi_square(observed, infinite_first, 2);
  double last_result = stats_chi_square(observed, infinite_last, 2);
  int failures = 0;
  failures += unit_test_value("stats_chi_square(): an infinite expected count before an empty bin gives NAN", first_result, NAN, 0.0);
  failures += unit_test_value("stats_chi_square(): an infinite expected count after an empty bin gives NAN", last_result, NAN, 0.0);
  return failures;
}

/**
 * Check the expectation-zero case the formula's limit: a bin with an
 * expected count of 0 and an observed count above 0 gives INFINITY. (The
 * matching bin with an observed count of 0 is in the known-answer table,
 * where it contributes 0.)
 *
 * Prints one line.
 *
 * @return int
 *   0 when the check passed, otherwise 1.
 */
static int check_chi_square_zero_expected(void) {
  static const double observed[] = {3.0, 1.0};
  static const double expected[] = {0.0, 4.0};

  double statistic = stats_chi_square(observed, expected, 2);
  return unit_test_value("stats_chi_square(): an observed count where none is expected gives INFINITY", statistic, INFINITY, 0.0);
}

/**
 * Check the largest counts: the square of a difference below about 1.3e154 fits in
 * a double, and the square of a larger one makes the statistic INFINITY. An invalid
 * count wins over it.
 *
 * Prints one line per case.
 *
 * @return int
 *   The number of checks that failed.
 */
static int check_chi_square_largest_counts(void) {
  // 2^511 and 2^512: (2^511)^2 / 2^511 is exact, and (2^512)^2 doesn't fit.
  static const double largest_observed[] = {0x1.0p512};
  static const double largest_expected[] = {0x1.0p511};
  static const double too_large_observed[] = {0x1.0p513, 1.0};
  static const double too_large_expected[] = {0x1.0p512, 1.0};
  static const double invalid_expected[] = {0x1.0p512, -1.0};
  double largest = stats_chi_square(largest_observed, largest_expected, 1);
  double too_large = stats_chi_square(too_large_observed, too_large_expected, 2);
  double invalid = stats_chi_square(too_large_observed, invalid_expected, 2);
  int failures = 0;
  failures += unit_test_value("stats_chi_square(): the largest difference whose square fits", largest, 0x1.0p511, 0.0);
  failures += unit_test_value("stats_chi_square(): a difference whose square doesn't fit gives INFINITY", too_large, INFINITY, 0.0);
  failures += unit_test_value("stats_chi_square(): an invalid count wins over a square that doesn't fit", invalid, NAN, 0.0);
  return failures;
}

/**
 * Check the Holm known answers: each row's adjusted p-values must match
 * their hand-computed values exactly: every value is dyadic and its
 * products exact in binary.
 *
 * Prints one line per row.
 *
 * @return int
 *   0 when every row passed, otherwise 1.
 */
static int check_holm_known_answers(void) {
  int failures = 0;
  for (size_t i = 0; i < holm_answer_count; i++) {
    double adjusted[HOLM_TEST_COUNT_LIMIT];
    int status = stats_holm_adjust(holm_answers[i].p_values, holm_answers[i].count, adjusted);
    char name[REPORT_NAME_SIZE];
    if (status != 0) {
      snprintf(name, sizeof(name), "%s is accepted (%d)", holm_answers[i].case_name, status);
      failures += unit_test_report("stats_holm_adjust()", 0, name);
      continue;
    }
    snprintf(name, sizeof(name), "stats_holm_adjust(): %s", holm_answers[i].case_name);
    failures += unit_test_array(name, adjusted, holm_answers[i].expected_adjusted, holm_answers[i].count, 0.0);
  }
  return failures;
}

/**
 * Check the Holm refusals: a p-value outside [0, 1] or NaN, a NULL array
 * with a test to adjust, and a NULL output with a test to adjust. Each
 * must return 1.
 *
 * Prints one line per case.
 *
 * @return int
 *   0 when every case was refused, otherwise 1.
 */
static int check_holm_refusals(void) {
  int failures = 0;
  int status = 0;
  double adjusted[HOLM_TEST_COUNT_LIMIT];

  // The p-values that are not p-values.
  for (size_t i = 0; i < holm_refusal_case_count; i++) {
    double p_value = holm_refusal_cases[i].p_value;
    status = stats_holm_adjust(&p_value, 1, adjusted);
    char name[REPORT_NAME_SIZE];
    snprintf(name, sizeof(name), "%s is refused (%d)", holm_refusal_cases[i].case_name, status);
    failures += unit_test_report("stats_holm_adjust()", status == 1, name);
  }

  // A NULL array with a test to adjust.
  static const double one_p_value[] = {0.25};
  status = stats_holm_adjust(NULL, 1, adjusted);
  failures += unit_test_report("stats_holm_adjust()", status == 1, "a NULL array with a test to adjust is refused");

  // A NULL output with a test to adjust.
  status = stats_holm_adjust(one_p_value, 1, NULL);
  failures += unit_test_report("stats_holm_adjust()", status == 1, "a NULL output with a test to adjust is refused");

  return failures;
}

/**
 * Check the empty case: count 0 gives nothing to do, with success, also
 * with NULL arrays: there are no tests to adjust and nothing to write.
 *
 * Prints one line per case.
 *
 * @return int
 *   0 when every case passed, otherwise 1.
 */
static int check_holm_empty(void) {
  int failures = 0;

  int status = stats_holm_adjust(NULL, 0, NULL);
  failures += unit_test_report("stats_holm_adjust()", status == 0, "the empty adjustment with NULL arrays succeeds");

  static const double one_p_value[] = {0.25};
  double adjusted[HOLM_TEST_COUNT_LIMIT];
  status = stats_holm_adjust(one_p_value, 0, adjusted);
  failures += unit_test_report("stats_holm_adjust()", status == 0, "the empty adjustment with arrays succeeds");

  return failures;
}

/**
 * Check that the input and the output must not overlap: as the same array, and with
 * the output one place behind or before the input. Two arrays that only touch are fine.
 *
 * Prints one line per case.
 *
 * @return int
 *   The number of checks that failed.
 */
static int check_holm_overlap(void) {
  double values[] = {0.25, 0.25, 0.25, 0.25};
  int failures = 0;

  int same = stats_holm_adjust(values, 2, values);
  int behind = stats_holm_adjust(values, 2, &values[1]);
  int before = stats_holm_adjust(&values[1], 2, values);
  int is_untouched = values[0] == 0.25 && values[1] == 0.25 && values[2] == 0.25;
  failures += unit_test_report("stats_holm_adjust()", same == 1, "the same array for the input and the output is refused");
  failures += unit_test_report("stats_holm_adjust()", behind == 1, "an output that starts inside the input is refused");
  failures += unit_test_report("stats_holm_adjust()", before == 1, "an input that starts inside the output is refused");
  failures += unit_test_report("stats_holm_adjust()", is_untouched, "a refused overlap writes nothing");

  int output_after = stats_holm_adjust(values, 2, &values[2]);
  failures += unit_test_report("stats_holm_adjust()", output_after == 0, "an output right after the input is accepted");
  int output_first = stats_holm_adjust(&values[2], 2, values);
  failures += unit_test_report("stats_holm_adjust()", output_first == 0, "an output right before the input is accepted");
  return failures;
}

/**
 * Count the adjusted p-values of a row below their raw value or above 1.
 *
 * Prints one line per violated bound. The comparisons are exact.
 *
 * @param const struct holm_answer *row
 *   The row with the raw p-values.
 * @param const double *adjusted
 *   The adjusted p-values of the row.
 *
 * @return int
 *   The number of violated bounds.
 */
static int count_holm_bound_failures(const struct holm_answer *row, const double *adjusted) {
  int failures = 0;
  for (size_t j = 0; j < row->count; j++) {
    if (adjusted[j] < row->p_values[j]) {
      char name[REPORT_NAME_SIZE];
      snprintf(name, sizeof(name), "%s, p-value %zu is adjusted below its raw value (%.17g and %.17g)", row->case_name, j, adjusted[j], row->p_values[j]);
      failures += unit_test_report("stats_holm_adjust()", 0, name);
    }
    if (adjusted[j] > 1.0) {
      char name[REPORT_NAME_SIZE];
      snprintf(name, sizeof(name), "%s, p-value %zu is adjusted above 1 (%.17g)", row->case_name, j, adjusted[j]);
      failures += unit_test_report("stats_holm_adjust()", 0, name);
    }
  }
  return failures;
}

/**
 * Count the pairs of a row whose adjusted p-values are out of order.
 *
 * A raw p-value at most another's must have an adjusted value at most the
 * other's. Prints one line per pair that breaks the order.
 *
 * @param const struct holm_answer *row
 *   The row with the raw p-values.
 * @param const double *adjusted
 *   The adjusted p-values of the row.
 *
 * @return int
 *   The number of pairs out of order.
 */
static int count_holm_order_failures(const struct holm_answer *row, const double *adjusted) {
  int failures = 0;
  const double *p_values = row->p_values;
  for (size_t j = 0; j < row->count; j++) {
    for (size_t k = 0; k < row->count; k++) {
      if ((p_values[j] <= p_values[k]) && (adjusted[j] > adjusted[k])) {
        char name[REPORT_NAME_SIZE];
        snprintf(name, sizeof(name), "%s, p-values %zu and %zu are out of order (raw %.17g and %.17g, adjusted %.17g and %.17g)", row->case_name, j, k, p_values[j], p_values[k], adjusted[j], adjusted[k]);
        failures += unit_test_report("stats_holm_adjust()", 0, name);
      }
    }
  }
  return failures;
}

/**
 * Check the Holm bounds and order over every known-answer row: each
 * adjusted p-value must be at least its own raw p-value and at most 1,
 * and the order must hold: when one raw p-value is at most another, its
 * adjusted value is at most the other's. Every value in the table is
 * exact in binary, so every comparison here is exact.
 *
 * Prints one line per row, or one per violated bound and per pair out of
 * order.
 *
 * @return int
 *   0 when every row passed, otherwise 1.
 */
static int check_holm_bounds_and_order(void) {
  int failures = 0;
  for (size_t i = 0; i < holm_answer_count; i++) {
    const double *p_values = holm_answers[i].p_values;
    double adjusted[HOLM_TEST_COUNT_LIMIT];
    int status = stats_holm_adjust(p_values, holm_answers[i].count, adjusted);
    char name[REPORT_NAME_SIZE];
    snprintf(name, sizeof(name), "%s, bounds and order", holm_answers[i].case_name);
    if (status != 0) {
      failures += unit_test_report("stats_holm_adjust()", 0, name);
      continue;
    }

    // The violations of this row; the row passes only when there are none.
    int bound_failures = count_holm_bound_failures(&holm_answers[i], adjusted);
    int order_failures = count_holm_order_failures(&holm_answers[i], adjusted);
    int row_failures = bound_failures + order_failures;
    if (row_failures == 0) {
      failures += unit_test_report("stats_holm_adjust()", 1, name);
    } else {
      failures += row_failures;
    }
  }
  return failures;
}

/**
 * Report that stats_wilson_interval() gave an error for a case that it has to
 * accept.
 *
 * @param const char *case_name
 *   The case's name.
 * @param int status
 *   What the function returned.
 *
 * @return int
 *   Always 1: the check failed.
 */
static int report_wilson_error(const char *case_name, int status) {
  char name[REPORT_NAME_SIZE];
  snprintf(name, sizeof(name), "%s is accepted (%d)", case_name, status);
  return unit_test_report("stats_wilson_interval()", 0, name);
}

/**
 * Check one Wilson endpoint against its known answer within a relative
 * 1e-12: the value passes through sqrt, which may differ in the last
 * bit across computers. The known answer is never 0.
 *
 * @param const char *case_name
 *   The case's name, for the name of the check.
 * @param const char *endpoint_name
 *   The endpoint's name, "lower end" or "upper end".
 * @param double value
 *   The computed endpoint.
 * @param double expected
 *   The known answer, never 0.
 *
 * @return int
 *   0 when the check passed, otherwise 1.
 */
static int check_wilson_endpoint_relative(const char *case_name, const char *endpoint_name, double value, double expected) {
  char name[REPORT_NAME_SIZE];
  snprintf(name, sizeof(name), "stats_wilson_interval(): %s, the %s", case_name, endpoint_name);
  const double tolerance = WILSON_RELATIVE_TOLERANCE * fabs(expected);
  return unit_test_value(name, value, expected, tolerance);
}

/**
 * Check one Wilson endpoint against its known answer within an absolute
 * 1e-12: the edge cases' known answers are exactly 0 and 1, which have
 * no relative scale.
 *
 * @param const char *case_name
 *   The case's name, for the name of the check.
 * @param const char *endpoint_name
 *   The endpoint's name, "lower end" or "upper end".
 * @param double value
 *   The computed endpoint.
 * @param double expected
 *   The known answer.
 *
 * @return int
 *   0 when the check passed, otherwise 1.
 */
static int check_wilson_endpoint_absolute(const char *case_name, const char *endpoint_name, double value, double expected) {
  char name[REPORT_NAME_SIZE];
  snprintf(name, sizeof(name), "stats_wilson_interval(): %s, the %s", case_name, endpoint_name);
  return unit_test_value(name, value, expected, WILSON_ABSOLUTE_TOLERANCE);
}

/**
 * Check the Wilson known answers: each interval's ends must match their
 * references within the relative 1e-12.
 *
 * Prints one line per endpoint.
 *
 * @return int
 *   0 when every check passed, otherwise 1.
 */
static int check_wilson_known_answers(void) {
  int failures = 0;
  for (size_t i = 0; i < wilson_answer_count; i++) {
    double ci_low = 0.0;
    double ci_high = 0.0;
    int status = stats_wilson_interval(wilson_answers[i].successes, wilson_answers[i].trials, &ci_low, &ci_high);
    if (status != 0) {
      failures += report_wilson_error(wilson_answers[i].case_name, status);
      continue;
    }

    failures += check_wilson_endpoint_relative(wilson_answers[i].case_name, "lower end", ci_low, wilson_answers[i].expected_low);
    failures += check_wilson_endpoint_relative(wilson_answers[i].case_name, "upper end", ci_high, wilson_answers[i].expected_high);
  }
  return failures;
}

/**
 * Whether the Wilson interval's ends left [0, 1], the clamp's
 * guarantee: either end below 0 or above 1.
 *
 * @param double ci_low
 *   The interval's lower end.
 * @param double ci_high
 *   The interval's upper end.
 *
 * @return int
 *   1 when either end is below 0 or above 1, otherwise 0.
 */
static int wilson_ends_outside_unit_interval(double ci_low, double ci_high) {
  if ((ci_low < 0.0) || (ci_low > 1.0) || (ci_high < 0.0) || (ci_high > 1.0)) {
    return 1;
  }
  return 0;
}

/**
 * Check the Wilson edge answers: each interval's ends must stay inside
 * [0, 1], the clamp's guarantee; the edge end (the lower end with no
 * successes, the upper end with all the successes) must be exactly 0
 * or exactly 1, the formula's own exact values there, asserted with no
 * tolerance; and the other end must match its reference within the
 * absolute 1e-12.
 *
 * Prints one line per endpoint.
 *
 * @return int
 *   0 when every check passed, otherwise 1.
 */
static int check_wilson_edges(void) {
  int failures = 0;
  for (size_t i = 0; i < wilson_edge_answer_count; i++) {
    double ci_low = 0.0;
    double ci_high = 0.0;
    int status = stats_wilson_interval(wilson_edge_answers[i].successes, wilson_edge_answers[i].trials, &ci_low, &ci_high);
    if (status != 0) {
      failures += report_wilson_error(wilson_edge_answers[i].case_name, status);
      continue;
    }

    // The clamp's guarantee: both ends stay inside [0, 1], exactly.
    char name[REPORT_NAME_SIZE];
    if (wilson_ends_outside_unit_interval(ci_low, ci_high)) {
      snprintf(name, sizeof(name), "%s, the ends leave [0, 1] (%.17g and %.17g)", wilson_edge_answers[i].case_name, ci_low, ci_high);
      failures += unit_test_report("stats_wilson_interval()", 0, name);
      continue;
    }

    // The edge ends, asserted exactly: with no successes the lower end
    // is exactly 0, and with all the successes the upper end is
    // exactly 1.
    if (wilson_edge_answers[i].successes == 0) {
      snprintf(name, sizeof(name), "stats_wilson_interval(): %s, the lower end is exactly 0", wilson_edge_answers[i].case_name);
      failures += unit_test_value(name, ci_low, 0.0, 0.0);
    } else {
      failures += check_wilson_endpoint_absolute(wilson_edge_answers[i].case_name, "lower end", ci_low, wilson_edge_answers[i].expected_low);
    }

    if (wilson_edge_answers[i].successes == wilson_edge_answers[i].trials) {
      snprintf(name, sizeof(name), "stats_wilson_interval(): %s, the upper end is exactly 1", wilson_edge_answers[i].case_name);
      failures += unit_test_value(name, ci_high, 1.0, 0.0);
    } else {
      failures += check_wilson_endpoint_absolute(wilson_edge_answers[i].case_name, "upper end", ci_high, wilson_edge_answers[i].expected_high);
    }
  }
  return failures;
}

/**
 * Check the Wilson refusals: no trials, more successes than trials, a NULL
 * output, and one place for both ends. Each must return 1.
 *
 * Prints one line per case.
 *
 * @return int
 *   0 when every case was refused, otherwise 1.
 */
static int check_wilson_refusals(void) {
  int failures = 0;
  double ci_low = 0.0;
  double ci_high = 0.0;

  // No trials: the proportion is undefined.
  int status = stats_wilson_interval(0, 0, &ci_low, &ci_high);
  failures += unit_test_report("stats_wilson_interval()", status == 1, "no trials are refused");

  // More successes than trials: not a count.
  status = stats_wilson_interval(5, 3, &ci_low, &ci_high);
  failures += unit_test_report("stats_wilson_interval()", status == 1, "more successes than trials are refused");

  // A NULL lower end.
  status = stats_wilson_interval(1, 10, NULL, &ci_high);
  failures += unit_test_report("stats_wilson_interval()", status == 1, "a NULL lower end is refused");

  // A NULL upper end.
  status = stats_wilson_interval(1, 10, &ci_low, NULL);
  failures += unit_test_report("stats_wilson_interval()", status == 1, "a NULL upper end is refused");

  // One place for both ends: the lower one would be lost.
  status = stats_wilson_interval(1, 10, &ci_low, &ci_low);
  failures += unit_test_report("stats_wilson_interval()", status == 1, "one place for both ends is refused");

  return failures;
}

/**
 * Check the Wilson symmetry: the interval of k successes in n trials
 * mirrors the interval of n - k around 0.5: its lower end equals
 * 1 minus the mirrored pair's upper end, and its upper end 1 minus the
 * mirrored pair's lower end, within the absolute 1e-12, the ends having
 * passed through sqrt.
 *
 * Prints one line per end.
 *
 * @return int
 *   0 when every pair passed, otherwise 1.
 */
static int check_wilson_symmetry(void) {
  int failures = 0;
  for (size_t i = 0; i < wilson_symmetry_case_count; i++) {
    size_t successes = wilson_symmetry_cases[i].successes;
    size_t trials = wilson_symmetry_cases[i].trials;

    // The mirrored pair: the same trials, the mirrored successes.
    size_t mirror_successes = trials - successes;

    // The pair's interval, then the mirror's.
    double ci_low = 0.0;
    double ci_high = 0.0;
    int status = stats_wilson_interval(successes, trials, &ci_low, &ci_high);
    if (status != 0) {
      failures += report_wilson_error(wilson_symmetry_cases[i].case_name, status);
      continue;
    }

    double mirror_low = 0.0;
    double mirror_high = 0.0;
    status = stats_wilson_interval(mirror_successes, trials, &mirror_low, &mirror_high);
    if (status != 0) {
      failures += report_wilson_error(wilson_symmetry_cases[i].case_name, status);
      continue;
    }

    // The mirrored ends: 1 minus the mirror's opposite end.
    double mirrored_high = 1.0 - mirror_high;
    double mirrored_low = 1.0 - mirror_low;

    // The pair's two ends against the mirror's two ends.
    failures += check_wilson_endpoint_absolute(wilson_symmetry_cases[i].case_name, "lower end", ci_low, mirrored_high);
    failures += check_wilson_endpoint_absolute(wilson_symmetry_cases[i].case_name, "upper end", ci_high, mirrored_low);
  }
  return failures;
}

/**
 * Check the Wilson containment: the interval holds the observed
 * proportion k/n, within the absolute 1e-12, at a low, a middle and a
 * high proportion.
 *
 * Prints one line per case.
 *
 * @return int
 *   0 when every case passed, otherwise 1.
 */
static int check_wilson_containment(void) {
  int failures = 0;
  for (size_t i = 0; i < wilson_containment_case_count; i++) {
    size_t successes = wilson_containment_cases[i].successes;
    size_t trials = wilson_containment_cases[i].trials;

    double ci_low = 0.0;
    double ci_high = 0.0;
    int status = stats_wilson_interval(successes, trials, &ci_low, &ci_high);
    if (status != 0) {
      failures += report_wilson_error(wilson_containment_cases[i].case_name, status);
      continue;
    }

    // The observed proportion, k/n.
    double trials_as_double = (double)trials;
    double proportion = (double)successes / trials_as_double;

    // The containment: the proportion inside the interval widened by the
    // absolute 1e-12 on either side.
    double low_band = ci_low - WILSON_ABSOLUTE_TOLERANCE;
    double high_band = ci_high + WILSON_ABSOLUTE_TOLERANCE;
    char name[REPORT_NAME_SIZE];
    snprintf(name, sizeof(name), "%s: the proportion %.17g lies in [%.17g, %.17g]", wilson_containment_cases[i].case_name, proportion, ci_low, ci_high);
    failures += unit_test_report("stats_wilson_interval()", (proportion >= low_band) && (proportion <= high_band), name);
  }
  return failures;
}

/**
 * Check the Wilson narrowing: at the same proportion, more trials give a
 * narrower interval: the width at 50 of 100 is below the width at 25 of
 * 50, strictly.
 *
 * Prints one line.
 *
 * @return int
 *   0 when the check passed, otherwise 1.
 */
static int check_wilson_narrowing(void) {
  // The interval at 50 of 100, then at 25 of 50: the same proportion of
  // a half, twice the trials.
  double ci_low_at_100 = 0.0;
  double ci_high_at_100 = 0.0;
  int status = stats_wilson_interval(50, 100, &ci_low_at_100, &ci_high_at_100);
  if (status != 0) {
    return report_wilson_error("50 of 100", status);
  }

  double ci_low_at_50 = 0.0;
  double ci_high_at_50 = 0.0;
  status = stats_wilson_interval(25, 50, &ci_low_at_50, &ci_high_at_50);
  if (status != 0) {
    return report_wilson_error("25 of 50", status);
  }

  // The widths: the upper end minus the lower end.
  double width_at_100 = ci_high_at_100 - ci_low_at_100;
  double width_at_50 = ci_high_at_50 - ci_low_at_50;
  char name[REPORT_NAME_SIZE];
  snprintf(name, sizeof(name), "the width at 50 of 100 (%.17g) is below the width at 25 of 50 (%.17g)", width_at_100, width_at_50);
  return unit_test_report("stats_wilson_interval()", width_at_100 < width_at_50, name);
}

/** {@inheritdoc} */
int run_stats_unit_tests(void) {
  int failures = 0;

  // The combinatorics' known answers, the overflow boundary and the
  // small-n checks.
  failures += check_combination_known_answers();
  failures += check_combination_overflow();
  failures += check_combination_largest_n();
  failures += check_pascal_identity();
  failures += check_symmetry();

  // The chi-square statistic.
  failures += check_chi_square_known_answers();
  failures += check_chi_square_empty();
  failures += check_chi_square_invalid();
  failures += check_chi_square_infinite_expected();
  failures += check_chi_square_zero_expected();
  failures += check_chi_square_largest_counts();

  // Holm's procedure.
  failures += check_holm_known_answers();
  failures += check_holm_refusals();
  failures += check_holm_empty();
  failures += check_holm_overlap();
  failures += check_holm_bounds_and_order();

  // The Wilson interval.
  failures += check_wilson_known_answers();
  failures += check_wilson_edges();
  failures += check_wilson_refusals();
  failures += check_wilson_symmetry();
  failures += check_wilson_containment();
  failures += check_wilson_narrowing();

  if (failures == 0) {
    return EXIT_SUCCESS;
  }
  return EXIT_FAILURE;
}
