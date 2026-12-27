/**
 * @file refusals_main.c
 * @brief A program that makes every refused call of libstats and prints what comes back,
 * to show that the library itself prints nothing.
 */

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <test.h>
#include "../include/stats.h"

/**
 * The file that receives what is written to the standard error.
 */
#define ERROR_CAPTURE_FILE "refusals_error_capture.txt"

/**
 * Make every call that stats_holm_adjust() refuses, and prints what it returns.
 */
static void print_holm_refusals(void) {
  double adjusted[] = {0.0};
  const double refused_p_values[] = {1.5, -0.5, NAN, INFINITY};
  size_t refused_count = sizeof(refused_p_values) / sizeof(refused_p_values[0]);
  for (size_t i = 0; i < refused_count; i++) {
    int status = stats_holm_adjust(&refused_p_values[i], 1, adjusted);
    printf("stats_holm_adjust, wrong p-value %zu: %d\n", i, status);
  }
  double p_value = 0.5;
  int no_input = stats_holm_adjust(NULL, 1, adjusted);
  int no_output = stats_holm_adjust(&p_value, 1, NULL);
  printf("stats_holm_adjust, no input: %d\n", no_input);
  int overlap = stats_holm_adjust(adjusted, 1, adjusted);
  printf("stats_holm_adjust, no output: %d\n", no_output);
  printf("stats_holm_adjust, one array for the input and the output: %d\n", overlap);
}

/**
 * Make every call that stats_wilson_interval() refuses, and prints what it
 * returns.
 */
static void print_wilson_refusals(void) {
  double low = 0.0;
  double high = 0.0;
  int no_trials = stats_wilson_interval(0, 0, &low, &high);
  int too_many = stats_wilson_interval(2, 1, &low, &high);
  int no_low = stats_wilson_interval(1, 2, NULL, &high);
  int no_high = stats_wilson_interval(1, 2, &low, NULL);
  printf("stats_wilson_interval, no trials: %d\n", no_trials);
  printf("stats_wilson_interval, more successes than trials: %d\n", too_many);
  printf("stats_wilson_interval, no lower end: %d\n", no_low);
  int one_place = stats_wilson_interval(1, 2, &low, &low);
  printf("stats_wilson_interval, no upper end: %d\n", no_high);
  printf("stats_wilson_interval, one place for both ends: %d\n", one_place);
}

/**
 * Make every call that stats_percentile() refuses, and prints what it returns.
 */
static void print_percentile_refusals(void) {
  double percentile = 0.0;
  double value = 1.0;
  double not_finite = INFINITY;
  int no_values = stats_percentile(NULL, 1, 50, &percentile);
  int empty = stats_percentile(&value, 0, 50, &percentile);
  int too_small = stats_percentile(&value, 1, 0, &percentile);
  int too_large = stats_percentile(&value, 1, 101, &percentile);
  int infinite = stats_percentile(&not_finite, 1, 50, &percentile);
  int no_output = stats_percentile(&value, 1, 50, NULL);
  printf("stats_percentile, no array: %d\n", no_values);
  printf("stats_percentile, no values: %d\n", empty);
  printf("stats_percentile, 0 percent: %d\n", too_small);
  printf("stats_percentile, 101 percent: %d\n", too_large);
  printf("stats_percentile, an infinite value: %d\n", infinite);
  printf("stats_percentile, no output: %d\n", no_output);
}

/**
 * Make the calls that the other three functions answer with a special value, and
 * prints that value.
 */
static void print_special_results(void) {
  double count = 1.0;
  double no_observed = stats_chi_square(NULL, &count, 1);
  int is_nan = (isnan(no_observed) != 0);
  double no_simulated = stats_monte_carlo_p_value(1.0, NULL, 1, 0.0);
  int is_p_value_nan = (isnan(no_simulated) != 0);
  size_t too_many_chosen = stats_combinations(1, 2);
  size_t too_large = stats_combinations(SIZE_MAX, 2);
  printf("stats_chi_square, no observed counts, NAN: %d\n", is_nan);
  printf("stats_monte_carlo_p_value, no simulated values, NAN: %d\n", is_p_value_nan);
  printf("stats_combinations, more chosen than there are: %zu\n", too_many_chosen);
  printf("stats_combinations, too large a result: %zu\n", too_large);
}

/**
 * Make every refused call of the library with the standard error in a file, and
 * prints how many bytes came there: none.
 *
 * What it prints is compared with tests/expected/refusals.txt, so a line that the
 * library writes to the standard output is seen too.
 *
 * @return int
 *   EXIT_SUCCESS when the standard error went to the file, otherwise
 *   EXIT_FAILURE.
 */
int main(void) {
  if (unit_test_capture_errors(ERROR_CAPTURE_FILE) != 0) {
    printf("The standard error can't go to a file.\n");
    return EXIT_FAILURE;
  }
  print_holm_refusals();
  print_wilson_refusals();
  print_percentile_refusals();
  print_special_results();
  const long byte_count = unit_test_count_captured(ERROR_CAPTURE_FILE);
  (void)remove(ERROR_CAPTURE_FILE);
  printf("bytes on the standard error: %ld\n", byte_count);
  return EXIT_SUCCESS;
}
