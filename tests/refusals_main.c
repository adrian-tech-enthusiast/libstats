/**
 * @file refusals_main.c
 * @brief A program that makes one call for each kind of refusal of libstats and prints
 * what comes back, to show that the library itself prints nothing.
 */

#include <float.h>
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
 * Print the status that a call returned.
 *
 * @param const char *name
 *   The function, and what is wrong with the call.
 * @param int status
 *   The status.
 */
static void print_status(const char *name, int status) {
  printf("%s: %d\n", name, status);
}

/**
 * Print whether a call gave a NaN.
 *
 * @param const char *name
 *   The function, and what is wrong with the call.
 * @param double result
 *   What it gave.
 */
static void print_nan(const char *name, double result) {
  const char *kind = isnan(result) ? "NAN" : "a number";
  printf("%s: %s\n", name, kind);
}

/**
 * Print what stats_combinations() gives when there is no number to give.
 */
static void print_combinations_refusals(void) {
  size_t combinations = stats_combinations(1, 2);
  printf("stats_combinations, more chosen than there are: %zu\n", combinations);
  combinations = stats_combinations(SIZE_MAX, 2);
  printf("stats_combinations, too large a result: %zu\n", combinations);
}

/**
 * Print what stats_chi_square() gives for each kind of refusal.
 */
static void print_chi_square_refusals(void) {
  double count = 1.0;
  double negative = -1.0;
  double statistic = stats_chi_square(NULL, &count, 1);
  print_nan("stats_chi_square, no observed counts", statistic);
  statistic = stats_chi_square(&count, NULL, 1);
  print_nan("stats_chi_square, no expected counts", statistic);
  statistic = stats_chi_square(&negative, &count, 1);
  print_nan("stats_chi_square, a negative observed count", statistic);
  statistic = stats_chi_square(&count, &negative, 1);
  print_nan("stats_chi_square, a negative expected count", statistic);
}

/**
 * Print what stats_holm_adjust() returns for each kind of refusal.
 */
static void print_holm_refusals(void) {
  double adjusted[] = {0.0};
  double p_value = 0.5;
  double too_large = 1.5;
  int status = stats_holm_adjust(NULL, 1, adjusted);
  print_status("stats_holm_adjust, no input", status);
  status = stats_holm_adjust(&p_value, 1, NULL);
  print_status("stats_holm_adjust, no output", status);
  status = stats_holm_adjust(adjusted, 1, adjusted);
  print_status("stats_holm_adjust, one array for the input and the output", status);
  status = stats_holm_adjust(&too_large, 1, adjusted);
  print_status("stats_holm_adjust, a p-value above 1", status);
}

/**
 * Print what stats_wilson_interval() returns for each kind of refusal.
 */
static void print_wilson_refusals(void) {
  double low = 0.0;
  double high = 0.0;
  int status = stats_wilson_interval(0, 0, &low, &high);
  print_status("stats_wilson_interval, no trials", status);
  status = stats_wilson_interval(2, 1, &low, &high);
  print_status("stats_wilson_interval, more successes than trials", status);
  status = stats_wilson_interval(1, 2, NULL, &high);
  print_status("stats_wilson_interval, no lower end", status);
  status = stats_wilson_interval(1, 2, &low, NULL);
  print_status("stats_wilson_interval, no upper end", status);
  status = stats_wilson_interval(1, 2, &low, &low);
  print_status("stats_wilson_interval, one place for both ends", status);
}

/**
 * Print what stats_percentile() returns for each kind of refusal.
 */
static void print_percentile_refusals(void) {
  double percentile = 0.0;
  double value = 1.0;
  double not_finite = INFINITY;
  int status = stats_percentile(NULL, 1, 50, &percentile);
  print_status("stats_percentile, no array", status);
  status = stats_percentile(&value, 0, 50, &percentile);
  print_status("stats_percentile, no values", status);
  status = stats_percentile(&value, 1, 0, &percentile);
  print_status("stats_percentile, 0 percent", status);
  status = stats_percentile(&value, 1, 101, &percentile);
  print_status("stats_percentile, 101 percent", status);
  status = stats_percentile(&value, 1, 97.4999, &percentile);
  print_status("stats_percentile, four decimals", status);
  status = stats_percentile(&not_finite, 1, 50, &percentile);
  print_status("stats_percentile, an infinite value", status);
  status = stats_percentile(&value, 1, 50, NULL);
  print_status("stats_percentile, no output", status);
}

/**
 * Print what stats_monte_carlo_p_value() gives for each kind of refusal.
 */
static void print_p_value_refusals(void) {
  double simulated = 1.0;
  double failed = NAN;
  double p_value = stats_monte_carlo_p_value(1.0, NULL, 1, 0.0);
  print_nan("stats_monte_carlo_p_value, no simulated values", p_value);
  p_value = stats_monte_carlo_p_value(NAN, &simulated, 1, 0.0);
  print_nan("stats_monte_carlo_p_value, an observed NaN", p_value);
  p_value = stats_monte_carlo_p_value(1.0, &failed, 1, 0.0);
  print_nan("stats_monte_carlo_p_value, a simulated NaN", p_value);
  p_value = stats_monte_carlo_p_value(1.0, &simulated, 1, -1.0);
  print_nan("stats_monte_carlo_p_value, a negative tolerance", p_value);
  p_value = stats_monte_carlo_p_value(2.0, &simulated, 1, DBL_MAX);
  print_nan("stats_monte_carlo_p_value, a tolerance that is too large", p_value);
}

/**
 * Make one call for each kind of refusal with the standard error in a file, and print
 * how many bytes came there: none.
 *
 * What the program prints is compared with tests/expected/refusals.txt, so a line that
 * the library writes to the standard output is seen too.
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
  print_combinations_refusals();
  print_chi_square_refusals();
  print_holm_refusals();
  print_wilson_refusals();
  print_percentile_refusals();
  print_p_value_refusals();
  long byte_count = unit_test_count_captured(ERROR_CAPTURE_FILE);
  (void)remove(ERROR_CAPTURE_FILE);
  printf("bytes on the standard error: %ld\n", byte_count);
  return EXIT_SUCCESS;
}
