#include <stdlib.h>
#include "p_value_unit_tests.h"
#include "percentile_unit_tests.h"
#include "stats_unit_tests.h"

/**
 * Main Unit Testing controller function.
 *
 * @return int
 *   EXIT_SUCCESS when every test passed, otherwise EXIT_FAILURE.
 */
int main(void) {
  if (run_stats_unit_tests() != EXIT_SUCCESS) {
    // Unit tests failed.
    return EXIT_FAILURE;
  }
  if (run_percentile_unit_tests() != EXIT_SUCCESS) {
    // Unit tests failed.
    return EXIT_FAILURE;
  }
  if (run_p_value_unit_tests() != EXIT_SUCCESS) {
    // Unit tests failed.
    return EXIT_FAILURE;
  }
  // Unit tests succeeded.
  return EXIT_SUCCESS;
}
