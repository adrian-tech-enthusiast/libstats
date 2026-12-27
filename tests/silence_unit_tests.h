/**
 * @file silence_unit_tests.h
 * @brief The test that a refused call leaves the standard error empty.
 */

#ifndef SILENCE_UNIT_TESTS_H
#define SILENCE_UNIT_TESTS_H

/**
 * Run the test that a refused call leaves the standard error empty.
 *
 * @return int
 *   EXIT_SUCCESS when every check passed, otherwise EXIT_FAILURE.
 */
int run_silence_unit_tests(void);

#endif // SILENCE_UNIT_TESTS_H
