#!/bin/bash
#
# @file valgrind.sh
# @brief Builds the test app without the sanitizers and runs it under Valgrind.
#
# This script compiles the test application, which contains the library's
# sources, for the portable target -march=x86-64-v2, without the sanitizers,
# and runs it under Valgrind's Memcheck from the project root. Memcheck fails
# the run on any error, which fails the CI job. The build uses the portable
# target because Valgrind may not handle every -march=native instruction.
#
# @usage
# Run this script from the root of your project:
#   .github/valgrind.sh;

# Determine the directory of the script.
# One step per line, so each result has a name and its failure can be checked.
script_path=$(readlink -f "$0");
if [ $? -ne 0 ]; then
  echo "Build failed: cannot locate this script." >&2;
  exit 1;
fi;
SCRIPT_DIR=$(dirname "$script_path");
# Load helper functions.
source "$SCRIPT_DIR/helper.sh";

# Global settings.
BASE_NAME='libstats';   # Base name for the project.
PROJECT_PATH=$(pwd);   # Root path of the project.
TARGET='x86-64-v2';    # Portable target for the build Valgrind runs.

# Search paths for library and test code.
CODE_SEARCH_PATHS="$PROJECT_PATH/include $PROJECT_PATH/src $PROJECT_PATH/tests";

# Build path.
BASE_BUILD_PATH="$PROJECT_PATH/build/valgrind";

# Memcheck flags: fail on any error, report every leak, and track where
# uninitialized values come from.
VALGRIND_FLAGS='--error-exitcode=1 --leak-check=full --errors-for-leak-kinds=definite,indirect --track-origins=yes';

# Clean up the build directory before the build.
clean_directory "$BASE_BUILD_PATH";

# Get the list of code files to compile.
files_to_compile=$(get_files_to_compile "$CODE_SEARCH_PATHS");
if [ $? -ne 0 ]; then
  echo "Build failed: cannot list the code files." >&2;
  exit 1;
fi;

# Compile the test app for the portable target, without the sanitizers.
# -lm links the sqrt the Wilson interval calls.
gcc -O3 -march="$TARGET" -ffp-contract=off -g -fpic -Wall -Werror -pedantic-errors -std=c11 $FAMILY_WARNING_FLAGS -o "$BASE_BUILD_PATH/$BASE_NAME.app" $files_to_compile -lm;
if [ $? -ne 0 ]; then
  echo "Compile Failed!";
  exit 1;
fi;

# Run the test app under Memcheck, from the project root.
valgrind $VALGRIND_FLAGS "$BASE_BUILD_PATH/$BASE_NAME.app";
if [ $? -ne 0 ]; then
  echo "Memcheck found a problem!";
  exit 1;
fi;

# Clean precompiled header files from the project directories.
clean_project_precompiled_headers "$PROJECT_PATH" > /dev/null;
