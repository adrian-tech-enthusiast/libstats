#!/bin/bash
#
# @file sanitizer.sh
# @brief Builds the test app with the sanitizers and runs it.
#
# This script compiles the test application, which contains the library's
# sources, with AddressSanitizer, UndefinedBehaviorSanitizer and
# LeakSanitizer, and runs it from the project root. LeakSanitizer is enabled
# automatically by AddressSanitizer on Linux, so the run covers all three. A
# sanitizer finding makes the run exit non-zero, which fails the CI job.
#
# @usage
# Run this script from the root of your project:
#   .github/sanitizer.sh;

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

# Search paths for library and test code.
CODE_SEARCH_PATHS="$PROJECT_PATH/include $PROJECT_PATH/src $PROJECT_PATH/tests";

# Build path.
BASE_BUILD_PATH="$PROJECT_PATH/build/sanitizer";

# Sanitizer flags: AddressSanitizer (with LeakSanitizer) and
# UndefinedBehaviorSanitizer; -fno-sanitize-recover=all stops the run at the
# first finding.
SANITIZER_FLAGS='-fsanitize=address,undefined -fno-sanitize-recover=all';

# Clean up the build directory before the build.
clean_directory "$BASE_BUILD_PATH";

# Get the list of code files to compile.
files_to_compile=$(get_files_to_compile "$CODE_SEARCH_PATHS");
if [ $? -ne 0 ]; then
  echo "Build failed: cannot list the code files." >&2;
  exit 1;
fi;

# Compile the test app with the sanitizers, for the portable target.
# -lm links the sqrt the Wilson interval calls.
gcc -O3 -march=x86-64-v2 -ffp-contract=off -g -fpic -Wall -Werror -pedantic-errors -std=c11 $FAMILY_WARNING_FLAGS $SANITIZER_FLAGS -o "$BASE_BUILD_PATH/$BASE_NAME.app" $files_to_compile -lm;
if [ $? -ne 0 ]; then
  echo "Compile Failed!";
  exit 1;
fi;

# Run the test app under the sanitizers, from the project root.
"$BASE_BUILD_PATH/$BASE_NAME.app";
if [ $? -ne 0 ]; then
  echo "The test app failed under the sanitizers!";
  exit 1;
fi;

# Clean precompiled header files from the project directories.
clean_project_precompiled_headers "$PROJECT_PATH" > /dev/null;
