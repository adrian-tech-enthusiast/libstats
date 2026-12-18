#!/bin/bash
#
# @file analyzer.sh
# @brief Compiles the test app with gcc's static analyzer.
#
# This script compiles the test application, which contains the library's
# sources, with gcc's static analyzer (-fanalyzer), for the portable target.
# -Werror is in the flag set, so every analyzer report turns into a build
# failure, which fails the CI job. The analyzer reports at compile time, so
# the job runs no binary.
#
# @usage
# Run this script from the root of your project:
#   .github/analyzer.sh;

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
TARGET='x86-64-v2';    # Portable target for the analyzed build.

# Search paths for library and test code.
CODE_SEARCH_PATHS="$PROJECT_PATH/include $PROJECT_PATH/src $PROJECT_PATH/tests";

# Build path.
BASE_BUILD_PATH="$PROJECT_PATH/build/analyzer";

# Clean up the build directory before the build.
clean_directory "$BASE_BUILD_PATH";

# Get the list of code files to compile.
files_to_compile=$(get_files_to_compile "$CODE_SEARCH_PATHS");
if [ $? -ne 0 ]; then
  echo "Build failed: cannot list the code files." >&2;
  exit 1;
fi;

# Compile the test app with the static analyzer; -Werror fails the build on
# any analyzer report. -lm links the sqrt the Wilson interval calls.
gcc -O3 -march="$TARGET" -ffp-contract=off -g -fpic -Wall -Werror -pedantic-errors -std=c11 $FAMILY_WARNING_FLAGS -fanalyzer -o "$BASE_BUILD_PATH/$BASE_NAME.app" $files_to_compile -lm;
if [ $? -ne 0 ]; then
  echo "Compile Failed! The static analyzer may have reported a problem.";
  exit 1;
fi;

# Clean precompiled header files from the project directories.
clean_project_precompiled_headers "$PROJECT_PATH" > /dev/null;
