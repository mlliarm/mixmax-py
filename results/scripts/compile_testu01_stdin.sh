#!/bin/bash
# Build testu01_stdin against TestU01 installed in $TESTU01 (default ~/TestU01,
# as prepare_install_build_TestU01.sh installs it). No environment variables are needed
# to run it: the library path is stored in the binary.
set -e
TESTU01="${TESTU01:-$HOME/TestU01}"
cd "$(dirname "$0")"
gcc -O2 -o testu01_stdin testu01_stdin.c \
    -I"$TESTU01/include" -L"$TESTU01/lib" -Wl,-rpath,"$TESTU01/lib" \
    -ltestu01 -lprobdist -lmylib -lm
echo "Built $(pwd)/testu01_stdin"
