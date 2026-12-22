#!/bin/bash
# Statistical tests of the integer MIXMAX (src/integer_code). Run from anywhere:
#
#   results/scripts/run_integer_mixmax_tests.sh [python]
#
# Needs the Cython module built (src/integer_code/setup.py), testu01_stdin built
# (compile_testu01_stdin.sh) and dieharder. Results go to results/TestU01/ and
# results/Dieharder/integer/. Crush takes about an hour per generator, BigCrush several.
set -u
PYTHON="${1:-python3}"
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
SEED=1
JOBS=6
ALL="N8 N17 N40 N60 N96 N120 N240 N256 N256-large-s"
BIG="N240 N256 N8"
mkdir -p "$ROOT/results/TestU01/crush" "$ROOT/results/TestU01/bigcrush" "$ROOT/results/Dieharder/integer"

run_testu01() {   # battery name
    cd "$ROOT/src" && "$PYTHON" -m integer_code.stream "$2" "$SEED" 2>/dev/null \
        | "$ROOT/results/scripts/testu01_stdin" "$1" "MIXMAX $2 seed $SEED" \
        > "$ROOT/results/TestU01/$1/$1_$2_seed$SEED.txt" 2>&1
}
run_dieharder() { # name
    cd "$ROOT/src" && "$PYTHON" -m integer_code.stream "$1" "$SEED" 2>/dev/null \
        | dieharder -g 200 -a -Y 1 > "$ROOT/results/Dieharder/integer/dieharder_$1_seed$SEED.txt" 2>&1
}
export -f run_testu01 run_dieharder
export ROOT PYTHON SEED

echo "$(date) Crush on: $ALL"
printf '%s\n' $ALL | xargs -P "$JOBS" -I{} bash -c 'run_testu01 crush {}'
echo "$(date) BigCrush and Dieharder on: $BIG"
{ for n in $BIG; do echo "run_testu01 bigcrush $n"; echo "run_dieharder $n"; done; } \
    | xargs -P "$JOBS" -I{} bash -c '{}'
echo "$(date) done"
