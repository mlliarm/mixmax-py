#!/bin/bash
###########################################################################################
#
# mixmax-py - construction and spectral analysis of the MIXMAX C-system matrices A(N,s,m).
#
# Copyright (C) 2026  Michail Liarmakopoulos <mlliarm@yandex.com>
# Written with Claude (Anthropic) under the author's direction; see "AI assistance" in README.md.
# Licensed under the GNU General Public License v3.0 or later (see LICENSE).
#
###########################################################################################
#
# PARI/GP check of the row N = 60, s = 4 of Table 1 of K. Savvidy (2015), which uses a doubly
# special matrix (a32 = a54 = 3 + s) that src/integer_code does not build. Run from anywhere:
#
#   results/period/pari/run_pari_check.sh
#
# Needs gp (PARI/GP). Factors the cyclotomic values Phi_d(p), d | 60, JOBS at a time (default 3)
# at the lowest priority, each with full factoring for up to T seconds (default 600), then
# tests irreducibility and the period. About 10 minutes; the result goes to
# results/period/pari_N60_report.txt.

set -e
cd "$(dirname "$0")"
JOBS=${JOBS:-3}
T=${T:-600}
GP="gp -q -D parisizemax=4000000000"

rm -rf factors
mkdir factors
# the largest values first, so that the slow ones start together
printf '%s\n' 60 30 20 15 12 10 6 5 4 3 2 |
  xargs -P "$JOBS" -I{} sh -c "echo 'd = {}; T = $T; read(\"factor_phi.gp\")' | nice -n 19 $GP" 2>&1 |
  grep -v "stack size" || true
$GP period_N60.gp < /dev/null 2>&1 | grep -v "stack size" | sed 's/\x1b\[[0-9;]*m//g' > ../pari_N60_report.txt
cat ../pari_N60_report.txt
