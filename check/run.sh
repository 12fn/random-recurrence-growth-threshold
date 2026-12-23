#!/bin/sh
# Verify the certificates, one process at a time, in a temporary folder.
#   sh check/run.sh         the hand proofs, both checkers on all stored certificates, and tests: under a minute on one core.
#                           This proves decay up to 0.702582 and growth from 0.702585
#   sh check/run.sh full    also the narrow window (0.70258322 and 0.70258325, about 16 minutes, below 4 GB of memory)
#                           and the tables of the paper (about 7 minutes more)
# Needs g++ with C++17, and Python 3.9 or later with sympy, mpmath and numpy. PYTHON selects the Python program. No network.
# The output is compared with the stored .log files. With LOGS set to a directory it is written there instead.
# Programs that search for test functions use the C library or numpy, so on another system their last digits can differ. They are marked "search".
# There a difference is only reported. What such a program prints as proved is proved in either case.
set -eu
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
py=${PYTHON:-python3}
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
compare() {   # name of the log, "exact" or "search"
    if [ -n "${LOGS:-}" ]; then mkdir -p "$LOGS"; cp "$tmp/new" "$LOGS/$1"; echo "$1: written"
    elif diff "logs/$1" "$tmp/new"; then echo "$1: output matches"
    elif [ "$2" = search ]; then echo "$1: other digits than stored (see above)"
    else echo "$1: DIFFERENT OUTPUT"; exit 1; fi
}
rejects() { if nice "$@" >> "$tmp/new"; then echo "NOT REJECTED: $*"; exit 1; fi; }

F="-O2 -std=c++17 -ffp-contract=off"
for p in checker dump grid rise; do g++ $F -o "$tmp/$p" $p.cpp; done
for p in refcheck dumpU own rise_ref; do g++ -O2 -std=c++17 -o "$tmp/$p" second/$p.cpp; done

echo "== by hand: beta <= 1/2 and beta >= 9/10, in rational arithmetic"
nice "$py" hand.py > "$tmp/new"; compare hand.log exact
echo "== the experiment of the README (a simulation)"
nice "$py" coins.py > "$tmp/new"; compare coins.log search
echo "== stored certificates, first checker"
{ nice "$tmp/checker" data/decay.bin 1 0.5 0.702582 verbose; nice "$tmp/checker" data/growth.bin -1 0.9 0.702585 verbose; } > "$tmp/new"
grep PROVED "$tmp/new"; [ "$(grep -c PROVED "$tmp/new")" = 2 ]; compare checker.log exact
echo "== stored certificates, second checker"
{ nice "$tmp/refcheck" data/decay.bin 1 500000000000 702582000000; nice "$tmp/refcheck" data/growth.bin -1 900000000000 702585000000; } > "$tmp/new"
grep CONFIRMED "$tmp/new"; [ "$(grep -c CONFIRMED "$tmp/new")" = 2 ]; compare second.log exact
echo "== both must reject: wrong sign, truncated file, claims beyond the data at either end"
: > "$tmp/new"; head -c 3000000 data/decay.bin > "$tmp/cut"
rejects "$tmp/checker" data/decay.bin -1 0.5 0.702582;  rejects "$tmp/refcheck" data/decay.bin -1 500000000000 702582000000
rejects "$tmp/checker" "$tmp/cut" 1 0.5 0.702582;       rejects "$tmp/refcheck" "$tmp/cut" 1 500000000000 702582000000
rejects "$tmp/checker" data/decay.bin 1 0.5 0.7025821;  rejects "$tmp/refcheck" data/decay.bin 1 500000000000 702582100000
rejects "$tmp/checker" data/decay.bin 1 0.4999 0.702582; rejects "$tmp/refcheck" data/decay.bin 1 499900000000 702582000000
compare reject.log exact
echo "== bounds of both checkers against 40-digit arithmetic at random points"
{ "$tmp/dump" data/decay.bin 1 200 > "$tmp/p"; nice "$py" test_bounds.py < "$tmp/p"; "$tmp/dump" data/growth.bin -1 200 > "$tmp/p"; nice "$py" test_bounds.py < "$tmp/p"
  "$tmp/dumpU" data/decay.bin 1 400 > "$tmp/p"; nice "$py" second/testU.py < "$tmp/p"; "$tmp/dumpU" data/growth.bin -1 400 > "$tmp/p"; nice "$py" second/testU.py < "$tmp/p"; } > "$tmp/new"
compare bounds.log exact
echo "== a third, cruder program (floating point with margins, not a proof)"
{ nice "$py" independent.py 0.702 1 200000 100; nice "$py" independent.py 0.703 -1 200000 100; } > "$tmp/new"; [ "$(grep -c confirmed "$tmp/new")" = 2 ]; compare independent.log search

if [ "${1:-}" = full ]; then
    echo "== the narrow window"
    sh narrow.sh > "$tmp/new"; compare narrow.log search
    echo "== bounds for lambda at single values of beta"
    { nice "$tmp/grid" 2e-6 0.015625 0.03125 0.0625 0.125 0.25 0.35 0.3674725 0.4 0.45 0.5 0.6 0.7 0.8 0.9 1.1 1.2 1.3 1.4 1.5; nice "$tmp/grid" 1e-7 1; } > "$tmp/new"; compare grid.log search
    { for b in 0.35 0.4 0.45; do for s in 1 -1; do nice "$tmp/own" $b $b $s 4000 400 9; done; done; } > "$tmp/new"; compare own.log search
    echo "== the rise between 0.5 and 1"
    nice "$tmp/rise" 0.5 1 80000 1e-4 > "$tmp/new"; compare rise.log search
    nice "$tmp/rise_ref" > "$tmp/new"; compare rise_second.log search
fi
echo "ALL CHECKS PASS"
