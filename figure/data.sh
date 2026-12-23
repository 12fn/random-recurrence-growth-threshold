#!/bin/sh
# Computes the data of the picture again: proved bounds for lambda = log sigma, by check/grid.cpp. A few minutes on one core.
set -eu
here=$(cd "$(dirname "$0")" && pwd); tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
g++ -O2 -std=c++17 -ffp-contract=off -o "$tmp/grid" "$here/../check/grid.cpp"
nice "$tmp/grid" 1e-4 $(awk 'BEGIN{for(k=6;k<=600;k++) printf "%.4f ",k/400}') > "$here/overview.txt"
nice "$tmp/grid" 1e-7 $(awk 'BEGIN{for(k=577;k<=590;k++) printf "0.702%d ",k}') > "$here/zoom.txt"
