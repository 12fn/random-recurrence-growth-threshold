#!/bin/sh
# The narrow window: decay on [0.702582, 0.70258322] and growth on [0.70258325, 0.702585], in 12 pieces.
#   sh narrow.sh        finds each certificate, checks it with both checkers, compares its SHA-256 sum with narrow.sha256 and deletes it
#   sh narrow.sh DIR    the same, but keeps the certificates in DIR (900 MB). A file that is already in DIR is checked, not computed again
# About 16 minutes on one core, below 4 GB of memory. The search calls log from the C library. With another library the files, and so the sums,
# can differ. That is not an error: only the two checkers count.
set -eu
here=$(cd "$(dirname "$0")" && pwd); export OMP_NUM_THREADS=1
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
dir=${1:-$tmp}; mkdir -p "$dir"; dir=$(cd "$dir" && pwd)
F="-O2 -std=c++17 -ffp-contract=off"
g++ $F -o "$tmp/checker" "$here/checker.cpp"; g++ $F -o "$tmp/search" "$here/search.cpp"; g++ -O2 -std=c++17 -o "$tmp/second" "$here/second/refcheck.cpp"
piece() {   # name, sign, end far from the threshold, end next to it (12 digits after the point)
    file=$dir/$1.bin
    if [ ! -f "$file" ]; then nice "$tmp/search" "$tmp/new" $2 0.$3 0.$4 .7 .22 40 > "$tmp/log" || { tail -2 "$tmp/log"; exit 1; }; mv "$tmp/new" "$file"; fi
    nice "$tmp/checker" "$file" $2 0.$3 0.$4
    nice "$tmp/second" "$file" $2 $3 $4
    sum=$(sha256sum < "$file" | cut -d' ' -f1)
    if [ -n "${SUMS:-}" ]; then echo "$sum  $1.bin" >> "$SUMS"
    elif grep -q "^$sum  $1.bin\$" "$here/narrow.sha256"; then echo "$1.bin: checksum as stored"
    else echo "$1.bin: other checksum than stored (another C library?)" >&2; fi
    [ "$dir" != "$tmp" ] || rm "$file"
}
piece decay-1  1 702582000000 702583000000
piece decay-2  1 702583000000 702583100000
piece decay-3  1 702583100000 702583170000
piece decay-4  1 702583170000 702583200000
piece decay-5  1 702583200000 702583210000
piece decay-6  1 702583210000 702583220000
piece growth-1 -1 702585000000 702584000000
piece growth-2 -1 702584000000 702583500000
piece growth-3 -1 702583500000 702583300000
piece growth-4 -1 702583300000 702583280000
piece growth-5 -1 702583280000 702583260000
piece growth-6 -1 702583260000 702583250000
