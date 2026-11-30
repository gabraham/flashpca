#!/bin/bash
# Regenerates tests/reference by running the cases in tests/cases.txt.
#
# usage: tests/make_reference.sh /path/to/flashpca
#
# The reference outputs in the repository were produced by flashpca 2.0 (the
# code before the products were computed on the packed genotypes), so that the
# tests compare the current code against the original implementation. Only
# regenerate them when a change in the results is intended.
set -eu
[ $# -eq 1 ] || { echo "usage: $0 /path/to/flashpca" >&2; exit 2; }
BIN=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(dirname "$HERE")
CHR1=$ROOT/flashpcaR/inst/extdata/data_chr1
DATA=$HERE/data

grep -v '^#' "$HERE/cases.txt" | while IFS='|' read -r name args; do
   [ -n "$name" ] || continue
   args=${args//\{CHR1\}/$CHR1}
   args=${args//\{DATA\}/$DATA}
   mkdir -p "$HERE/reference/$name"
   # shellcheck disable=SC2086
   (cd "$HERE/reference/$name" &&
      "$BIN" $args --tol 1e-11 --maxiter 1000 --precision 10 --notime \
	 > /dev/null)
   echo "$name: $(ls "$HERE/reference/$name" | tr '\n' ' ')"
done
