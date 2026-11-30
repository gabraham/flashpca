#!/bin/bash
# Tests of the flashpca command-line program.
#
# usage: tests/run_tests.sh [/path/to/flashpca]     (default: ./flashpca)
#
# 1. Runs the cases in tests/cases.txt and compares the output files with
#    tests/reference, which was produced by flashpca 2.0 (see
#    make_reference.sh).
# 2. Checks properties that don't need a reference: the results don't depend
#    on the number of threads, on the block size, or on --batch; --check
#    accepts the eigen-decomposition; projecting the same samples gives back
#    the principal components; and errors are reported.
#
# Needs bash and python3 (standard library only). The output of each run is
# left in a new directory under $TMPDIR (default /tmp), named at the end.
set -u

BIN=${1:-./flashpca}
[ -x "$BIN" ] || { echo "can't run '$BIN'" >&2; exit 2; }
BIN=$(cd "$(dirname "$BIN")" && pwd)/$(basename "$BIN")
HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(dirname "$HERE")
CHR1=$ROOT/flashpcaR/inst/extdata/data_chr1
DATA=$HERE/data
PYTHON=${PYTHON:-python3}
OUT=$(mktemp -d "${TMPDIR:-/tmp}/flashpca-tests.XXXXXX")
TIGHT="--tol 1e-11 --maxiter 1000 --precision 10 --notime"

npass=0
nfail=0
pass() { npass=$((npass + 1)); echo "ok    $1"; }
fail() { nfail=$((nfail + 1)); echo "FAIL  $1"; [ $# -gt 1 ] && echo "$2" | sed 's/^/         /'; }

# run NAME ARGS...: runs flashpca in $OUT/NAME, returns its exit status
run() {
   local name=$1; shift
   mkdir -p "$OUT/$name"
   (cd "$OUT/$name" && "$BIN" "$@" > log.txt 2> err.txt)
}

# same DIR1 DIR2 [TOL]: do the output files agree?
same() { "$PYTHON" "$HERE/compare.py" "$1" "$2" "${3:-1e-6}"; }

# ---- 1. against the reference outputs
while IFS='|' read -r name args; do
   case "$name" in ''|'#'*) continue ;; esac
   args=${args//\{CHR1\}/$CHR1}
   args=${args//\{DATA\}/$DATA}
   # shellcheck disable=SC2086
   if ! run "$name" $args $TIGHT; then
      fail "$name: flashpca failed" "$(tail -n 3 "$OUT/$name/err.txt")"
   elif msg=$(same "$HERE/reference/$name" "$OUT/$name"); then
      pass "$name matches the reference ($(echo "$msg" | tail -n 1))"
   else
      fail "$name differs from the reference" "$msg"
   fi
done < "$HERE/cases.txt"

# ---- 2. properties
PCA="--bfile $CHR1 --ndim 5 --outload loadings.txt --outmeansd meansd.txt $TIGHT"

# shellcheck disable=SC2086
run threads1 $PCA --numthreads 1
# shellcheck disable=SC2086
run threads2 $PCA --numthreads 2
identical=yes
for f in eigenvalues.txt eigenvectors.txt pcs.txt loadings.txt pve.txt; do
   cmp -s "$OUT/pca/$f" "$OUT/threads1/$f" || identical=no
   cmp -s "$OUT/pca/$f" "$OUT/threads2/$f" || identical=no
done
if [ $identical = yes ]; then
   pass "results are identical for 1, 2 and all threads"
else
   fail "results depend on the number of threads"
fi

# Small block sizes are normally rounded up to 64MB of packed genotypes, which
# is more than these files; FLASHPCA_MIN_BLOCK_BYTES lowers that so that
# reading the data in several blocks is really tested (1129 blocks for
# --blocksize 1)
for b in 1 100 1129 5000; do
   # shellcheck disable=SC2086
   (export FLASHPCA_MIN_BLOCK_BYTES=1; run block$b $PCA --blocksize $b --verbose)
   nblocks=$(sed -n 's/.*Using blocksize [0-9]*, \([0-9]*\) blocks.*/\1/p' "$OUT/block$b/log.txt" | head -n 1)
   if msg=$(same "$OUT/pca" "$OUT/block$b"); then
      pass "--blocksize $b ($nblocks blocks) gives the same results"
   else
      fail "--blocksize $b" "$msg"
   fi
done

# shellcheck disable=SC2086
run block_rounded $PCA --blocksize 1 --verbose
if grep -q "Using blocksize 1129, 1 blocks" "$OUT/block_rounded/log.txt"; then
   pass "a small --blocksize is rounded up"
else
   fail "a small --blocksize wasn't rounded up"
fi

# --fixsign: the largest element (in absolute value) of each eigenvector is
# positive, and the PCs and loadings have the matching signs
# shellcheck disable=SC2086
if ! run fixsign $PCA --fixsign; then
   fail "--fixsign: flashpca failed" "$(tail -n 2 "$OUT/fixsign/err.txt")"
elif msg=$("$PYTHON" - "$OUT/pca" "$OUT/fixsign" <<'PYEOF'
import sys
def cols(fn, skip):
    rows = [l.split()[skip:] for l in open(fn)][1:]
    return [[float(r[j]) for r in rows] for j in range(len(rows[0]))]
a, b = sys.argv[1], sys.argv[2]
ok = True
u0, u1 = cols(a + "/eigenvectors.txt", 2), cols(b + "/eigenvectors.txt", 2)
flips = []
for j, (c0, c1) in enumerate(zip(u0, u1)):
    big = max(range(len(c1)), key=lambda i: abs(c1[i]))
    if c1[big] <= 0:
        print("eigenvector %d: largest element is negative" % (j + 1)); ok = False
    s = 1.0 if c0[big] * c1[big] > 0 else -1.0
    flips.append(s)
    if max(abs(x * s - y) for x, y in zip(c0, c1)) > 1e-9:
        print("eigenvector %d differs by more than its sign" % (j + 1)); ok = False
for name, skip in (("pcs.txt", 2), ("loadings.txt", 2)):
    for j, (c0, c1) in enumerate(zip(cols(a + "/" + name, skip), cols(b + "/" + name, skip))):
        if max(abs(x * flips[j] - y) for x, y in zip(c0, c1)) > 1e-9:
            print("%s column %d doesn't have the sign of its eigenvector" % (name, j + 1)); ok = False
if all(s > 0 for s in flips):
    print("no eigenvector changed sign, so this didn't test anything"); ok = False
sys.exit(0 if ok else 1)
PYEOF
); then
   pass "--fixsign gives each eigenvector a positive largest element"
else
   fail "--fixsign" "$msg"
fi

# The bed file is memory-mapped where that is possible; reading it into a
# buffer instead must make no difference at all
# shellcheck disable=SC2086
run nommap $PCA --nommap
# shellcheck disable=SC2086
(export FLASHPCA_MIN_BLOCK_BYTES=1; run nommap_blocks $PCA --nommap --blocksize 100)
# shellcheck disable=SC2086
(export FLASHPCA_NO_MMAP=1; run nommap_env $PCA)
identical=yes
for f in eigenvalues.txt eigenvectors.txt pcs.txt loadings.txt pve.txt meansd.txt; do
   cmp -s "$OUT/pca/$f" "$OUT/nommap/$f" || identical=no
   cmp -s "$OUT/pca/$f" "$OUT/nommap_env/$f" || identical=no
   cmp -s "$OUT/block100/$f" "$OUT/nommap_blocks/$f" || identical=no
done
if [ $identical = yes ]; then
   pass "results are identical with and without memory-mapping the bed file"
else
   fail "results differ without memory-mapping (--nommap, FLASHPCA_NO_MMAP)"
fi

# shellcheck disable=SC2086
run batch $PCA --batch
if msg=$(same "$OUT/pca" "$OUT/batch"); then
   pass "--batch gives the same results"
else
   fail "--batch" "$msg"
fi

# --check reports the root mean squared error of (X X' U) / p - U D^2
mkdir -p "$OUT/check"
cp "$OUT/pca/eigenvectors.txt" "$OUT/pca/eigenvalues.txt" "$OUT/check/"
run check --bfile "$CHR1" --check --outvec eigenvectors.txt \
   --outval eigenvalues.txt --verbose
rmse=$(sed -n 's/.*Root mean squared error: \([^ ]*\).*/\1/p' "$OUT/check/log.txt")
if [ -n "$rmse" ] && awk -v x="$rmse" 'BEGIN { exit !(x < 1e-6) }'; then
   pass "--check accepts the decomposition (RMSE $rmse)"
else
   fail "--check (RMSE '$rmse')" "$(tail -n 3 "$OUT/check/err.txt")"
fi

# and it must notice a wrong one (the eigenvalues in the wrong order)
mkdir -p "$OUT/check_wrong"
cp "$OUT/pca/eigenvectors.txt" "$OUT/check_wrong/"
sort -g "$OUT/pca/eigenvalues.txt" > "$OUT/check_wrong/eigenvalues.txt"
run check_wrong --bfile "$CHR1" --check --outvec eigenvectors.txt \
   --outval eigenvalues.txt --verbose
rmse=$(sed -n 's/.*Root mean squared error: \([^ ]*\).*/\1/p' "$OUT/check_wrong/log.txt")
if [ -n "$rmse" ] && awk -v x="$rmse" 'BEGIN { exit !(x > 1e-3) }'; then
   pass "--check rejects a wrong decomposition (RMSE $rmse)"
else
   fail "--check didn't reject a wrong decomposition (RMSE '$rmse')"
fi

# Projecting the same samples must give back the principal components
mkdir -p "$OUT/project"
cp "$OUT/pca/loadings.txt" "$OUT/pca/meansd.txt" "$OUT/project/"
run project --bfile "$CHR1" --project --inload loadings.txt \
   --inmeansd meansd.txt --outproj projection.txt --precision 10
mkdir -p "$OUT/project_cmp1" "$OUT/project_cmp2"
cp "$OUT/pca/pcs.txt" "$OUT/project_cmp1/pcs.txt"
cp "$OUT/project/projection.txt" "$OUT/project_cmp2/pcs.txt" 2> /dev/null
if msg=$(same "$OUT/project_cmp1" "$OUT/project_cmp2"); then
   pass "--project gives back the principal components"
else
   fail "--project" "$msg"
fi

# The same, for data with SNPs that don't vary
mkdir -p "$OUT/project_edge"
cp "$OUT/edge43/loadings.txt" "$OUT/edge43/meansd.txt" "$OUT/project_edge/"
run project_edge --bfile "$DATA/edge43" --project --inload loadings.txt \
   --inmeansd meansd.txt --outproj projection.txt --precision 10
mkdir -p "$OUT/project_edge_cmp1" "$OUT/project_edge_cmp2"
cp "$OUT/edge43/pcs.txt" "$OUT/project_edge_cmp1/pcs.txt"
cp "$OUT/project_edge/projection.txt" "$OUT/project_edge_cmp2/pcs.txt" 2> /dev/null
if msg=$(same "$OUT/project_edge_cmp1" "$OUT/project_edge_cmp2"); then
   pass "--project with SNPs that don't vary"
else
   fail "--project with SNPs that don't vary" "$msg"
fi

# Errors
if run err_nofile --bfile /nonexistent/fileset --ndim 5; then
   fail "a missing fileset wasn't an error"
else
   pass "a missing fileset is an error"
fi

# shellcheck disable=SC2086
if run err_converge --bfile "$CHR1" --ndim 5 --maxiter 1 --tol 1e-14; then
   fail "a PCA that can't converge wasn't an error"
elif grep -q "not successful" "$OUT/err_converge/log.txt" "$OUT/err_converge/err.txt"; then
   pass "a PCA that can't converge is reported"
else
   fail "a PCA that can't converge has no useful message" \
      "$(tail -n 2 "$OUT/err_converge/err.txt")"
fi

if run err_ndim --bfile "$DATA/edge40" --ndim 100; then
   fail "too many dimensions wasn't an error"
else
   pass "too many dimensions is an error"
fi

echo
echo "$npass passed, $nfail failed (output in $OUT)"
[ $nfail -eq 0 ]
