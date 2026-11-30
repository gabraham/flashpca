#!/usr/bin/env python3
"""Compares the text output files of two flashpca runs.

usage: compare.py DIR1 DIR2 [TOLERANCE]

Every *.txt file in DIR1 must exist in DIR2, with the same layout. Numeric
columns must agree to within TOLERANCE (default 1e-6), relative to the largest
absolute value in the column. The sign of an eigenvector is arbitrary and can
differ between platforms and versions of the libraries, so each numeric
column is compared up to its sign, except in the files listed in SIGNED.
Missing values (nan) must be in the same places. Only the Python standard
library is used.
"""
import math
import os
import sys

# files whose columns have a meaningful sign
SIGNED = {"eigenvalues.txt", "pve.txt", "meansd.txt", "ucca.txt"}
IGNORED = {"log.txt", "err.txt"}


def read(filename):
    with open(filename) as f:
        return [line.split() for line in f]


def number(x):
    try:
        return float(x)
    except ValueError:
        return None


def compare(file1, file2, signed, tol):
    """Returns (largest relative difference, list of problems)"""
    rows1, rows2 = read(file1), read(file2)
    if len(rows1) != len(rows2):
        return 0.0, ["%d rows vs %d" % (len(rows1), len(rows2))]
    if any(len(r1) != len(r2) for r1, r2 in zip(rows1, rows2)):
        return 0.0, ["different numbers of columns"]
    worst, problems = 0.0, []
    for j in range(max((len(r) for r in rows1), default=0)):
        col1 = [r[j] for r in rows1 if len(r) > j]
        col2 = [r[j] for r in rows2 if len(r) > j]
        nums = []
        for x, y in zip(col1, col2):
            a, b = number(x), number(y)
            if a is None or b is None:
                if x != y:
                    problems.append("column %d: '%s' vs '%s'" % (j + 1, x, y))
                    break
            elif math.isnan(a) != math.isnan(b):
                problems.append("column %d: nan in one file only" % (j + 1))
                break
            elif not math.isnan(a):
                nums.append((a, b))
        if not nums:
            continue
        sign = 1.0
        if not signed and sum(a * b for a, b in nums) < 0:
            sign = -1.0
        scale = max(max(abs(a), abs(b)) for a, b in nums)
        if scale > 0:
            diff = max(abs(a - sign * b) for a, b in nums) / scale
            worst = max(worst, diff)
            if not diff <= tol:
                problems.append("column %d: relative difference %.3g"
                                % (j + 1, diff))
    return worst, problems


def main():
    dir1, dir2 = sys.argv[1], sys.argv[2]
    tol = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-6
    files = sorted(f for f in os.listdir(dir1)
                   if f.endswith(".txt") and f not in IGNORED)
    if not files:
        print("no output files in " + dir1)
        return 1
    worst, failed = 0.0, False
    for f in files:
        other = os.path.join(dir2, f)
        if not os.path.exists(other):
            print("%s: missing from %s" % (f, dir2))
            failed = True
            continue
        w, problems = compare(os.path.join(dir1, f), other, f in SIGNED, tol)
        worst = max(worst, w)
        for p in problems[:5]:
            print("%s: %s" % (f, p))
        failed = failed or bool(problems)
    print("%d files, largest relative difference %.2e" % (len(files), worst))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
