"""Section 4.1. Check rational favourability directly from the two tables of chosen matrices."""
import csv
import hashlib
from itertools import permutations
import json
from pathlib import Path

import numpy as np
from sympy import Matrix

from configuration_changes.verify_surface_rank import cubic

TABLES = Path(__file__).resolve().parents[1] / "data" / "chosen_configurations"
INPUTS = [
    ("01_direct_class_4874.csv", 4874,
     "b113531fdfd73248ae967acd91c3ffda751fffa735da2f36b03dbea3504a0fca"),
    ("02_extended_class_2635.csv", 2635,
     "9221fb0b4b48a56781b2662eb0f575d897a50871838dc8898784ed9058bfc157"),
]


def koszul(num, dims, columns):
    """Use one array column per subset S, including the empty and full subsets."""
    m, k = len(dims), len(columns)
    # Row sums bound all degrees and sum(dims) bounds every cohomological degree.
    if sum(dims) + 1 > np.iinfo(np.int16).max:
        raise ValueError("Dimension outside the integer range used here")
    sums = np.zeros((m, 1 << k), dtype=np.int16)
    sizes = np.zeros(1 << k, dtype=np.int16)
    for a, col in enumerate(columns):
        h = 1 << a
        sums[:, h:2*h] = sums[:, :h] + np.asarray(col, dtype=np.int16)[:, None]
        sizes[h:2*h] = sizes[:h] + 1

    n = np.asarray(dims, dtype=np.int16)[:, None]

    def check(twist, degree, label):
        # On P^n, O(t) contributes only H^0 for t >= 0 or H^n for t <= -n-1.
        t = np.asarray(twist, dtype=np.int16)[:, None] - sums
        top = t <= -n - 1
        nonzero = ((t >= 0) | top).all(axis=0)
        q = (top * n).sum(axis=0)
        bad = nonzero & (q == sizes + degree)
        if bad.any():
            mask = int(bad.argmax())
            subset = [a+1 for a in range(k) if mask & (1 << a)]
            raise ValueError(f"CICY {num}, {label}, nonzero term for columns {subset}")

    for i in range(m):
        check([int(j == i) for j in range(m)], 2, f"row {i+1}")
    for a, col in enumerate(columns):
        check(col, 1, f"column {a+1}")


def gram(dims, columns):
    """Sum the triple products over the third factor for w = sum J_i."""
    entries = [[0] * len(dims) for _ in dims]
    for i, j, k, value in cubic(dims, columns):
        for a, b, _ in set(permutations((i, j, k))):
            entries[a][b] += value
    return Matrix(entries)


def main():
    seen = set()
    rows = cols = subsets = 0
    for name, expected, digest in INPUTS:
        path = TABLES / name
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Unexpected input file {name}")
        previous = len(seen)
        with path.open(encoding="utf-8-sig", newline="") as stream:
            for row in csv.DictReader(stream):
                num = int(row["Num"])
                dims = tuple(json.loads(row["Ambient dimensions"]))
                matrix = json.loads(row["Chosen configuration matrix"])
                k = sum(dims) - 3
                if (num in seen or not 1 <= num <= 7890 or k < 1 or
                        len(dims) != len(matrix) or any(
                            n < 1 or len(r) != k or sum(r) != n + 1 or
                            any(type(x) is not int or x < 0 for x in r)
                            for n, r in zip(dims, matrix))):
                    raise ValueError(f"Invalid configuration {num}")
                columns = list(zip(*matrix))
                koszul(num, dims, columns)
                if gram(dims, columns).det(method="domain-ge") == 0:
                    raise ValueError(f"CICY {num} has a singular Gram matrix")
                seen.add(num)
                rows += len(dims)
                cols += k
                subsets += 1 << k
        if len(seen) - previous != expected:
            raise ValueError(f"Wrong number of entries in {name}")
        print(f"{name} passed for {expected} entries.")
    if (rows, cols) != (54853, 64408):
        raise ValueError("Unexpected twist counts")
    print(f"Koszul vanishing for {rows} row and {cols} column twists "
          f"over {subsets} column subsets. All {len(seen)} Gram matrices are nonsingular.")


if __name__ == "__main__":
    main()
