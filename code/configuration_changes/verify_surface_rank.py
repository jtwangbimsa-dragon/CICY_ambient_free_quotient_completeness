"""Check the surface Picard bound in Section 5.1.2 from the 4,874 chosen matrices."""
import argparse
import csv
import hashlib
import io
import itertools
import json
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "data/chosen_configurations/01_direct_class_4874.csv"
SOURCE_SHA256 = "b113531fdfd73248ae967acd91c3ffda751fffa735da2f36b03dbea3504a0fca"
DATA = ROOT / "data/surface_rank"


def configurations():
    if hashlib.sha256(SOURCE.read_bytes()).hexdigest() != SOURCE_SHA256:
        raise ValueError("Unexpected direct-class input file")
    seen = set()
    with SOURCE.open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            num = int(row["Num"])
            dims = tuple(json.loads(row["Ambient dimensions"]))
            matrix = json.loads(row["Chosen configuration matrix"])
            ncols = sum(dims) - 3
            if (num in seen or len(matrix) != len(dims) or ncols < 1 or
                    any(n < 1 or len(r) != ncols or sum(r) != n + 1 or
                        any(type(x) is not int or x < 0 for x in r)
                        for n, r in zip(dims, matrix))):
                raise ValueError(f"Invalid configuration {num}")
            seen.add(num)
            yield num, dims, list(zip(*matrix))


def cubic(dims, cols):
    # Multiply the column forms in the Chow ring. A key is the power
    # still missing in each row to reach the ambient top monomial.
    poly = {dims: 1}
    for col in sorted(cols, key=lambda c: sum(x > 0 for x in c)):
        nxt = defaultdict(int)
        for r, coeff in poly.items():
            for i, x in enumerate(col):
                if x and r[i]:
                    left = r[:i] + (r[i] - 1,) + r[i + 1:]
                    nxt[left] += coeff * x
        poly = nxt
    if not poly:
        raise ValueError("Empty Chow product")
    for r, coeff in poly.items():
        i, j, k = (i for i, power in enumerate(r) for _ in range(power))
        yield i, j, k, coeff


def supports(m, triples):
    # For each subset compute the vector v_j = D_I^2 J_j by adjoining
    # one row at a time. D_I^3 is the sum over I, D_I^2 w the full sum.
    rows = range(m)
    t = [[[0] * m for _ in rows] for _ in rows]
    for i, j, k, value in triples:
        for a, b, c in itertools.permutations((i, j, k)):
            t[a][b][c] = value

    def extend(prefix, start, vector):
        for i in range(start, m):
            current = prefix + (i,)
            v = [a + b for a, b in zip(vector, t[i][i])]
            for j in prefix:
                for k, x in enumerate(t[i][j]):
                    v[k] += 2 * x
            if any(v[j] for j in current):
                # All triple intersections are nonnegative. Every
                # superset of a positive-cube support has positive cube.
                continue
            if sum(v):
                yield current, tuple(j for j in rows if v[j] == 0), v
            yield from extend(current, i + 1, v)

    yield from extend((), 0, [0] * m)


def labels(indices):
    return " ".join(str(i + 1) for i in indices)


def certificates():
    files = {}

    def table(name, header):
        stream = files[name] = io.StringIO()
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header)
        return writer

    entries = table("by_entry.csv", ["Num", "Rows", "Nonempty subsets", "Qualifying supports",
                                      "Distinct zero sets", "Max size", "Size 1", "Size 2", "Size 3"])
    rows = table("supports.csv", ["Num", "I", "Z(I)", "Size", "D_I^2 w", "D_I^2 J_j in row order"])
    forms = table("cubic.csv", ["Num", "i", "j", "k", "J_i J_j J_k"])
    total = Counter()
    numbers = nonempty = distinct = subsets = 0
    for num, dims, cols in configurations():
        m = len(dims)
        triples = sorted(cubic(dims, cols))
        for i, j, k, value in triples:
            forms.writerow([num, i + 1, j + 1, k + 1, value])
        sizes, zeros = Counter(), set()
        for support, zero, v in supports(m, triples):
            if len(zero) > 3 or not set(support).issubset(zero):
                raise ValueError(f"Bound failed at {num}, I={labels(support)}, Z={labels(zero)}")
            sizes[len(zero)] += 1
            zeros.add(zero)
            rows.writerow([num, labels(support), labels(zero), len(zero), sum(v),
                           " ".join(map(str, v))])
        entries.writerow([num, m, 2**m - 1, sum(sizes.values()), len(zeros),
                          max(sizes, default=0), sizes[1], sizes[2], sizes[3]])
        numbers += 1
        nonempty += bool(zeros)
        distinct += len(zeros)
        subsets += 2**m - 1
        total.update(sizes)
    if ((numbers, nonempty, subsets, distinct) != (4874, 4821, 734360, 28603)
            or total != {1: 2649, 2: 26850, 3: 20720}):
        raise ValueError(f"Recomputed totals differ: {numbers}, {nonempty}, {subsets}, {distinct}, {total}")
    print(f"{numbers} entries, {subsets} nonempty subsets, {sum(total.values())} qualifying supports")
    print(f"{nonempty} entries with such supports, {distinct} distinct (Num, Z) pairs")
    print(f"Counts by size of Z: {sorted(total.items())}")
    return {name: stream.getvalue().encode("utf-8") for name, stream in files.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate the three CSV files")
    args = parser.parse_args()
    for name, content in certificates().items():
        path = DATA / name
        if args.write:
            path.write_bytes(content)
        elif path.read_bytes() != content:
            raise ValueError(f"Certificate mismatch in {name}")
        print(hashlib.sha256(content).hexdigest(), name)


if __name__ == "__main__":
    main()
