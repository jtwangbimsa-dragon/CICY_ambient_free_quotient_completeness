"""Reproduce the additional direct-class count in Section 5.1.3."""

import argparse
import json
from itertools import combinations_with_replacement, product
from pathlib import Path

from verify_big_degree_patterns import invariants


def has_candidate(indices, triples, c2, allowance):
    """Test K = J_i + L with L nonzero and chi(K) - chi(J_i) <= allowance."""
    row_numbers = range(len(indices))
    for anchor in row_numbers:
        for length in range(1, allowance // min(indices) + 1):
            for extra in combinations_with_replacement(row_numbers, length):
                if sum(indices[j] for j in extra) > allowance:
                    continue
                rows = (anchor,) + extra
                cube = sum(triples[tuple(sorted(term))] for term in product(rows, repeat=3))
                if cube <= 0:
                    continue
                chi, remainder = divmod(2 * cube + sum(c2[j] for j in rows), 12)
                if remainder:
                    raise ValueError("Nonintegral Riemann--Roch index")
                if chi - indices[anchor] <= allowance:
                    return True
    return False


def check(catalogue):
    direct = set()
    dimension_count = 0
    all_big = []
    tested = {s: 0 for s in (1, 2, 3)}
    additional = {s: [] for s in tested}
    with catalogue.open(encoding="utf-8") as stream:
        for line in stream:
            entry = json.loads(line)
            if entry["source"] != "Conf":
                continue
            number = entry["Num"]
            if number in direct:
                raise ValueError(f"Duplicate direct-class entry {number}")
            direct.add(number)
            matrix = entry["working_conf"]
            dimensions = tuple(sum(row) - 1 for row in matrix)
            assert list(dimensions) == entry["working_ambient_dimensions"]
            s = sum(n - 1 for n in dimensions)
            if s == 0 or s >= 4:
                dimension_count += 1
                continue

            # Ambient multiplication in the chosen matrix, including graph presentations.
            cubic, c2 = invariants(dimensions, tuple(zip(*matrix)))
            triples = {tuple(int(j) - 1 for j in key.split(",")): value
                       for key, value in cubic.items()}
            indices = tuple(n + 1 for n in dimensions)
            assert all(2 * triples[i, i, i] + c2[i] == 12 * chi
                       for i, chi in enumerate(indices))
            if all(triples[i, i, i] > 0 for i in range(len(indices))):
                all_big.append(number)
                continue
            tested[s] += 1
            if not has_candidate(indices, triples, c2, 6 - s):
                additional[s].append(number)

    assert len(direct) == 4874 and dimension_count == 3550 and all_big == [7890]
    assert tested == {1: 33, 2: 290, 3: 1000}
    assert {s: len(entries) for s, entries in additional.items()} == {1: 0, 2: 1, 3: 56}
    count = dimension_count + len(all_big) + sum(map(len, additional.values()))
    return {"tested_by_s": tested, "additional_entries_by_s": additional,
            "equivariant_deformation_count": count, "remaining": len(direct) - count}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("catalogue", type=Path, help="Published cicy_criteria_input_7820.jsonl")
    print(json.dumps(check(parser.parse_args().catalogue), indent=2))
