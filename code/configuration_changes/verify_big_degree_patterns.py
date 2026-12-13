#!/usr/bin/env python3
"""Derive the 5+7+1 degree patterns and intersections in Appendix C.8.

Python 3, standard library only.  No CICY-list data or precomputed tensor
is used.  All polynomials are sparse dictionaries with integer coefficients.
"""
from collections import defaultdict
from itertools import combinations_with_replacement, permutations, product
import json


def patterns(ns):
    m, count = len(ns), sum(ns) - 3
    caps = tuple(n + 1 for n in ns)
    excess = sum(caps) - 2 * count
    columns = sorted(v for v in product(*(range(c + 1) for c in caps))
                     if 2 <= sum(v) <= 2 + excess and
                     (sum(c > 0 for c in v) > 1 or
                      all(c == 0 or ns[i] > 3 for i, c in enumerate(v))))
    symmetries = [p for p in permutations(range(m))
                  if all(ns[i] == ns[p[i]] for i in range(m))]
    answers = set()

    def visit(start, remaining, selected, pure):
        left = count - len(selected)
        if not left:
            if not any(remaining):
                answers.add(min(tuple(sorted(tuple(v[i] for i in p)
                                             for v in selected)) for p in symmetries))
            return
        if sum(remaining) < 2 * left:
            return
        for index in range(start, len(columns)):
            v = columns[index]
            if any(a > b for a, b in zip(v, remaining)):
                continue
            next_pure = list(pure)
            if sum(c > 0 for c in v) == 1:
                i = next(i for i, c in enumerate(v) if c)
                next_pure[i] += 1
                if next_pure[i] > ns[i] - 3:
                    continue
            visit(index, tuple(b - a for a, b in zip(v, remaining)),
                  selected + [v], next_pure)

    visit(0, caps, [], [0] * m)
    return sorted(answers)


def invariants(ns, columns):
    m = len(ns)
    polynomial = {(0,) * m: 1}
    for v in columns:
        new = defaultdict(int)
        for exponents, coefficient in polynomial.items():
            for i, q in enumerate(v):
                if q and exponents[i] < ns[i]:
                    e = list(exponents)
                    e[i] += 1
                    new[tuple(e)] += coefficient * q
        polynomial = new

    def intersection(indices):
        target = list(ns)
        for i in indices:
            target[i] -= 1
        return polynomial.get(tuple(target), 0)

    cubic = {','.join(str(i + 1) for i in ijk): intersection(ijk)
             for ijk in combinations_with_replacement(range(m), 3)}
    c2 = []
    for k in range(m):
        twice = 0
        for i in range(m):
            twice += (sum(v[i] ** 2 for v in columns) - ns[i] - 1) * intersection((i, i, k))
            for j in range(i + 1, m):
                twice += 2 * sum(v[i] * v[j] for v in columns) * intersection((i, j, k))
        assert twice % 2 == 0
        c2.append(twice // 2)
    return cubic, c2


def run():
    ambients = [(4,), (5,), (6,), (7,), (3, 3), (3, 4),
                (3, 5), (4, 4), (3, 3, 3)]
    results = []
    rank_counts = defaultdict(int)
    for ns in ambients:
        seen_cubics = set()
        for cols in patterns(ns):
            cubic, c2 = invariants(ns, cols)
            assert all(cubic[','.join([str(i + 1)] * 3)] > 0 for i in range(len(ns)))
            invariant = tuple(cubic.values())
            assert invariant not in seen_cubics
            seen_cubics.add(invariant)
            rank_counts[len(ns)] += 1
            results.append({'ambient_dimensions': ns, 'columns': cols,
                            'cubic': cubic, 'c2_pairings': c2})
    assert dict(rank_counts) == {1: 5, 2: 7, 3: 1}
    return {'rank_counts': dict(rank_counts), 'patterns': results,
            'all_checks_passed': True}


if __name__ == '__main__':
    print(json.dumps(run(), indent=2))
