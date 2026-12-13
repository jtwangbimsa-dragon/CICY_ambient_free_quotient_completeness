#!/usr/bin/env python3
"""Optional plane-class enumeration for degree-two surface reconstruction.

Python 3, standard library only.  Run this file without arguments.
Coordinates are (a, c_1, ..., c_7) for a H + sum c_i E_i.
No input tables, Weyl-group package, or precomputed orbit are used.
"""
from itertools import combinations
import json


def dot(v, w):
    return v[0] * w[0] - sum(x * y for x, y in zip(v[1:], w[1:]))


def vec(a=0, exceptional=()):
    v = [a] + [0] * 7
    for i, coefficient in exceptional:
        v[i + 1] = coefficient
    return tuple(v)


def run():
    H = vec(1)
    N = (3,) + (-1,) * 7
    roots = {vec(exceptional=((i, 1), (j, -1)))
             for i in range(7) for j in range(7) if i != j}
    for a, count in ((1, 3), (2, 6)):
        for subset in combinations(range(7), count):
            r = vec(a, ((i, -1) for i in subset))
            roots.add(r)
            roots.add(tuple(-x for x in r))
    roots = sorted(roots)
    exceptional = {vec(exceptional=((i, 1),)) for i in range(7)}
    for a, count in ((1, 2), (2, 5)):
        for subset in combinations(range(7), count):
            exceptional.add(vec(a, ((i, -1) for i in subset)))
    exceptional.update(tuple([3] + [-2 if j == i else -1 for j in range(7)])
                       for i in range(7))
    assert len(roots) == 126 and len(exceptional) == 56
    assert all(dot(r, r) == -2 and dot(N, r) == 0 for r in roots)
    assert all(dot(e, e) == -1 and dot(N, e) == 1 for e in exceptional)

    simple = [vec(1, ((i, -1) for i in range(3)))]
    simple += [vec(exceptional=((i, 1), (i + 1, -1))) for i in range(6)]
    orbit, pending = {H}, [H]
    while pending:
        v = pending.pop()
        for r in simple:
            n = dot(v, r)
            w = tuple(x + n * y for x, y in zip(v, r))
            if w not in orbit:
                orbit.add(w)
                pending.append(w)
    assert len(orbit) == 576
    planes = sorted(orbit)
    assert all(dot(L, L) == 1 and dot(N, L) == 3 and
               all(dot(L, e) >= 0 for e in exceptional) for L in planes)

    positive = [sum(1 << j for j, L in enumerate(planes) if dot(L, r) > 0)
                for r in roots]
    later_orthogonal = [sum(1 << j for j in range(i + 1, len(roots))
                            if dot(r, roots[j]) == 0)
                        for i, r in enumerate(roots)]
    counts = [0] * 5
    minima = [len(planes)] * 5

    def visit(candidates, available, depth):
        while candidates:
            bit = candidates & -candidates
            candidates ^= bit
            i = bit.bit_length() - 1
            choices = available & positive[i]
            assert choices, ("No plane class", depth, i)
            counts[depth] += 1
            minima[depth] = min(minima[depth], choices.bit_count())
            if depth < 4:
                visit(candidates & later_orthogonal[i], choices, depth + 1)

    visit((1 << len(roots)) - 1, (1 << len(planes)) - 1, 1)
    assert counts[1:] == [126, 3780, 32760, 75600]
    assert minima[1:] == [192, 64, 22, 8]
    return {"roots": len(roots), "minus_one_classes": len(exceptional),
            "plane_classes": len(planes), "orthogonal_set_counts": counts[1:],
            "minimum_plane_choices": minima[1:], "all_checks_passed": True}


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
