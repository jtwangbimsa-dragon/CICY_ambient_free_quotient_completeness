"""Exact ambient-intersection arithmetic. Matrices in the program are lists of columns."""

from collections import defaultdict
from itertools import combinations, permutations, product


def coefficient(d, columns):
    """Coefficient of x**d of the product of the linear forms, retaining residual powers."""
    p = {d: 1}
    for col in sorted(columns, key=lambda col: sum(x != 0 for x in col)):
        q = defaultdict(int)
        for j, weight in enumerate(col):
            if weight:
                for rem, value in p.items():
                    if rem[j]:
                        q[rem[:j] + (rem[j] - 1,) + rem[j + 1 :]] += weight * value
        p = q
    return p


def check(d, columns):
    assert len(columns) == sum(d) - 3 and min(d) >= 1
    assert all(
        len(col) == len(d) and min(col) >= 0 and sum(col) >= 2 for col in columns
    )
    assert tuple(sum(row) for row in zip(*columns)) == tuple(n + 1 for n in d)


def degree(d, columns):
    assert d[0] >= 3
    return sum(coefficient((d[0] - 3,) + d[1:], columns).values())


def invariants(d, columns):
    check(d, columns)
    cubic = defaultdict(int)
    for powers, value in coefficient(d, columns).items():
        triple = tuple(i for i, x in enumerate(powers) for _ in range(x))
        assert len(triple) == 3
        for ijk in set(permutations(triple)):
            cubic[ijk] = value
    # 2c2=sum q^2-sum (n_i+1)J_i^2, collecting pairs of degree units.
    c2 = [0] * len(d)
    three_euler = sum((n + 1) * cubic[i, i, i] for i, n in enumerate(d))
    for col in columns:
        units = tuple(i for i, x in enumerate(col) for _ in range(x))
        for i, j in combinations(units, 2):
            for k in range(len(d)):
                c2[k] += cubic[i, j, k]
        three_euler -= sum(cubic[ijk] for ijk in product(units, repeat=3))
    assert three_euler % 3 == 0
    return cubic, tuple(c2), three_euler // 3
