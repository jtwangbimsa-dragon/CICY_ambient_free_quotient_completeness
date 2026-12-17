"""No SymPy. Eliminate the first coordinate, project the quadric by
fraction-free Schur complements, then use a second triple matcher."""

import itertools as it, math, json
from collections import defaultdict, Counter
from functools import lru_cache
from probe import inputs
import chow


def solve(Q):
    # Homogenized with the constant coordinate last. Seek (z,1) Q (z,1)' <= 0.
    if len(Q) == 1:
        if Q[0][0] <= 0:
            yield ()
        return
    a = Q[0][0]
    assert a > 0
    K = range(1, len(Q))
    R = [[a * Q[i][j] - Q[i][0] * Q[0][j] for j in K] for i in K]
    g = math.gcd(*(v for row in R for v in row)) or 1
    for y in solve([[v // g for v in row] for row in R]):
        z = y + (1,)
        b = sum(Q[0][i] * z[i - 1] for i in K)
        c = sum(z[i - 1] * z[j - 1] * Q[i][j] for i in K for j in K)
        D = b * b - a * c
        assert D >= 0
        r = math.isqrt(D)
        for v in range(-((b + r) // a), (r - b) // a + 1):
            yield (v,) + y


def independent_rows(C, t):
    T, c, e = chow.invariants(*C)
    n = len(c)
    I = range(n)
    A = [[-sum(T[i, j, k] for k in I) for j in I] for i in I]
    # c[0] x0 = t - sum c[j] xj, free z=(x1,...,xlast).
    basis = [[-c[i]] + [c[0] * (j == i) for j in range(1, n)] for i in range(1, n)] + [
        [t] + [0] * (n - 1)
    ]
    Q = [
        [sum(A[i][j] * u[i] * v[j] for i in I for j in I) for v in basis] for u in basis
    ]
    pool = set()
    for z in solve(Q):
        p, r = divmod(t - sum(a * b for a, b in zip(z, c[1:])), c[0])
        if r:
            continue
        x = (p,) + z
        L = [[sum(T[i, j, k] * x[i] for i in I) for k in I] for j in I]
        if min(map(min, L)) < 0:
            continue
        v = [sum(a * b for a, b in zip(row, x)) for row in L]
        d = sum(a * b for a, b in zip(v, x))
        if min(v) >= 0 and d >= 0:
            pool.add((x, d, int(any(v))))
    return pool


def second(C, data):
    T, c, e = chow.invariants(*C)
    orig = range(len(c))
    choices = defaultdict(list)
    for v, p in data.items():
        for x, d, b in p:
            choices[int(v), d, b].append(tuple(x))

    @lru_cache(maxsize=16000)
    def mix(a, b):
        return tuple(
            sum(
                T[i, j, k] * x * y
                for i, x in enumerate(a)
                if x
                for j, y in enumerate(b)
                if y
            )
            for k in orig
        )

    @lru_cache(maxsize=150000)
    def tr(a, b, c):
        return sum(s * t for s, t in zip(mix(a, b), c))

    def test(U, q):
        A = range(len(q))
        opts = {
            i: choices[q[i], U[i, i, i], int(sum(U[i, i, k] for k in A) > 0)] for i in A
        }
        if any(not o for o in opts.values()):
            return False
        priority = sorted(
            A, key=lambda i: (len(opts[i]), -sum(U[i, i, k] for k in A), -i)
        )

        @lru_cache(maxsize=None)
        def same(i, j):
            return all(U[i, k, m] == U[j, k, m] for k in A for m in A)

        order = []

        def visit(level):
            if level == len(A):
                return True
            i = priority[level]
            for x in opts[i]:
                if any(
                    (x == y and not same(i, j))
                    or min(mix(x, y)) < 0
                    or tr(x, x, y) != U[i, i, j]
                    or tr(y, y, x) != U[j, j, i]
                    for j, y in order
                ):
                    continue
                if any(
                    tr(x, y, z) != U[i, j, k]
                    for (j, y), (k, z) in it.combinations(order, 2)
                ):
                    continue
                order.append((i, x))
                if visit(level + 1):
                    return True
                order.pop()
            return False

        return visit(0)

    return test


def main():
    targets = defaultdict(dict)
    data = json.load(open("rows.json"))
    for num, C in inputs():
        T, c, e = chow.invariants(*C)
        for t in [24, 36, 48, 54]:
            p = independent_rows(C, t)
            assert {(tuple(x), d, b) for x, d, b in data[str(num)].get(str(t), [])} == p
        targets[e][num] = second(C, data[str(num)])
    print("Second enumeration matches in all 40 row tests.", flush=True)
    expected = {(r["id"], str(r["core"])) for r in map(json.loads, open("hits.jsonl"))}
    found = set()
    for line in open("filt.tmp"):
        old, s = line.split("|")
        n, *m = [tuple(map(int, w)) for w in s.split()]
        T, c, e = chow.invariants(n, m)
        for num, fn in targets[e].items():
            if fn(T, c):
                found.add((num, str(json.loads(json.dumps([n, m])))))
    assert found == expected and len(found) == 35
    print("Second matching agrees on all 35 matrices.")


if __name__ == "__main__":
    main()
