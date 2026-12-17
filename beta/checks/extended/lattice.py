"""Unimodular coordinates and exact enumeration in ellipsoids by completing squares."""

import math, itertools, sympy as sp
import chow


def pts(P, h, r):
    m = P.rows
    L, D = P.LDLdecomposition(hermitian=False)
    assert P == L * D * L.T
    coef = []
    w = []
    for i in range(m):
        a = list(L[:, i]) + [-(L.T * h)[i]]
        s = math.lcm(*(int(u.q) for u in a))
        coef.append([int(v * s) for v in a])
        w.append(D[i, i] / s**2)
    den = math.lcm(int(r.q), *(int(u.q) for u in w))
    energy = int(den * r)
    w = [int(den * t) for t in w]
    assert min(w) > 0
    z = [0] * m

    def visit(i, k):
        if i < 0:
            yield tuple(z)
            return
        row = coef[i]
        step = row[i]
        shift = row[-1] + sum(row[j] * z[j] for j in range(i + 1, m))
        a = math.isqrt(k // w[i])
        for x in range(-((a + shift) // step), 1 + (a - shift) // step):
            z[i] = x
            yield from visit(i - 1, k - w[i] * (x * step + shift) ** 2)

    yield from visit(m - 1, energy)


def prep(d, Q):
    T, c, E = chow.invariants(d, Q)
    r = len(c)
    U = sp.eye(r)
    a = list(c)
    for i in range(1, r):
        while a[i]:
            q = a[0] // a[i]
            x = U[:, 0] - q * U[:, i]
            U[:, 0] = U[:, i]
            U[:, i] = x
            a[i], a[0] = a[0] % a[i], a[i]
    assert (
        a == [math.gcd(*c)] + [0] * (r - 1)
        and abs(U.det()) == 1
        and sp.Matrix([c]) * U == sp.Matrix([a])
    )
    H = sp.Matrix(r, r, lambda i, j: sum(T[int(i), int(j), l] for l in range(r)))
    K = U[:, 1:]
    P = -K.T * H * K
    L, D = P.LDLdecomposition(hermitian=False)
    assert P == L * D * L.T and min(D.diagonal()) > 0
    uh = K.T * H * U[:, 0]
    h = P.inv() * uh
    R = (U[:, 0].T * H * U[:, 0])[0] + (uh.T * h)[0]
    J = list(range(r))
    JK = list(itertools.combinations_with_replacement(J, 2))
    tv = [[[T[i, j, k] for k in J] for j in J] for i in J]
    t2 = [[tv[i][j][k] for j, k in JK] for i in J]
    nz = [[(j, int(d)) for j, d in enumerate(y) if d] for y in U.tolist()]
    return T, c, E, U, a[0], P, h, R, JK, nz, t2


def collect(d, Q, ts):
    T, c, E, U, g, P, h, R, JK, nz, t2 = prep(d, Q)
    r = len(c)
    J = range(r)
    ind = [[JK.index((min(j, k), max(j, k))) for k in J] for j in J]
    result = {}
    for t in ts:
        assert t % g == 0
        if t == 0:
            continue
        k = t // g
        pool = []
        for y in pts(P, h * k, R * k * k):
            z = (k,) + y
            v = tuple(sum(w * z[j] for j, w in vs) for vs in nz)
            assert sum(x * b for x, b in zip(v, c)) == t
            a = [(i, x) for i, x in enumerate(v) if x]
            ij = []
            for j in range(len(JK)):
                val = sum(x * t2[i][j] for i, x in a)
                if val < 0:
                    break
                ij.append(val)
            else:
                sq = tuple(sum(x * ij[y[i]] for i, x in a) for y in ind)
                if min(sq) < 0:
                    continue
                cube = sum(x * sq[i] for i, x in a)
                if cube < 0:
                    continue
                pool.append([v, cube, int(any(sq))])
        result[t] = pool
    assert all(any(row[0] == tuple(int(j == i) for j in J) for row in result[c[i]]) for i in J)
    return result
