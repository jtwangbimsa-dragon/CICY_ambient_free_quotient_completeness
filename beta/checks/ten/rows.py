"""Exact lattice rows via a unimodular basis and a rational LDL decomposition."""

import math, sympy as sp
from probe import inputs, chow
import json


def ellipsoid(T, c):
    import sympy as sp

    m = len(c)
    # Unimodular column Euclidean algorithm, independent of Smith/SymPy.
    U = sp.eye(m)
    a = list(c)
    for j in range(1, m):
        while a[j]:
            q = a[0] // a[j]
            U[:, 0], U[:, j] = U[:, j], U[:, 0] - q * U[:, j]
            a[0], a[j] = a[j], a[0] - q * a[j]
    assert abs(U.det()) == 1 and abs(a[0]) == math.gcd(*c) > 0
    assert sp.Matrix([c]) * U == sp.Matrix([a]) and not any(a[1:])
    return U[:, 1:], sp.Matrix(m, m, lambda i, j: sum(T[i][j]))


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


def candidates(M, c):
    m = len(c)
    I = range(m)
    T = [[[M[i, j, k] for k in I] for j in I] for i in I]
    ker, form = ellipsoid(T, c)
    P = -ker.T * form * ker
    Pi = P.inv()
    kerT = [[(j, int(v)) for j, v in enumerate(row) if v] for row in ker.tolist()]
    out = {}
    for t in [24, 36, 48, 54]:
        if t % math.gcd(*c):
            continue
        if t in c:
            u = [int(j == c.index(t)) for j in I]
        elif t == 48:
            u = [2 * int(j == c.index(24)) for j in I]
        else:
            raise Exception
        v = ker.T * form * sp.Matrix(u)
        h = Pi * v
        r = (sp.Matrix([u]) * form * sp.Matrix(u))[0] + (v.T * h)[0]
        assert min(P.LDLdecomposition(hermitian=False)[1].diagonal()) > 0
        pool = []
        N = 0
        for z in pts(P, h, r):
            N += 1
            a = tuple(
                u[i] + sum(f * z[j] for j, f in vec) for i, vec in enumerate(kerT)
            )
            b = [(j, w) for j, w in enumerate(a) if w]
            sq = [sum(w * y * T[j][l][k] for j, w in b for l, y in b) for k in I]
            cube = sum(sq[j] * w for j, w in b)
            if min(sq) < 0 or cube < 0:
                continue
            if any(
                sum(w * T[j][k][l] for j, w in b) < 0 for k in I for l in range(k, m)
            ):
                continue
            assert t == sum(w * c[j] for j, w in b)
            pool.append((a, cube, int(any(sq))))
        out[t] = sorted(pool)
        print(t, N, len(pool), end="  ", flush=True)
    return out


if __name__ == "__main__":
    res = {}
    for num, C in inputs():
        print(num, end=": ")
        M, c, E = chow.invariants(*C)
        res[num] = candidates(M, c)
        print()
        with open("rows.json", "w") as file:
            json.dump(res, file)
