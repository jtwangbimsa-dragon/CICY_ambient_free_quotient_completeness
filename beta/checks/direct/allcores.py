"""Generate connected reduced CY threefold matrices up to P1 diagonals.
Suppress degree-two vertices in the bipartite incidence multigraph (parallel
edges count). Nontrivial vertices have total excess six. Unlabelled multigraphs
are generated before assigning vertex colours and edge lengths.
"""

import itertools as it
from collections import Counter, defaultdict
from functools import lru_cache
import json, sys


def partition(n, lo=1):
    if n == 0:
        yield ()
    for i in range(lo, n + 1):
        for tail in partition(n - i, i):
            yield (i,) + tail


def graphs(deg):
    n = len(deg)

    def visit(left, edges):
        i = next((i for i, x in enumerate(left) if x), n)
        if i == n:
            S = {0}
            for _ in range(n):
                for a, b in edges:
                    if a in S or b in S:
                        S.update((a, b))
            if len(S) == n:
                yield tuple(edges)
            return
        j0 = edges[-1][1] if edges and edges[-1][0] == i else i
        left[i] -= 1
        for j in range(j0, n):
            if left[j]:
                left[j] -= 1
                yield from visit(left, edges + [(i, j)])
                left[j] += 1
        left[i] += 1

    yield from visit(list(deg), [])


def uncoloured(deg):
    n = len(deg)
    seen = set()
    perms = [
        p
        for p in it.permutations(range(n))
        if all(deg[i] == deg[j] for i, j in enumerate(p))
    ]
    for edges in graphs(deg):
        if edges in seen:
            continue
        aut = []
        for p in perms:
            T = tuple(sorted((min(p[i], p[j]), max(p[i], p[j])) for i, j in edges))
            seen.add(T)
            if T == edges:
                aut.append(p)
        yield edges, aut


def coloured(n, edges, aut):
    for kind in it.product((0, 1), repeat=n):  # 1=row
        if any(tuple(kind[i] for i in p) < kind for p in aut):
            continue
        E = tuple(sorted(set(edges)))
        perms = {
            tuple(E.index((min(p[i], p[j]), max(p[i], p[j]))) for i, j in E)
            for p in aut
            if all(kind[p[i]] == kind[i] for i in range(n))
        }
        maximum = [edges.count((i, j)) if (kind[i] or kind[j]) else 0 for i, j in E]
        for long in it.product(*(range(k + 1) for k in maximum)):
            if any(tuple(long[i] for i in p) < long for p in perms):
                continue
            yield kind, [
                (*e, t < b) for e, b in zip(E, long) for t in range(edges.count(e))
            ]


def expand(deg, kind, edges):
    rs = [i for i, t in enumerate(kind) if t]
    cs = [i for i, t in enumerate(kind) if not t]
    d = [deg[i] - 1 for i in rs]
    mult = []

    def row():
        k = len(d)
        d.append(1)
        return k

    nc = len(cs)
    for a, b, long in edges:
        if kind[a] < kind[b]:
            a, b = b, a
        if not kind[a]:
            k = row()
            mult.extend([(k, cs.index(a)), (k, cs.index(b))])
        elif kind[b]:
            mult.append((rs.index(a), nc))
            if long:
                k = row()
                mult.extend([(k, nc), (k, nc + 1)])
                nc += 1
            mult.append((rs.index(b), nc))
            nc += 1
        else:
            r = rs.index(a)
            if long:
                k = row()
                mult.extend([(r, nc), (k, nc)])
                r = k
                nc += 1
            mult.append((r, cs.index(b)))
    cols = [[0] * len(d) for _ in range(nc)]
    for i, j in mult:
        cols[j][i] += 1
    return tuple(d), tuple(sorted(map(tuple, cols)))


def generate():
    for part in partition(6):
        deg = tuple(2 + i for i in part)
        for edges, aut in uncoloured(deg):
            for kind, col in coloured(len(deg), edges, aut):
                yield expand(deg, kind, col)
