"""CICY direct class. Exact integer arithmetic, row labels starting at zero."""

from pathlib import Path
import csv, json, math
from itertools import combinations_with_replacement as triple, permutations, product, combinations
from collections import Counter, defaultdict

D = Path(__file__).resolve().parent
IN = D.parents[3] / "data/chosen_configurations"
OUT = D


def rows():
    with (IN / "01_direct_class_4874.csv").open() as f:
        for rec in csv.DictReader(f):
            n = tuple(json.loads(rec["Ambient dimensions"]))
            M = tuple(map(tuple, json.loads(rec["Chosen configuration matrix"])))
            assert tuple(sum(r) - 1 for r in M) == n and min(n) > 0
            assert all(len(r) == sum(n) - 3 for r in M)
            assert min(map(min, M)) >= 0 and min(map(sum, zip(*M))) >= 2
            yield int(rec["Num"]), n, M


def chow(n, M):
    """Multiply in the truncated Chow ring, then read off d, c2, e."""
    C = list(zip(*M))
    I = range(len(n))
    d = {(0,) * len(n): 1}
    for col in sorted(C, key=lambda c: sum(x != 0 for x in c)):
        terms = [(i, col[i]) for i in I if col[i]]
        t = defaultdict(int)
        for key, v in d.items():
            for i, x in terms:
                if key[i] < n[i]:
                    t[key[:i] + (key[i] + 1,) + key[i + 1 :]] += v * x
        d = t
    T = dict.fromkeys(product(I, repeat=3), 0)
    for key, v in d.items():
        ix = [i for i in I for z in range(n[i] - key[i])]
        assert len(ix) == 3
        for ijk in permutations(ix):
            T[ijk] = v
    c = [-(n[i] + 1) * T[i, i, i] for i in I]
    e3 = -sum(c)
    c = [-sum((n[j] + 1) * T[i, j, j] for j in I) for i in I]
    for q in C:
        l = [(i, q[i]) for i in I if q[i]]
        for i, v in l:
            for j, u in l:
                for k in I:
                    c[k] += v * u * T[i, j, k]
                e3 -= v * u * sum(a * T[i, j, k] for k, a in l)
    assert all(v > 0 and v % 2 == 0 for v in c) and e3 < 0 and e3 % 6 == 0
    c = tuple(v // 2 for v in c)
    assert all(2 * T[i, i, i] + c[i] == 12 * (n[i] + 1) for i in I)
    return T, c, -e3 // 6


def group(tags):
    b = defaultdict(list)
    for i, t in enumerate(tags):
        b[t].append(i)
    return tuple(map(tuple, b.values()))


def labels(T, c):
    I = range(len(c))
    return tuple((c[i], sum(T[i, j, k] for j, k in product(I, repeat=2))) for i in I)


def autos(T, c, tags):
    I = range(len(c))
    blocks = group([(tags[i], T[i, i, i], sum(T[i, i, j] for j in I)) for i in I])
    checks = list(triple(I, 3))
    for img in product(*(permutations(b) for b in blocks)):
        s = [None] * len(c)
        for a, b in zip(blocks, img):
            for i, j in zip(a, b):
                s[i] = j
        if all(T[i, j, k] == T[s[i], s[j], s[k]] for i, j, k in checks):
            yield tuple(s)


def cycles(s):
    left = set(s)
    out = []
    while left:
        j = min(left)
        a = []
        while j in left:
            a.append(j)
            left.remove(j)
            j = s[j]
        assert j == a[0]
        out.append(tuple(sorted(a)))
    return tuple(out)


def supports(blocks, T, c):
    def form(x, y, z):
        return sum(T[t] for t in product(x, y, z))

    def chi(x):
        v = 2 * form(x, x, x) + sum(c[i] for i in x)
        assert v % 12 == 0
        return v // 12

    pair = [tuple(sorted(x + y)) for x, y in combinations(blocks, 2)]
    return (
        [(a, chi(a)) for a in list(blocks) + pair],
        math.gcd(*(sum(c[i] for i in x) for x in blocks)),
        math.gcd(*(form(x, y, z) for x, y, z in triple(blocks, 3))),
    )


def factors(m):
    k = 2
    while k <= m:
        if m % k == 0:
            yield k
            while m % k == 0:
                m //= k
        k += 1


def compose(p, q):
    return tuple(p[i] for i in q)


def power(p, k):
    v = tuple(range(len(p)))
    for _ in range(k):
        v = compose(p, v)
    return v
