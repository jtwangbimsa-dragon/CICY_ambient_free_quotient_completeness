"""A necessary test using only common very general nefness and transport."""

from probe import *
from functools import lru_cache
from collections import defaultdict
import math
import sys


def rowinfo(C):
    T, c, E = chow.invariants(*C)
    h = len(c)
    M = range(h)
    tags = [(c[i], T[i, i, i], int(any(T[i, i, k] for k in M))) for i in M]
    return T, c, E, tags


class Embedding:
    def __init__(self, C, pools):
        self.T, c, self.euler, _ = rowinfo(C)
        self.h = len(c)
        self.g = math.gcd(*c)
        self.lookup = defaultdict(list)
        self.all = []
        for t, rows in pools.items():
            for a, cube, sq in rows:
                self.lookup[int(t), cube, sq].append(len(self.all))
                self.all.append(a)
        self.sp = [[(i, x) for i, x in enumerate(a) if x] for a in self.all]
        self.margins = [
            [
                tuple(
                    sum(x * y * self.T[i, j, k] for i, x in a for j, y in b)
                    for k in range(self.h)
                )
                for b in self.sp
            ]
            for a in self.sp
        ]
        self.pair = defaultdict(list)
        self.options = defaultdict(int)
        for tag, pool in self.lookup.items():
            self.options[tag] = sum(1 << a for a in pool)

        @lru_cache(maxsize=100000)
        def tri(a, b, c):
            return sum(x * self.margins[a][b][i] for i, x in self.sp[c])

        self.tri = tri

        @lru_cache(maxsize=20000)
        def allowed(a, b, q):
            return sum(1 << c for c in range(len(self.all)) if tri(a, b, c) == q)

        self.allowed = allowed
        for a in range(len(self.all)):
            for b in range(len(self.all)):
                if min(self.margins[a][b]) < 0:
                    continue
                self.pair[a, tri(a, a, b), tri(a, b, b)].append(b)
        self.pair = {k: sum(1 << a for a in v) for k, v in self.pair.items()}

    def check(self, C, info):
        T, c, E, tags = info
        J = range(len(c))
        dom = {i: self.options[tags[i]] for i in J}
        if not all(dom.values()):
            return
        # Two equal classes must have identical matrix slices in the cubic.
        # We use this implication only to forbid an equal choice.
        equiv = {}
        for i in J:
            for j in J:
                if i < j:
                    equiv[i, j] = all(
                        T[i, i, k] + T[j, j, k] == 2 * T[i, j, k] for k in J
                    ) and all(T[i, k, l] == T[j, k, l] for k in J for l in J)

        def search(B, F):
            if not F:
                return [self.all[B[i]] for i in J]
            i = min(F, key=lambda j: F[j].bit_count())
            choices = F[i]
            while choices:
                b = choices & -choices
                choices -= b
                a = b.bit_length() - 1
                new = {}
                for j, can in F.items():
                    if i == j:
                        continue
                    y = can & self.pair.get((a, T[i, i, j], T[i, j, j]), 0)
                    if not equiv[min(i, j), max(i, j)]:
                        y &= ~b
                    if y:
                        for k, d in B.items():
                            y &= self.allowed(a, d, T[i, k, j])
                            if not y:
                                break
                    if not y:
                        break
                    new[j] = y
                else:
                    ans = search(B | {i: a}, new)
                    if ans is not None:
                        return ans

        return search({}, dom)


def decode(s):
    d, *cc = s.split()
    return tuple(map(int, d)), tuple(tuple(map(int, x)) for x in cc)


def main():
    rows = json.load(open("rows.json"))
    tests = defaultdict(dict)
    for n, C in inputs():
        t = Embedding(C, rows[str(n)])
        tests[t.euler][n] = t
    stats = Counter()
    tested = Counter()
    with open("hits.jsonl", "w") as out:
        for index, line in enumerate(open("filt.tmp")):
            bef, sp = line.split("|")
            E, *c = map(int, bef.split())
            C = decode(sp)
            info = rowinfo(C)
            assert (tuple(c), E) == info[1:3]
            for n, t in tests[E].items():
                tested[n] += 1
                if any(v % t.g for v in c):
                    continue
                assert set(c) <= set(map(int, rows[str(n)]))
                y = t.check(C, info)
                if y:
                    stats[n] += 1
                    print(json.dumps(dict(id=n, core=C, rows=y)), file=out)

    print("tested", tested, "hits", stats)


if __name__ == "__main__":
    main()
