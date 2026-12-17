"""Matrix canonicalization only. Extracted from the ten-case scripts."""

from collections import defaultdict
from functools import lru_cache


def pack(ns, columns):
    return tuple(ns), tuple(sorted(tuple(c) for c in columns))


def relabel(values):
    ranks = {k: i for i, k in enumerate(sorted(set(values)))}
    return tuple(ranks[k] for k in values)


@lru_cache(maxsize=4096)
def canonical(C):
    """Exact row/column isomorphism by color refinement and individualization."""
    ns, cols = C
    rows = tuple(zip(*cols))
    re = [tuple((j, v) for j, v in enumerate(row) if v) for row in rows]
    ce = [tuple((i, v) for i, v in enumerate(col) if v) for col in cols]
    r0 = relabel([(n, tuple(sorted(v for _, v in row))) for n, row in zip(ns, re)])
    c0 = relabel([tuple(sorted(v for _, v in col)) for col in ce])

    def visit(r, c):
        while len(set(r)) < len(r):
            s = relabel(
                [(x, tuple(sorted((v, c[j]) for j, v in row))) for x, row in zip(r, re)]
            )
            t = relabel(
                [(x, tuple(sorted((v, s[i]) for i, v in col))) for x, col in zip(c, ce)]
            )
            if s == r and t == c:
                break
            r, c = s, t
        blocks = defaultdict(list)
        for i, k in enumerate(r):
            blocks[k].append(i)
        split = [v for v in blocks.values() if len({rows[i] for i in v}) > 1]
        if not split:
            p = sorted(range(len(r)), key=r.__getitem__)
            return tuple(ns[i] for i in p), tuple(
                sorted(tuple(q[i] for i in p) for q in cols)
            )
        block = min(split, key=lambda v: (len(v), r[v[0]]))
        representatives = {rows[i]: i for i in block}
        return min(
            visit(relabel([(k, int(i == a)) for i, k in enumerate(r)]), c)
            for a in representatives.values()
        )

    return visit(r0, c0)
