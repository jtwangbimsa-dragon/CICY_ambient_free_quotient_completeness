"""Exact, one-step, ordinary product-projective CICY configuration rewrites."""

from collections import Counter, defaultdict
from functools import lru_cache
import itertools as it

from rules import rules, graph_rule


def partitions(p, N):
    nonzero = sorted(q for q in it.product(*(range(x + 1) for x in p)) if any(q))

    def visit(rem, n, start, acc):
        if n == 0:
            if not any(rem):
                yield acc
            return
        if sum(rem) < n:
            return
        for j in range(start, len(nonzero)):
            q = nonzero[j]
            if all(x <= y for x, y in zip(q, rem)):
                yield from visit(
                    tuple(y - x for x, y in zip(q, rem)), n - 1, j, acc + (q,)
                )

    yield from visit(tuple(p), N, 0, ())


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


def is_cy(C):
    ns, cols = C
    return (
        sum(ns) - len(cols) == 3
        and all(n > 0 for n in ns)
        and all(sum(q) > 0 for q in cols)
        and all(sum(row) == n + 1 for row, n in zip(zip(*cols), ns))
    )


def pure_signature(ns, q):
    return tuple(sorted((d, v) for d, v in zip(ns, q) if v))


def tag(form):
    if form == "0":
        return "", 0
    return form[-1], int(form[:-1] or 1)


@lru_cache(maxsize=256)
def side_specs(side):
    signatures = tuple(pure_signature(side.dims, q) for q in side.columns)
    row_needs = tuple(
        Counter((s, q[i]) for s, q in zip(signatures, side.columns) if q[i])
        for i in range(len(side.dims))
    )
    return signatures, row_needs, tuple(tag(t) for t in side.external)


class Matrix:
    def __init__(self, C):
        self.C = C
        self.ns, self.cols = C
        self.rows = tuple(zip(*self.cols))
        self.by_col = defaultdict(list)
        for j, q in enumerate(self.cols):
            self.by_col[q].append(j)
        self.signatures = tuple(pure_signature(self.ns, q) for q in self.cols)
        self.row_features = tuple(
            Counter((sig, x) for sig, x in zip(self.signatures, row) if x)
            for row in self.rows
        )
        self.col_features = Counter(self.signatures)
        self.dimensions = Counter(self.ns)

    def matches(self, side):
        if not Counter(side.dims) <= self.dimensions:
            return
        signs, need, tags = side_specs(side)
        if not Counter(signs) <= self.col_features:
            return
        choices = [
            [i for i, n in enumerate(self.ns) if n == d and v <= self.row_features[i]]
            for d, v in zip(side.dims, need)
        ]
        if not all(choices):
            return
        for idx in it.product(*choices):
            if len(set(idx)) != len(idx):
                continue
            consumed = Counter()
            for q in side.columns:
                full = [0] * len(self.ns)
                for i, x in zip(idx, q):
                    full[i] = x
                col = tuple(full)
                consumed[col] += 1
                if consumed[col] > len(self.by_col.get(col, ())):
                    break
            else:
                internal = {j for q, k in consumed.items() for j in self.by_col[q][:k]}
                other = [j for j in range(len(self.cols)) if j not in internal]
                values = {}
                for i, (name, k) in zip(idx, tags):
                    degrees = tuple(self.rows[i][j] for j in other)
                    if not k:
                        if any(degrees):
                            break
                    else:
                        if any(x % k for x in degrees):
                            break
                        vector = tuple(x // k for x in degrees)
                        if name in values and vector != values[name]:
                            break
                        values[name] = vector
                else:
                    yield idx, other, values

    def rewrite(self, idx, external, dest, values):
        outside = [i for i in range(len(self.ns)) if i not in idx]
        newcols = [(0,) * len(outside) + q for q in dest.columns]
        for k, j in enumerate(external):
            tail = tuple(
                w * values[letter][k] if w else 0 for letter, w in side_specs(dest)[2]
            )
            newcols.append(tuple(self.cols[j][i] for i in outside) + tail)
        return pack(tuple(self.ns[i] for i in outside) + dest.dims, newcols)


def diagonal(M):
    ns, cols = M.C
    for i, row in enumerate(M.rows):
        if ns[i] != 1:
            continue
        a, b = [j for j, x in enumerate(row) for _ in range(x)]
        outside = [j for j in range(len(ns)) if j != i]
        newcols = [
            tuple(q[h] for h in outside) + (int(j == a), int(j == b))
            for j, q in enumerate(cols)
        ]
        yield "1.39 gamma expand", pack(
            tuple(ns[h] for h in outside) + (1, 1),
            newcols + [(0,) * len(outside) + (1, 1)],
        )
    for j, c in enumerate(cols):
        ix = [i for i, x in enumerate(c) if x]
        if len(ix) != 2 or any(ns[i] != 1 or c[i] != 1 for i in ix):
            continue
        outside = [i for i in range(len(ns)) if i not in ix]
        yield "1.39 gamma compress", pack(
            tuple(ns[i] for i in outside) + (1,),
            [
                tuple(q[i] for i in outside) + (sum(q[i] for i in ix),)
                for h, q in enumerate(cols)
                if h != j
            ],
        )


def nodes_positive(ns, unchanged, parts):
    """Hall test for positive degree of e2^2-e1 e3: every part can occur twice.
    Process all compulsory columns first. Each augmentation keeps earlier
    assignments. With the mandatory columns matched, four more are required.
    """
    slots = []
    for i, n in enumerate(ns):
        slots.extend([i] * n)
    neighbors = [tuple(k for k, i in enumerate(slots) if q[i]) for q in unchanged]
    extra = [tuple(k for k, i in enumerate(slots) if q[i]) for q in parts]
    neighbors.extend(sorted(extra + extra, key=len))
    owner = [-1] * len(slots)

    def augment(j, seen):
        for k in neighbors[j]:
            if k in seen:
                continue
            seen.add(k)
            if owner[k] == -1 or augment(owner[k], seen):
                owner[k] = j
                return True
        return False

    filled = 0
    for j in range(len(neighbors)):
        if augment(j, set()):
            filled += 1
            if filled == len(slots):
                return True
        elif j < len(unchanged):
            raise ValueError("Zero unchanged Chow product")
    return False


@lru_cache(maxsize=2048)
def all_parts(p):
    return tuple(parts for k in range(2, sum(p) + 1) for parts in partitions(p, k))


def standard(M, stats):
    ns, cols = M.C
    for q, positions in M.by_col.items():
        j = positions[0]
        unchanged = cols[:j] + cols[j + 1 :]
        for parts in all_parts(q):
            stats["split partitions"] += 1
            if nodes_positive(ns, unchanged, parts):
                continue
            stats["zero splits"] += 1
            yield "I alpha split", pack(
                ns + (len(parts) - 1,),
                [c + (0,) for c in unchanged] + [c + (1,) for c in parts],
            )
    for i, row in enumerate(M.rows):
        if max(row) != 1:
            continue
        base = ns[:i] + ns[i + 1 :]
        parts = []
        unchanged = []
        for q in cols:
            (parts if q[i] else unchanged).append(q[:i] + q[i + 1 :])
        assert all(any(q) for q in parts)
        stats["contraction rows"] += 1
        if nodes_positive(base, unchanged, parts):
            continue
        stats["zero contractions"] += 1
        yield "I alpha contract", pack(base, unchanged + [tuple(map(sum, zip(*parts)))])


def generate(C, stats, include_splits=True):
    M = Matrix(C)
    if include_splits:
        yield from standard(M, stats)
    yield from diagonal(M)
    for rule in it.chain(
        rules, (graph_rule(n) for n in set(M.ns) | {n - 1 for n in M.ns if n > 1})
    ):
        for orient, source, dest in [
            (" L>R", rule.left, rule.right),
            (" R>L", rule.right, rule.left),
        ]:
            label = rule.name + orient
            for ix, external, values in M.matches(source):
                if rule.status == "block only, no application rule":
                    stats["structural " + label] += 1
                    continue
                target = M.rewrite(ix, external, dest, values)
                if not is_cy(target):
                    stats["invalid " + label] += 1
                    continue
                yield label, target
