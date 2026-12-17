"""Compare the intrinsic sieve to a separate calculation of concrete changes."""

from probe import *
import re, csv
from itertools import combinations_with_replacement
from collections import defaultdict, Counter


def iso(T):
    return canonical(pack(T[0], T[1]))


def simplify(s):
    for key in [
        "alpha",
        "beta",
        "gamma",
        "delta",
        "epsilon",
        "zeta",
        "eta",
        "theta",
        "iota",
        "kappa",
    ]:
        if key in s.split("(")[0].split() or any(
            t == key for t in re.findall(r"[a-z]+", s)
        ):
            return key
    return s


def deletions(C):
    dims, cols = C
    for j, n in enumerate(dims):
        if max(q[j] for q in cols) > 1:
            continue
        cut = lambda x: tuple(x[:j]) + tuple(x[j + 1 :])
        d = cut(dims)
        Q = [cut(c) for c in cols if not c[j]]
        parts = [cut(c) for c in cols if c[j]]
        merged = tuple(map(sum, zip(*parts)))
        V = pack(d, Q + [merged])
        if chow.invariants(*V)[-1] != chow.invariants(*C)[-1]:
            continue
        S = [k for k, x in enumerate(merged) if x]
        assert n == 2 and all(sum(q) == 1 for q in parts)
        assert len(S) == 3 and all(merged[k] == d[k] == 1 for k in S)
        ords = [k for k in range(len(d)) if k not in S]
        degs = tuple(d[k] for k in ords)
        ext = [tuple(c[k] for k in ords) for c in Q]
        assert sum(degs) == len(ext) + 1
        vol = sum(chow.coefficient(degs, ext).values())
        assert vol > 0
        yield j, V, vol


def star(C):
    v = next(j for j, r in enumerate(zip(*C[1])) if max(r) == 3 and C[0][j] == 2)
    assert list(zip(*C[1]))[v].count(3) == 1
    R = lambda x: x[:v] + x[v + 1 :]
    d = R(C[0])
    res = [R(c) for c in C[1] if not c[v]]
    (k,) = [R(c) for c in C[1] if c[v]]
    assert sum(d) - len(res) == 2
    assert k == tuple(a + 1 - sum(q[i] for q in res) for i, a in enumerate(d))
    assert sum(chow.coefficient(d, res + [k, k]).values()) == 6
    return v + 1


def row_match(C, X, target):
    T, c, e = chow.invariants(*C)
    U, b, et = chow.invariants(*target)
    assert et == e
    assert b == tuple(sum(i * j for i, j in zip(v, c)) for v in X)
    sp = [[(i, z) for i, z in enumerate(a) if z] for a in X]
    for i, j, k in combinations_with_replacement(range(len(X)), 3):
        assert U[i, j, k] == sum(
            u * v * w * T[l, m, n] for l, u in sp[i] for m, v in sp[j] for n, w in sp[k]
        )


def walk(num, C):
    states = {iso(C): 0}
    todo = [C]
    edges = set()
    for i, T in enumerate(todo):
        for rule, V in generate(T, Counter()):
            V = compress(V)
            z = iso(V)
            assert chow.invariants(*V)[-1] == chow.invariants(*C)[-1]
            tag = simplify(rule)
            assert tag in {
                "alpha",
                "beta",
                "gamma",
                "delta",
                "epsilon",
                "zeta",
                "eta",
                "theta",
                "iota",
                "kappa",
            }, rule
            if tag == "kappa" and "R>L" in rule:
                continue
            if z not in states:
                states[z] = len(todo)
                todo.append(V)
            edges.add((i, states[z], tag, rule))
    return states, todo, edges


def check():
    hits = defaultdict(dict)
    for obj in map(json.loads, open("hits.jsonl")):
        n = obj["id"]
        z = iso(obj["core"])
        assert z not in hits[n]
        hits[n][z] = obj
    assert set(hits) == set(dict(inputs()))
    assert len(set().union(*(set(m) for m in hits.values()))) == 35
    with open("classes.csv", "w", newline="") as fm, open(
        "changes.csv", "w", newline=""
    ) as fe, open("summary.csv", "w", newline="") as fs:
        m = csv.writer(fm)
        e = csv.writer(fe)
        s = csv.writer(fs)
        m.writerow(
            [
                "Num",
                "state",
                "ambient dimensions",
                "rows",
                "short form",
                "P2 with cubic (1-based)",
            ]
        )
        e.writerow(["Num", "from", "to", "change", "detail"])
        s.writerow(
            [
                "Num",
                "h11",
                "Euler",
                "initial contractions (1-based)",
                "states",
                "move labels",
                "non-diagonal changes",
            ]
        )
        for num, C in inputs():
            st, mat, edges = walk(num, C)
            print(
                num,
                len(hits[num]),
                len(mat),
                len(st.keys() - hits[num].keys()),
                len(hits[num].keys() - st.keys()),
            )
            assert st.keys() == hits[num].keys()
            assert len(st) == (
                13 if num == 7800 else 3 if num in [242, 1306, 2104, 3620] else 2
            )
            assert {tag for _, _, tag, _ in edges} == (
                {"alpha", "beta", "gamma", "delta", "epsilon", "zeta", "eta", "kappa"}
                if num == 7800
                else {"alpha", "gamma"}
            )
            assert (
                all((i == j or tag == "alpha") for i, j, tag, _ in edges)
                if num != 7800
                else True
            )
            for t in hits[num].values():
                row_match(C, t["rows"], pack(*t["core"]))
            for i, T in enumerate(mat):
                cub = star(T) if num == 7800 else ""
                m.writerow(
                    [
                        num,
                        i,
                        json.dumps(T[0]),
                        json.dumps(list(zip(*T[1]))),
                        view(T),
                        cub,
                    ]
                )
            for a, b, r, det in sorted(edges):
                e.writerow([num, a, b, r, det])
            first = [a + 1 for a, t, d in deletions(C)]
            assert first == (
                [1, 4] if num in (242, 1306, 2104) else [1, 5] if num == 3620 else [1]
            )
            if num != 7800:
                down = {iso(C)}
                for T in mat:
                    assert iso(T) in down
                    for j, U, vol in deletions(T):
                        down.add(iso(U))
                assert down == set(st)
            s.writerow(
                [
                    num,
                    len(C[0]),
                    chow.invariants(*C)[-1],
                    json.dumps(first),
                    len(st),
                    " ".join(sorted({r for a, b, r, det in edges})),
                    " ".join(sorted({r for a, b, r, det in edges if a != b})),
                ]
            )


if __name__ == "__main__":
    check()
