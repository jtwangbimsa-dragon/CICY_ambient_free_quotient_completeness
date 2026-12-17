"""Finite checks for the last paragraph of Section 5.2. Run with assertions enabled."""

import math, os, subprocess, tempfile
from forest import HERE, Counter, defaultdict, records, decode, inspect, universe, Path
from chow import invariants
from lattice import collect


def prepare(tmp, raw, reps, sources):
    targets = sorted(reps.values())
    pairings = defaultdict(set)
    with (tmp / "test_shapes.tmp").open("w") as f:
        for m in targets:
            f.write(raw[m])
            e, *c = map(int, raw[m].split("|")[0].split())
            assert 0 < min(c) <= max(c) <= 64
            pairings[e].update(c)
    order = sorted(sources, key=lambda t: int(raw[reps[t]].split()[0]))
    with (tmp / "sources.tmp").open("w") as f:
        for t in order:
            m = reps[t]
            d, Q = decode(raw[m])
            e, *c = map(int, raw[m].split("|")[0].split())
            g = math.gcd(*c)
            vectors = collect(d, Q, sorted(v for v in pairings[e] if v % g == 0))
            total = sum(map(len, vectors.values()))
            assert 0 < total < 3000
            print(t, g, total, file=f)
            f.write(raw[m])
            for price, options in vectors.items():
                for v, cube, sq in options:
                    tag = int(price + (2 * cube + sq) * 100)
                    assert 0 < tag < 2**31
                    print(tag, *v, file=f)
    print("Enumerated all row candidates for", len(order), "starting representatives.", flush=True)


def compare(tmp, raw, reps, sources, sizes):
    program = tmp / "match"
    subprocess.run(
        [
            os.getenv("CXX", "c++"),
            "-std=c++17",
            "-O3",
            "-ftrapv",
            HERE / "match.cpp",
            "-o",
            program,
        ],
        check=True,
    )
    targets = [None, *sorted(reps.values())]
    key = {m: t for t, m in reps.items()}
    matches = defaultdict(dict)
    result = subprocess.check_output([program], cwd=tmp, text=True)
    for line in result.splitlines():
        t, j, *v = map(int, line.split())
        u = key[targets[j]]
        assert t in sources and u not in matches[t]
        matches[t][u] = v
    assert set(matches) == set(sources) and all(t in m for t, m in matches.items())
    others = {(t, u) for t in matches for u in matches[t] if t != u}
    expected = [(int(x["source"]), int(x["target"])) for x in records("other_trees.csv")]
    assert len(others) == len(expected) == 64 and others == set(expected)
    assert len(set(t for t, u in others)) == 48 and all((u, t) in others for t, u in others)
    assignments = {}
    # Check the 64 cross-tree matches independently using exact Python integers.
    with (tmp / "sources.tmp").open() as f:
        for row in f:
            t, g, n = map(int, row.split())
            d, q = decode(next(f))
            vectors = [tuple(map(int, next(f).split()[1:])) for _ in range(n)]
            if len(matches[t]) == 1:
                continue
            T, c, E = invariants(d, q)
            for u, choice in matches[t].items():
                if t == u:
                    continue
                U, b, F = invariants(*decode(raw[reps[u]]))
                V = [vectors[j] for j in choice]
                assignments[t,u] = V
                assert E == F and len(b) == len(V) == len(c)
                for i, x in enumerate(V):
                    assert sum(k * a for k, a in zip(x, c)) == b[i]
                    for j, y in enumerate(V):
                        xy = [
                            sum(
                                T[p, r, k] * h * z
                                for p, h in enumerate(x)
                                if h
                                for r, z in enumerate(y)
                                if z
                            )
                            for k in range(len(c))
                        ]
                        assert min(xy) >= 0
                        for k, z in enumerate(V):
                            assert sum(a * h for a, h in zip(xy, z)) == U[i, j, k]
    print(
        "Verified all self matches and exactly",
        len(others),
        "ordered matches between different trees.",
        flush=True,
    )
    from register import cross
    cross(raw, reps, sources, sizes, assignments)
    return matches


def report(sizes, entry_tree, matches):
    table = {int(x["Num"]): x for x in records("../../CICY_2635_status.csv")}
    ten = Counter(int(x["Num"]) for x in records("../ten/classes.csv"))
    assert len(ten) == 10 and sum(ten.values()) == 35 and ten[7800] == 13
    assert set(ten).isdisjoint(entry_tree) and set(table) == set(ten) | set(entry_tree)
    total = Counter()
    for i, row in table.items():
        if i in ten:
            lo = hi = ten[i]
        else:
            t = entry_tree[i]
            lo = sizes[t]
            hi = sum(sizes[k] for k in matches[t])
        assert row["Nontrivial finite free group allowed by Theorem 5.5"] == (
            "C3" if i in ten else "None"
        )
        assert [
            int(row[c])
            for c in ("Reachable reduced matrices", "Numerical upper bound", "Undecided pairs")
        ] == [lo, hi, hi - lo]
        assert row["Matrix list complete"] == ("Yes" if lo == hi else "No")
        total.update({"known": lo, "upper": hi, "complete": int(lo == hi), "open": int(lo != hi)})
    assert total == dict(known=65297, upper=66094, complete=2583, open=52)
    print("All 2635 entries agree. Complete lists:", total["complete"], "open:", total["open"])
    print(
        "Known pairs:",
        total["known"],
        "upper bound:",
        total["upper"],
        "difference:",
        total["upper"] - total["known"],
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must remain enabled.")
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        universe(tmp / "shape")
        raw = [None, *(tmp / "shape").open()]
        starts, sizes, reps, entry_tree, sources, tree_of = inspect(raw)
        prepare(tmp, raw, reps, sources)
        from register import expand
        matches = compare(tmp, raw, reps, sources, sizes)
        report(sizes, entry_tree, matches)
        expand(raw, sizes, sources, matches, tree_of)
