"""Check the reduced matrices, the trees of common smooth members and their starting entries."""

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import csv, json, sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "direct"))
from allcores import generate
from chow import invariants
from enumerate_moves import canonical, pack


def records(path):
    with (HERE / path).open(encoding="utf-8-sig") as f:
        yield from csv.DictReader(f)


def decode(s):
    d, *q = s.split("|")[1].split()
    return tuple(map(int, d)), tuple(tuple(map(int, v)) for v in q)


def encode(C):
    d, q = C
    assert max(d) < 10 and max(map(max, q)) < 10 and len(d) <= 15
    _, c, e = invariants(d, q)
    a = " ".join("".join(map(str, u)) for u in (d, *q))
    return " ".join(map(str, [e, *c])) + " | " + a


def universe(path):
    with path.open("w") as f:
        for i, C in enumerate(generate(), 1):
            print(encode(C), file=f)
    assert i == 95443


def without(v, inds):
    return tuple(x for j, x in enumerate(v) if j not in inds)


def compress(C):
    d, Q = C
    while True:
        for j, q in enumerate(Q):
            ids = [i for i, x in enumerate(q) if x]
            if sum(q) == 2 and len(ids) == 2 and all(d[i] == 1 for i in ids):
                a, b = ids
                Q = tuple(
                    v[:a] + (v[a] + v[b],) + v[a + 1 : b] + v[b + 1 :]
                    for k, v in enumerate(Q)
                    if k != j
                )
                d = d[:b] + d[b + 1 :]
                break
        else:
            return pack(d, Q)


def deficient(D, P, U):
    # Locate a subset I by trying to assign one column copy to each row slot.
    cols = P + U + U
    adjacent = [[j for j, q in enumerate(cols) if q[i]] for i in range(len(D))]
    owners = [-1] * len(cols)

    def assign(i):
        if i in seen:
            return False
        seen.add(i)
        for j in adjacent[i]:
            if owners[j] < 0 or assign(owners[j]):
                owners[j] = i
                return True
        return False

    for i, n in enumerate(D):
        for _ in range(n):
            seen = set()
            if not assign(i):
                hits = lambda Q: sum(any(q[r] for r in seen) for q in Q)
                assert sum(D[r] for r in seen) > hits(P) + 2 * hits(U)
                return
    raise AssertionError("No deficient set")


def contraction(C, i):
    d, q = C
    assert 0 <= i < len(d) and max(v[i] for v in q) == 1
    D = without(d, {i})
    P, U = ([without(v, {i}) for v in q if v[i] == a] for a in (0, 1))
    assert len(U) == d[i] + 1 >= 2 and all(any(v) for v in U) and sum(D) == len(P) + 4
    deficient(D, P, U)
    return compress(pack(D, P + [tuple(map(sum, zip(*U)))]))


def surface_or_graph(C, move):
    # Use only the displayed degree blocks. All other columns keep their external entries.
    d, Q = C

    def col(*idx):
        return tuple(int(i in idx) for i in range(len(d)))

    if move == "eta":
        for i, j in combinations(range(len(d)), 2):
            if d[i] != 2 or d[j] != 2 or Q.count(col(i, j)) != 2:
                continue
            rest = [q for q in Q if q != col(i, j)]
            if any(q[i] != q[j] for q in rest):
                continue
            dims = tuple(1 if a in (i, j) else x for a, x in enumerate(d)) + (1,)
            yield compress(pack(dims, [col(i, j) + (1,)] + [q + (q[i],) for q in rest]))
        return
    z = move == "zeta"
    if not z:
        assert move.startswith("kappa(n=") and move.endswith(")")
    n = 2 if z else int(move[8:-1])
    for i, ni in enumerate(d):
        if ni != 1:
            continue
        for j, nj in enumerate(d):
            if nj != n:
                continue
            a = col(i, j)
            u = tuple(x + (k == i) for k, x in enumerate(a))
            if z:
                if u not in Q:
                    continue
                rest = [q[:i] + (q[j],) + q[i + 1 :] for q in Q if q != u]
                yield compress(pack(d[:j] + (1,) + d[j + 1 :], rest))
            elif Q.count(u) == 1:
                yield compress(
                    pack(d[:j] + (n + 1,) + d[j + 1 :], [q for q in Q if q != u] + [a, a])
                )


def inspect(raw):
    euler = {j: int(line.split()[0]) for j, line in enumerate(raw) if j}

    @lru_cache(maxsize=1024)
    def mat(j):
        return pack(*decode(raw[j]))

    starts = {int(x["Num"]): int(x["matrix"]) for x in records("starts.csv")}
    idx = {int(x["Number"]): int(x["Combined gcd"]) for x in records("../indices.csv")}
    assert (
        len(starts) == 2635
        and idx.keys() == starts.keys()
        and Counter(idx.values()) == {1: 2625, 3: 10}
    )
    chosen = {
        int(x["Num"]): pack(
            json.loads(x["Ambient dimensions"]), zip(*json.loads(x["Chosen configuration matrix"]))
        )
        for x in records("../02_extended_class_2635.csv")
    }
    assert chosen.keys() == starts.keys()
    for n, j in starts.items():
        assert canonical(mat(j)) == canonical(chosen[n])
    E = {euler[j] for i, j in starts.items() if idx[i] == 1}
    assert len(E) == 42 and max(E) < 0
    parent = {j: j for j, e in euler.items() if e in E}

    def top(j):
        while parent[j] != j:
            parent[j] = parent[parent[j]]
            j = parent[j]
        return j

    nums = Counter()
    for row in records("trees.csv"):
        j, k, move = row.values()
        j, k = int(j), int(k)
        assert euler[j] == euler[k] and j in parent and k in parent
        r, s = sorted((top(j), top(k)))
        assert r < s
        if move.startswith("alpha "):
            assert canonical(contraction(mat(j), int(move.split()[1]) - 1)) == canonical(mat(k))
        else:
            assert any(
                canonical(C) == canonical(mat(k)) for C in surface_or_graph(mat(j), move)
            ), row
        parent[s] = r
        nums[move.split()[0].split("(")[0]] += 1
    assert nums == dict(alpha=65234, eta=10, kappa=1257, zeta=860)
    sizes = Counter(top(j) for j in parent)
    reps = {int(x["tree"]): int(x["matrix"]) for x in records("representatives.csv")}
    assert (
        sizes.keys() == reps.keys()
        and len(reps) == 6893
        and all(top(m) == k for k, m in reps.items())
    )
    entry_tree = {i: top(j) for i, j in starts.items() if idx[i] == 1}
    sources = defaultdict(list)
    for i, t in entry_tree.items():
        sources[t].append(i)
    assert len(sources) == 2217 and all(starts[min(ids)] == reps[t] for t, ids in sources.items())
    print("Verified", len(parent), "vertices,", dict(nums), "and", len(reps), "trees.", flush=True)
    print("The 2625 entries without free actions give", len(sources), "source trees.", flush=True)
    from register import register
    register(raw, parent, top, reps, sizes, starts, sources, euler)
    return starts, sizes, reps, entry_tree, sources, {m:top(m) for m in parent}


if __name__ == "__main__":
    assert __debug__
    inspect([None, *open(sys.argv[1])])
