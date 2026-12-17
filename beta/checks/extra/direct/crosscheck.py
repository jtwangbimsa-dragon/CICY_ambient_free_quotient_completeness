"""Second route: Koszul indices and row-pair matching. No external packages."""

from direct import *
from functools import lru_cache


def koszul(n, M):
    I = range(len(n))
    C = tuple(zip(*M))
    mask = [sum(1 << j for j, v in enumerate(row) if v) for row in M]

    # When a twisting row is zero, either none or all incident columns must be chosen.
    @lru_cache(None)
    def partition(S):
        parts = [1 << j for j in range(len(C))]
        sign = 0
        for i, x in enumerate(mask):
            if i in S:
                continue
            if n[i] % 2:
                sign ^= x & -x
            rest = []
            for y in parts:
                if x & y:
                    x |= y
                else:
                    rest.append(y)
            parts = rest + [x]
        return [
            (
                (-1) ** (z.bit_count() + (z & sign).bit_count()),
                tuple(sum(C[j][i] for j in range(len(C)) if z >> j & 1) for i in S),
            )
            for z in parts
        ]

    @lru_cache(None)
    def chi(values):
        S = tuple(i for i, a in enumerate(values) if a)
        target = tuple(values[i] for i in S)
        a = {target: 1}
        for sign, t in partition(S):
            if any(y > x for x, y in zip(target, t)):
                continue
            for terms, v in list(a.items()):
                if all(y <= x for x, y in zip(terms, t)):
                    new = tuple(x - y for x, y in zip(terms, t))
                    a[new] = a.get(new, 0) + sign * v
        return sum(
            v * math.prod(math.comb(n[i] + x, x) for x, i in zip(terms, S))
            for terms, v in a.items()
        )

    def f(*ix):
        return chi(tuple(ix.count(i) for i in I))

    s = [f(i) for i in I]
    assert f() == 0 and s == [x + 1 for x in n]
    values = {(i, j): f(i, j) for i, j in triple(I, 2)}
    T = {}
    for i, j, k in triple(I, 3):
        x = f(i, j, k) - values[i, j] - values[i, k] - values[j, k] + s[i] + s[j] + s[k]
        for v in permutations((i, j, k)):
            T[v] = x
    c = tuple(12 * s[i] - 2 * T[i, i, i] for i in I)
    m = sum(chi(q) for q in C) - sum(u * u for u in s)
    stat = chi.cache_info().misses
    chi.cache_clear()
    partition.cache_clear()
    return T, c, m, stat


def all_maps(T, c):
    I = range(len(c))
    pairs = {
        (i, j): (T[i, i, j], T[i, j, j], tuple(sorted(T[i, j, k] for k in I)))
        for i, j in product(I, repeat=2)
    }
    color = [(c[i], T[i, i, i], tuple(sorted((c[j], pairs[i, j]) for j in I))) for i in I]
    choices = [[j for j in I if color[j] == color[i]] for i in I]
    order = sorted(I, key=lambda i: len(choices[i]))
    sigma = [None] * len(c)
    seen = set()

    def visit(d):
        if d == len(I):
            yield tuple(sigma)
            return
        i = order[d]
        for j in choices[i]:
            if j in seen:
                continue
            if any(pairs[i, a] != pairs[j, sigma[a]] for a in order[:d]):
                continue
            if any(T[i, a, b] != T[j, sigma[a], sigma[b]] for a, b in combinations(order[:d], 2)):
                continue
            sigma[i] = j
            seen.add(j)
            yield from visit(d + 1)
            seen.remove(j)
            sigma[i] = None

    return visit(0)


def run():
    if not __debug__:
        raise RuntimeError("Assertions required")
    q = defaultdict(dict)
    stats = Counter()
    screened = {}
    entries = {int(v['Num']):v for v in csv.DictReader((OUT / "entries.csv").open())}
    for r in csv.DictReader((OUT / "permutations.csv").open()):
        q[int(r["Num"])][tuple(json.loads(r["sigma"]))] = r
    for no, n, M in rows():
        T, c, m, count = koszul(n, M)
        assert (T, c, m) == chow(n, M)
        got = set(all_maps(T, c))
        accepted = 0
        expect = q.pop(no)
        assert got == set(expect)
        for s in got:
            row = expect[s]
            # matrix powers, orbit equivalence, direct examination of all p|m
            id = tuple(range(len(n)))
            powers = [id]
            while True:
                z = tuple(s[i] for i in powers[-1])
                if z == id:
                    break
                powers.append(z)
            U = sorted({tuple(sorted({a[i] for a in powers})) for i in id})

            def d(x, y, z):
                return sum(T[a, b, h] for a in x for b in y for h in z)

            def chi(v):
                return (2 * d(v, v, v) + sum(c[i] for i in v)) // 12

            p0 = []
            p1 = []
            vals = [sum(c[i] for i in u) for u in U] + [chi(u) for u in U]
            vals.extend(chi(a + b) for a, b in combinations(U, 2))
            vals.extend(d(*xyz) for xyz in triple(U, 3))
            for p in range(2, m + 1):
                if m % p or p % len(powers) or any(p % t == 0 for t in range(2, p)):
                    continue
                p0.append(p)
                if all(a % p == 0 for a in vals):
                    p1.append(p)
            assert p0 == json.loads(row["tested_primes"]) and p1 == json.loads(
                row["passing_primes"]
            )
            accepted += len(p1)
            stats.update(prime_tests=len(p0), passed=len(p1))
        assert accepted == int(entries[no]["prime_passes"])
        screened[no] = accepted
        stats.update(entries=1, koszul_evaluations=count, permutations=len(got))
    assert not q and stats["entries"] == 4874
    stats.update(excluded=sum(v == 0 for v in screened.values()), admissible=sum(v > 0 for v in screened.values()))
    assert set(screened)==set(entries)
    assert (stats['permutations'], stats['prime_tests'], stats['passed'], stats['excluded'], stats['admissible']) == (10869,12591,980,4501,373)
    assert not any(int(entries[k]['listed']) and v==0 for k,v in screened.items())
    with (OUT/'direct_test.csv').open('w') as f:
        w=csv.writer(f)
        w.writerow(['Num','Surviving prime tests','Nontrivial free actions excluded throughout the deformation type by this test'])
        w.writerows((k,v,int(v==0)) for k,v in sorted(screened.items()))
    print(stats)
    (OUT / "crosscheck.json").write_text(json.dumps(stats, indent=1) + "\n")


if __name__ == "__main__":
    run()
