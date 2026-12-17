"""Separate the combinatorial universe from the actual smooth threefolds."""

import hashlib, math, sys, json
from allcores import generate
from burnside import all_count
from probe import inputs, canonical, chow
from collections import Counter


def main():
    a, b, c = map(all_count, (2, 4, 6))
    j = b - math.comb(a + 1, 2)
    t = c - a * j - math.comb(a + 2, 3)
    print("including disconnected", a, b, c, "connected", a, j, t, flush=True)
    assert t == 95443
    seen = set()
    allowed = set()
    counts = Counter()
    data = {num: chow.invariants(*C)[1:] for num, C in inputs()}
    euler = {e for vec, e in data.values()}
    g = math.gcd(*(x for vec, e in data.values() for x in vec))
    assert g == 6
    with open("filt.tmp", "w") as out:
        for d, M in generate():
            chow.check(d, M)
            assert not any(
                sum(c) == 2 and [n for n, a in zip(d, c) if a] == [1, 1] for c in M
            )
            mask = {0}
            for _ in d:
                for q in M:
                    inc = {i for i, v in enumerate(q) if v}
                    if inc & mask:
                        mask |= inc
            assert len(mask) == len(d)
            # Distinct digests suffice to certify distinct canonical strings.
            key = hashlib.sha256(repr(canonical((d, M))).encode()).digest()
            assert key not in seen
            seen.add(key)
            T, c, E = chow.invariants(d, M)
            if E not in euler:
                continue
            counts["Euler"] += 1
            if any(x % g for x in c):
                continue
            counts["index"] += 1
            print(
                E,
                *c,
                "|",
                "".join(map(str, d)),
                *["".join(map(str, x)) for x in M],
                file=out
            )
            allowed.update(c)
    print("distinct", len(seen), "filtered", dict(counts), "pairings", sorted(allowed))
    assert (
        len(seen) == t
        and sorted(allowed) == [24, 36, 48, 54]
        and counts["index"] == 9645
    )


if __name__ == "__main__":
    main()
