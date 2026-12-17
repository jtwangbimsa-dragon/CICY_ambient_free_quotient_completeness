"""Independent count via Burnside on all decorated kernel multigraphs (including disconnected)."""

from collections import Counter
from functools import lru_cache
import itertools as it, math


def profiles(k, minimum=(3, 0)):
    if k == 0:
        yield ()
        return
    for n in range(3, k + 3):
        for colour in (0, 1):
            if (n, colour) >= minimum:
                for rem in profiles(k - n + 2, (n, colour)):
                    yield ((n, colour),) + rem


def fixed(prof, p):
    n = len(p)
    unseen = {
        (a, b, t)
        for a in range(n)
        for b in range(a, n)
        for t in range(1 + int(bool(prof[a][1] + prof[b][1])))
    }
    steps = []
    while unseen:
        a, b, t = next(iter(unseen))
        cost = [0] * n
        while (a, b, t) in unseen:
            unseen.remove((a, b, t))
            cost[a] += 1
            cost[b] += 1
            a, b = sorted((p[a], p[b]))
        steps.append(tuple(cost))
    steps.sort()

    @lru_cache(None)
    def ways(i, left):
        if i == len(steps):
            return int(not any(left))
        out = ways(i + 1, left)
        tail = tuple(x - y for x, y in zip(left, steps[i]))
        if min(tail) >= 0:
            out += ways(i, tail)
        return out

    ans = ways(0, tuple(a for a, b in prof))
    ways.cache_clear()
    return ans


def all_count(k):
    ans = 0
    for prof in profiles(k):
        n = len(prof)
        perms = [
            p
            for p in it.permutations(range(n))
            if all(prof[i] == prof[j] for i, j in enumerate(p))
        ]
        # Conjugacy classes separately in each vertex species
        typ = Counter()
        reps = {}
        for p in perms:
            used = set()
            z = []
            for i in range(n):
                if i in used:
                    continue
                j = i
                length = 0
                while j not in used:
                    used.add(j)
                    j = p[j]
                    length += 1
                z.append((prof[i], length))
            sig = tuple(sorted(z))
            typ[sig] += 1
            reps[sig] = p
        a = sum(m * fixed(prof, reps[s]) for s, m in typ.items())
        assert a % len(perms) == 0
        ans += a // len(perms)
    return ans


if __name__ == "__main__":
    a, b, c = map(all_count, (2, 4, 6))
    print("including disconnected", a, b, c)
    j = b - math.comb(a + 1, 2)
    t = c - a * j - math.comb(a + 2, 3)
    print("connected", a, j, t)
    assert t == 95443
