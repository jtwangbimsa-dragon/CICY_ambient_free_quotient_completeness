"""Verify the link to the initial C3 candidates and the original matrices.
This checks the numerical consequences of the permutation property from §5.2.
It does not assume that other configuration matrices are favourable."""

from probe import inputs, chow, pack, canonical
from links import deletions, iso
from collections import Counter, defaultdict
from itertools import product, combinations
import csv, json, math


def index_test(n, C):
    N, Q = C
    T, c, e = chow.invariants(N, Q)

    def chi(B):
        u = sum(c[i] for i in B) + 2 * sum(T[p] for p in product(B, repeat=3))
        assert u % 12 == 0
        return u // 12

    D = defaultdict(list)
    for i in range(len(N)):
        D[c[i], sum(T[i, j, k] for j, k in product(range(len(N)), repeat=2))].append(i)
    blocks = list(D.values())
    m = math.gcd(*(chi(b) for b in blocks))
    m2 = math.gcd(m, *(chi(b + a) for a, b in combinations(blocks, 2)))
    assert m == m2 == 3 and len(blocks[0]) < 3
    assert any(len(b) in (3, 6) and all(chi([i]) == 2 for i in b) for b in blocks)
    fixed = 0
    for b in blocks:
        if len(b) < 3:
            fixed += len(b)
        else:
            assert len(b) % 3 == 0 and all(chi([i]) == 2 or chi([0, i]) == 8 for i in b)
            fixed += len(b) // 3
    assert not e % 6
    return fixed, fixed - e // 6


def main():
    original = json.load(open("oxford_ten.json"))
    chosen = dict(inputs())
    assert len(chosen) == len(original) == 10
    with open("reconstruction.csv", "w", newline="") as f, open(
        "quotients.csv", "w", newline=""
    ) as fq:
        w = csv.writer(f)
        w.writerow(
            [
                "Num",
                "contraction order (chosen row numbers)",
                "P1 rows (chosen numbers)",
                "external curve degree",
            ]
        )
        z = csv.writer(fq)
        z.writerow(["Num", "h11 quotient", "h21 quotient"])
        for n, C in chosen.items():
            z.writerow([n, *index_test(n, C)])
            ox = original[str(n)]
            target = iso(pack([sum(row) - 1 for row in ox], zip(*ox)))

            def rec(M, ids, order):
                step = list(deletions(M))
                if not step:
                    assert iso(M) == target
                for j, U, vol in step:
                    A = order + [ids[j]]
                    P = [
                        ids[i]
                        for i, n0 in enumerate(M[0])
                        if n0 == 1 and any(q[j] and q[i] for q in M[1])
                    ]
                    assert len(P) == 3
                    w.writerow([n, json.dumps(A), json.dumps(P), vol])
                    rec(U, ids[:j] + ids[j + 1 :], A)

            rec(C, list(range(1, len(C[0]) + 1)), [])
    print(
        "Checked the ten index constraints and all deletion orders to the ten original matrices."
    )


if __name__ == "__main__":
    main()
