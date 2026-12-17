"""Input, convenient letter notation and elimination of pure P1 diagonals."""

from enumerate_moves import *
import csv, json, chow


def inputs():
    for r in csv.DictReader(open("ten.csv")):
        yield int(r["Num"]), pack(
            json.loads(r["Ambient dimensions"]),
            zip(*json.loads(r["Chosen configuration matrix"])),
        )


def view(T):
    n, q = T
    return (
        "".join(map(str, n))
        + " "
        + " ".join(sorted("".join(chr(65 + i) * a for i, a in enumerate(c)) for c in q))
    )


def compress(T):
    d, Q = T
    while True:
        for j, q in enumerate(Q):
            non = [i for i, a in enumerate(q) if a]
            if sum(q) == 2 and len(non) == 2 and all(d[i] == 1 for i in non):
                a, b = non
                Q = tuple(
                    c[:a] + (c[a] + c[b],) + c[a + 1 : b] + c[b + 1 :]
                    for k, c in enumerate(Q)
                    if k != j
                )
                d = d[:b] + d[b + 1 :]
                break
        else:
            return pack(d, Q)
