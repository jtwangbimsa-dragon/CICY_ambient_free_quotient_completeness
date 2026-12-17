"""Degree blocks (beta)--(iota) and graph return (kappa), Section 5.
Rows store dimension, internal degrees and a shared external degree vector.
General diagonal operations are supplied separately."""

from dataclasses import dataclass


@dataclass(frozen=True)
class Side:
    dims: tuple
    columns: tuple
    external: tuple


def side(dims, rows, external):
    ns = tuple(int(v) for v in dims)
    block = tuple(tuple(map(int, r)) for r in rows.split()) if rows else ((),) * len(ns)
    tags = external.split()
    assert len(block) == len(ns) == len(tags) and len(set(map(len, block))) == 1
    return Side(ns, tuple(zip(*block)), tuple(tags))


@dataclass(frozen=True)
class Rule:
    name: str
    left: Side
    right: Side
    status: str = "geometric"


def rule(name, left, right, status="geometric"):
    return Rule(name, side(*left), side(*right), status)


rules = [
    rule("II(i) beta", ("2", "2", "a"), ("1", "", "2a")),
    rule("II(ii) gamma, equal tails", ("11", "1 1", "a a"), ("1", "", "2a")),
    rule("II(iii) delta", ("11", "2 1", "0 a"), ("1", "", "2a")),
    rule("III(i) epsilon", ("3", "2", "a"), ("11", "", "a a")),
    rule("III(ii) zeta", ("12", "2 1", "0 a"), ("11", "", "a a")),
    rule("III(iii) eta", ("22", "11 11", "a a"), ("111", "1 1 1", "a a a")),
    rule("III(iv) theta", ("4", "22", "a"), ("111", "1 1 2", "a a 0")),
    rule("III(v) iota", ("22", "21 11", "0 a"), ("12", "2 2", "0 a")),
]


def graph_rule(n):
    return rule(f"kappa(n={n})", ((1, n + 1), "11 11", "0 a"), ((1, n), "2 1", "0 a"))
