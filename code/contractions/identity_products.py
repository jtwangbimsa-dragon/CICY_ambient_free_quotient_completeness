#!/usr/bin/env python3
"""Verify the degree-two and degree-four product tests in §5.2.3 and D.4.

Run in the checkout, without unpacking the archive. The default replays the
certificates using integers. Only --generate needs SymPy to find factors.
"""
import argparse
import csv
from collections import Counter, defaultdict
from itertools import combinations_with_replacement, permutations
import json
from pathlib import Path
import re
import zipfile

from audit_contractions import cubic_data

DATA = Path(__file__).resolve().parents[2] / "data"
ARCHIVE = DATA / "contractions/inputs_and_certificates.zip"
RESULT = DATA / "contractions/identity_products.json"
P = 101


def require(ok, message):
    if not ok:
        raise ValueError(message)


def inputs():
    with zipfile.ZipFile(ARCHIVE) as z:
        snap = json.loads(z.read("input_snapshot.json"))
        old = json.loads(z.read("all_root_c2_and_euler.json"))["results"]
        base = "verification/construction_chains/"
        oxford = z.read(base + "catalogues/oxford_cicylist.txt").decode()
        path = json.loads(z.read(base + "paths/Num7233.json"))
        extended = set(json.loads(z.read(base + "data/extended_2635_nums.json"))["nums"])
    blocks = dict((int(i), b) for i, b in re.findall(
        r"(?ms)^Num\s*:\s*(\d+)\s*\n(.*?)(?=^Num\s*:|\Z)", oxford))
    raw = {r["Num"]: r for r in snap["configurations"]}
    official = {r["Num"]: r["official_fields"] for r in snap["topology"]}
    require(len(blocks) == 7890 and len(raw) == len(official) == 7509, "source counts")
    rows = {}
    for name, count in (("01_direct_class_4874", 4874), ("02_extended_class_2635", 2635)):
        with (DATA / "chosen_configurations" / (name + ".csv")).open() as fp:
            table = list(csv.DictReader(fp))
        require(len(table) == count, name)
        for r in table:
            n = int(r["Num"])
            require(n not in rows and (n in extended) == (count == 2635), (n, "class"))
            q = json.loads(r["Chosen configuration matrix"])
            dims = json.loads(r["Ambient dimensions"])
            require(q == raw[n]["working_conf"] and dims == raw[n]["working_ambient_dimensions"]
                    and dims == [sum(row)-1 for row in q] and min(dims) > 0
                    and all(len(row) == sum(dims)-3 for row in q), (n, "chosen matrix"))
            h = dict(re.findall(r"(?m)^(Eta|H11|H21)\s*:\s*(-?\d+)", blocks[n]))
            eta, p, t = (int(h[k]) for k in ("Eta", "H11", "H21"))
            require(all(official[n][k] == int(h[k]) for k in h)
                    and eta == 2*(p-t) == old[str(n)]["euler"] and p == len(dims),
                    (n, "invariants"))
            rows[n] = (p, t)
    require(set(rows) == set(raw) == set(official) and len(extended) == 2635, "index set")
    for ids, lower in ((rows, -200), (extended, -108)):
        es = [2*(rows[n][0]-rows[n][1]) for n in ids]
        require((min(es), max(es)) == (lower, -4), "Euler range")

    # Compare the actual Oxford matrix with the endpoint of the recorded chain.
    original = [json.loads("[" + s + "]") for s in re.findall(r"(?m)^\{([^}]+)\}", blocks[7233])]
    require(path["Num"] == 7233 and 7233 in extended and rows[7233] == (7, 43)
            and path["selected"] == raw[7233]["working_conf"]
            and path["original"] == path["steps"][-1]["matrix_after"] == original,
            "entry 7233 and its path")
    order = [1, 2, 0, 3]
    right = [original[i] for i in order]
    require(right == [[1, 1], [1, 1], [2, 0], [0, 3]], "right side of theta")
    example = dict(Num=7233, original=original, row_order_zero_based=order,
                   theta_right=right, external_dimensions=[2], degrees=[4, 9])
    return rows, extended, raw, old, example


def cubic_terms(D):
    for ijk in combinations_with_replacement(range(len(D)), 3):
        values = [D[i][j][k] for i, j, k in set(permutations(ijk))]
        require(len(set(values)) == 1, "asymmetric tensor")
        if values[0]:
            yield [sum(values), *ijk]


def binary(c, terms):
    def vector(t):
        a = [pow(t, j, P) for j in range(len(c)-1)]
        return [c[-1]*x for x in a] + [-sum(x*y for x, y in zip(a, c))]

    for k in range(1, P+1):
        u, v = vector(k), vector(k+1)
        require(all(sum(x*y for x, y in zip(c, w)) == 0 for w in (u, v)), "c2 kernel")
        a = b = g = d = 0
        for r, i, j, l in terms:
            a += r*u[i]*u[j]*u[l]
            b += r*(v[i]*u[j]*u[l]+u[i]*v[j]*u[l]+u[i]*u[j]*v[l])
            g += r*(u[i]*v[j]*v[l]+v[i]*u[j]*v[l]+v[i]*v[j]*u[l])
            d += r*v[i]*v[j]*v[l]
        if a % P and all((((a*x+b)*x+g)*x+d) % P for x in range(P)):
            return dict(parameter=k, u=u, v=v, coefficients=[a,b,g,d])
    return None


def find_factor(c, terms):
    import sympy as sp
    x = sp.symbols("x:" + str(len(c)))
    C = sum(a*b for a,b in zip(c, x))
    D = sum(a*x[i]*x[j]*x[k] for a,i,j,k in terms)
    # Clear the denominator in the last coordinate before factoring.
    r = c[-1]**3
    G = sp.Poly((r*D).subs(x[-1], x[-1]-C/c[-1]), *x, domain="ZZ")
    L = next(f for f, _ in G.factor_list()[1] if f.total_degree() == 1)
    Q = G.exquo(L)
    R = (sp.Poly(r*D, *x, domain="ZZ") - G).exquo(sp.Poly(C, *x, domain="ZZ"))

    def sparse(poly):
        return [[int(a)] + [i for i, e in enumerate(exp) for _ in range(e)]
                for exp, a in poly.terms() if a]
    return dict(scale=r, linear=sparse(L), quadratic=sparse(Q), correction=sparse(R))


def check_factor(c, terms, proof):
    # Exact identity scale * D = linear * quadratic + c2 * correction.
    # Both factors must remain nonzero on ker c2.
    scale, L, Q, R = (proof[k] for k in ("scale", "linear", "quadratic", "correction"))
    m = len(c)
    require(type(scale) is int and scale != 0 and c[-1] != 0, "scale")
    for poly, degree in ((L, 1), (Q, 2), (R, 2)):
        require(all(len(term) == degree+1 and all(type(x) is int for x in term)
                    and all(0 <= i < m for i in term[1:]) for term in poly), "monomial")
    require(L and Q and all(t[0] and max(t[1:]) < m-1 for t in L+Q)
            and all(len(set(tuple(t[1:]) for t in poly)) == len(poly)
                    and all(t[1:] == sorted(t[1:]) for t in poly) for poly in (L, Q)),
            "nonzero factors on the hyperplane")
    coeff = defaultdict(int)
    for a, i, j, k in terms:
        coeff[i,j,k] += scale*a
    for line, quad in ((L, Q), (list(zip(c, range(m))), R)):
        for a, i in line:
            for b, j, k in quad:
                coeff[tuple(sorted([i,j,k]))] -= a*b
    require(not any(coeff.values()), "incorrect factor identity")


def main(generate):
    rows, ext, raw, old, example = inputs()
    saved = {} if generate else json.loads(RESULT.read_text())
    factors = {r["Num"]:r["factor"] for r in saved.get("results", []) if "factor" in r}
    results = []
    totals = Counter()
    for d in (2,4):
        for e in range(2,10):
            p = 20-d-e
            ids = sorted(n for n, pair in rows.items() if pair == (p, p+d*e))
            for n in ids:
                tensor, c = cubic_data(raw[n])
                require(c == old[str(n)]["c2"] and all(x >= 24 for x in c), (n, "c2"))
                terms = list(cubic_terms(tensor))
                rec = dict(Num=n, d=d, e=e, extended=n in ext, c2=c, cubic=terms)
                witness = binary(c, terms)
                if witness is not None:
                    rec["binary"] = witness
                    totals[d, "excluded"] += 1
                else:
                    rec["factor"] = find_factor(c, terms) if generate else factors[n]
                    check_factor(c, terms, rec["factor"])
                results.append(rec)
                totals[d, "matches"] += 1
                totals[d, "extended"] += int(n in ext)
            print(f"({d},{e})  Hodge matches {len(ids):2}  "
                  f"binary exclusions {sum('binary' in r for r in results if (r['d'], r['e']) == (d, e)):2}")
    for d, counts in ((2,(147,130,147)), (4,(25,23,11))):
        require(tuple(totals[d,k] for k in ("matches","extended","excluded")) == counts, d)
    actual = dict(prime=P, chosen=len(rows), extended=len(ext), example=example, results=results)
    if generate:
        RESULT.write_text(json.dumps(actual, separators=(",", ":")) + "\n")
    else:
        require(actual == saved, "certificate contents or index coverage changed")
    print("Verified 147/147 degree-two and 11/25 degree-four binary exclusions, "
          "14 exact factorizations and Oxford entry 7233 on the right of theta.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true", help="rebuild the JSON file using SymPy")
    main(parser.parse_args().generate)
