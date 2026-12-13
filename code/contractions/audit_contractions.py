#!/usr/bin/env python3
"""Independent exact audit of the 2026-10-20 contraction research notes.

This is audit code, not a theorem or a replacement for the release programs.
Only files in this script's directory are written. No release code is imported.
"""
import argparse
import hashlib
import itertools as it
import json
import math
import platform
import random
import re
import time
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2] if len(HERE.parents) > 2 else HERE.parent
DATA = ROOT / "release_staging/CICY_ambient_free_quotient_completeness_github/data"


def save(name, obj):
    (HERE / name).write_text(json.dumps(obj, indent=2, ensure_ascii=False) + "\n")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def vectors(cap, total):
    if not cap:
        if total == 0:
            yield ()
        return
    for x in range(max(0, total - sum(cap[1:])), min(cap[0], total) + 1):
        for v in vectors(cap[1:], total - x):
            yield (x,) + v


def chow_product(ns, cols):
    """Multiply linear forms in Z[h_i]/(h_i^(n_i+1)), no symbolic CAS."""
    ans = {(0,) * len(ns): 1}
    for q in cols:
        nxt = defaultdict(int)
        for exponent, coefficient in ans.items():
            for i, a in enumerate(q):
                if a and exponent[i] < ns[i]:
                    e = list(exponent)
                    e[i] += 1
                    nxt[tuple(e)] += a * coefficient
        ans = dict(nxt)
    return ans


def intersection(ns, fundamental, indices):
    e = list(ns)
    for i in indices:
        e[i] -= 1
    return fundamental.get(tuple(e), 0) if min(e, default=0) >= 0 else 0


def canonical(ns, b, cols, distinguished=None, parts=None):
    groups = [[i for i, n in enumerate(ns) if n == d] for d in sorted(set(ns))]
    best = None
    for blocks in it.product(*(list(it.permutations(g)) for g in groups)):
        p = tuple(i for block in blocks for i in block)
        perm = lambda v: tuple(v[i] for i in p)
        key = (tuple(ns[i] for i in p), perm(b), tuple(sorted(map(perm, cols))))
        if distinguished is not None:
            key += (perm(distinguished), tuple(sorted(map(perm, parts))))
        if best is None or key < best:
            best = key
    return best


def quadratics(ns, cap):
    m = len(ns)
    qs = []
    for i in range(m):
        if ns[i] > 1 and cap[i] >= 2:
            q = [0] * m
            q[i] = 2
            qs.append(tuple(q))
        for j in range(i + 1, m):
            if max(ns[i], ns[j]) > 1 and cap[i] and cap[j]:
                q = [0] * m
                q[i] = q[j] = 1
                qs.append(tuple(q))
    return sorted(qs)


def fill_quadratics(ns, cap):
    qs = quadratics(ns, cap)

    def fill(rem, row, lower, acc):
        while row < len(rem) and rem[row] == 0:
            row += 1
            lower = 0
        if row == len(rem):
            yield tuple(sorted(acc))
            return
        for j in range(lower, len(qs)):
            q = qs[j]
            if q[row] == 0 or any(a > r for a, r in zip(q, rem)):
                continue
            nxt = tuple(r - a for a, r in zip(q, rem))
            yield from fill(nxt, row, j, acc + (q,))

    yield from fill(cap, 0, 0, ())


def surfaces():
    raw = []
    layouts = [(), (2,), (3,), (2, 2), (4,), (3, 2), (2, 2, 2)]
    for high in layouts:
        delta = sum(n - 1 for n in high)
        for B in range(1, 5 - delta):
            E = 4 - delta - B
            for r1 in range(3 + len(high) + E):
                ns = tuple(sorted((1,) * r1 + high))
                k = sum(ns) - 2
                if k < 1 or not ns:
                    continue
                cap0 = tuple(n + 1 for n in ns)
                for b in vectors(cap0, B):
                    if any(ns[i] == ns[j] and b[i] < b[j]
                           for i in range(len(ns)) for j in range(i + 1, len(ns))):
                        continue
                    cap = tuple(n + 1 - bi for n, bi in zip(ns, b))
                    hi = sorted(q for degree in range(3, E + 3) for q in vectors(cap, degree))

                    def fill_high(rem, excess, start, acc):
                        if excess == 0:
                            for quad in fill_quadratics(ns, rem):
                                cs = tuple(sorted(acc + quad))
                                if len(cs) == k:
                                    yield cs
                            return
                        for j in range(start, len(hi)):
                            q = hi[j]
                            cost = sum(q) - 2
                            if cost > excess or any(a > r for a, r in zip(q, rem)):
                                continue
                            yield from fill_high(tuple(r - a for a, r in zip(q, rem)),
                                                 excess - cost, j, acc + (q,))

                    seen = set()
                    for cols in fill_high(cap, E, 0, ()):
                        assert cols not in seen, "duplicate multiset generator output"
                        seen.add(cols)
                        P = chow_product(ns, cols)
                        M = [[intersection(ns, P, (i, j)) for j in range(len(ns))]
                             for i in range(len(ns))]
                        pairing = lambda u, v: sum(u[i] * M[i][j] * v[j]
                                                  for i in range(len(ns)) for j in range(len(ns)))
                        d = pairing(b, b)
                        c2twice = d - sum((n + 1) * M[i][i] for i, n in enumerate(ns))
                        c2twice += sum(pairing(q, q) for q in cols)
                        assert c2twice % 2 == 0
                        raw.append(dict(ns=ns, b=b, columns=cols, degree=d,
                                        c2=c2twice // 2, B=B, E=E, delta=delta))
    good = [r for r in raw if r["degree"] > 0 and r["degree"] + r["c2"] == 12]
    cores = {}
    for r in good:
        if r["B"] >= 2:
            key = canonical(r["ns"], r["b"], r["columns"])
            cores[key] = dict(ns=key[0], b=key[1], columns=key[2], degree=r["degree"])
    counts = dict(raw=len(raw), necessary_tests=len(good),
                  by_B=dict(Counter(r["B"] for r in good)),
                  B1_degrees=dict(Counter(r["degree"] for r in good if r["B"] == 1)),
                  B_ge_2=sum(r["B"] >= 2 for r in good), canonical_B_ge_2=len(cores))
    save("surface_cores.json", dict(counts=counts, candidates=raw, cores=list(cores.values())))
    print(json.dumps(counts), flush=True)
    return list(cores.values())


def partitions(p, N):
    nonzero = sorted(q for q in it.product(*(range(x + 1) for x in p)) if any(q))

    def visit(rem, n, start, acc):
        if n == 0:
            if not any(rem):
                yield acc
            return
        if sum(rem) < n:
            return
        for j in range(start, len(nonzero)):
            q = nonzero[j]
            if all(x <= y for x, y in zip(q, rem)):
                yield from visit(tuple(y - x for x, y in zip(q, rem)), n - 1, j, acc + (q,))

    yield from visit(tuple(p), N, 0, ())


def marked(cores):
    before = {2: {}, 3: {}, 4: {}, 5: {}}
    minimal = {2: {}, 3: {}, 4: {}, 5: {}}
    final = {2: {}, 3: {}, 4: {}, 5: {}}
    for r in cores:
        ns, b, cs = tuple(r["ns"]), tuple(r["b"]), tuple(map(tuple, r["columns"]))
        m = len(ns)
        masks = range(1 << m)
        support = lambda q: sum(1 << i for i, x in enumerate(q) if x)
        for colindex, p in enumerate(cs):
            qs = cs[:colindex] + cs[colindex + 1:]
            dj = [sum(ns[i] for i in range(m) if J >> i & 1)
                  - sum(support(q) & ~J == 0 for q in qs) for J in masks]
            is_minimal = not any(J != (1 << m) - 1 and support(p) & ~J == 0 and dj[J] <= 3
                                 for J in masks)
            for N in range(2, min(5, sum(p)) + 1):
                for us in partitions(p, N):
                    key = canonical(ns, b, qs, p, us)
                    row = dict(ns=key[0], b=key[1], Q=key[2], p=key[3], parts=key[4], N=N)
                    before[N][key] = row
                    if not is_minimal:
                        continue
                    minimal[N][key] = row
                    curve_dependency = any(dj[J] <= 1 and
                        sum(support(u) & ~J == 0 for u in us) >= N - 1 for J in masks)
                    if not curve_dependency:
                        final[N][key] = row
    count = lambda dic: {N: len(v) for N, v in dic.items()}
    result = dict(counts=dict(before=count(before), minimal=count(minimal), final=count(final)),
                  final=[row for dic in final.values() for row in dic.values()],
                  minimal=[row for dic in minimal.values() for row in dic.values()])
    save("marked_partitions.json", result)
    print(json.dumps(result["counts"]), flush=True)


def root_inputs():
    source = DATA / "cicy_criteria_input_7820.jsonl"
    chosen = DATA / "cicy_certified_7509_original_and_working_confs.wl"
    old = ROOT / "intrinsic_e1e3_fixed_20260821/cicy_e1e3_fixed.jsonl"
    if not all(p.exists() for p in (source, chosen, old)):
        snapshot = json.loads((HERE / "input_snapshot.json").read_text())
        data = {r["Num"]:r for r in snapshot["configurations"]}
        inventory = {r["Num"]:r for r in snapshot["topology"]}
        assert len(data) == len(inventory) == 7509
        assert data.keys() == inventory.keys()
        for i in data:
            assert data[i]["working_conf"] == inventory[i]["working_conf"]
            assert len(data[i]["working_conf"]) == inventory[i]["official_fields"]["H11"]
        return data, inventory, snapshot["source_sha256"]
    ids = set(map(int, re.findall(r"(\d+)\s*->\s*<\|", chosen.read_text())))
    assert len(ids) == 7509
    data = {x["Num"]: x for x in map(json.loads, source.read_text().splitlines()) if x["Num"] in ids}
    inventory = {x["Num"]: x for x in map(json.loads, old.read_text().splitlines()) if x["Num"] in ids}
    assert data.keys() == inventory.keys() == ids
    for i in ids:
        assert data[i]["working_conf"] == inventory[i]["working_conf"]
        assert len(data[i]["working_conf"]) == inventory[i]["official_fields"]["H11"]
    return data, inventory, {str(p.relative_to(ROOT)): sha(p) for p in (source, chosen, old)}


def snapshot_inputs():
    data, inventory, hashes = root_inputs()
    certfile = ROOT / "e1_e2_direct_7820_20260920/e1_e2_certificates_7820.jsonl"
    certs = [r for r in map(json.loads,certfile.read_text().splitlines())
             if r["Num"] in data and r["E1_and_E2_certified"]]
    configs = [{k:r[k] for k in ("Num","working_conf","working_ambient_dimensions","canonical_hash_working")}
               for _,r in sorted(data.items())]
    topology = [{"Num":i,"working_conf":r["working_conf"],
                 "official_fields":{k:r["official_fields"][k] for k in ("H11","H21","Eta","KahlerPos_original")}}
                for i,r in sorted(inventory.items())]
    direct = [{k:r[k] for k in ("Num","canonical_hash_working","E1_and_E2_certified","row_witnesses")}
              for r in certs]
    save("input_snapshot.json",dict(source_sha256=hashes,configurations=configs,topology=topology,
                                    direct_certificate_sha256=sha(certfile),direct_certificates=direct))
    print("input snapshot",len(configs),"configurations",len(certs),"existing direct certificates",flush=True)


def cubic_data(record):
    rows = record["working_conf"]
    ns = tuple(sum(row) - 1 for row in rows)
    assert list(ns) == record["working_ambient_dimensions"]
    cs = list(zip(*rows))
    assert sum(ns) - len(cs) == 3
    P = chow_product(ns, cs)
    m = len(ns)
    d = [[[intersection(ns, P, (i, j, k)) for k in range(m)]
          for j in range(m)] for i in range(m)]
    c2 = []
    for k in range(m):
        twice = sum((sum(q[i] * q[j] for q in cs) - (ns[i] + 1 if i == j else 0))
                    * d[i][j][k] for i in range(m) for j in range(m))
        assert twice % 2 == 0
        c2.append(twice // 2)
    return d, c2


def roots():
    import sympy as sp
    data, inventory, hashes = root_inputs()
    zero_euler = [i for i, x in inventory.items() if x["official_fields"]["Eta"] == 0]
    pairs = {}
    for a in (2, 3, 4):
        for b in range(1, 10):
            if math.gcd(a, b) == 1:
                continue
            h11 = 20 - a - b
            eta = -2 * a * b
            pairs[f"{a},{b}"] = sorted(i for i, x in inventory.items()
                                      if x["official_fields"]["H11"] == h11
                                      and x["official_fields"]["Eta"] == eta)
    candidates = sorted({i for li in pairs.values() for i in li})
    outcomes = {}
    for i in candidates:
        d, c2 = cubic_data(data[i])
        m = len(c2)
        terms = [(a, b, c, d[a][b][c]) for a in range(m) for b in range(m)
                 for c in range(m) if d[a][b][c]]
        triple = lambda u, v, w: sum(q * u[a] * v[b] * w[c] for a, b, c, q in terms)
        # A homogeneous cubic restricting to an irreducible binary cubic mod p
        # cannot have a rational factor. This gives a short independently
        # checkable certificate, rather than trusting a costly CAS factorization.
        rng = random.Random(i)
        cert = None
        prime = 101
        for trial in range(256):
            def kernel_vector():
                z = [rng.randrange(prime) for _ in range(m-1)]
                return [c2[-1] * a for a in z] + [-sum(c2[j] * z[j] for j in range(m-1))]
            v, w = kernel_vector(), kernel_vector()
            coeff = [triple(v,v,v), 3*triple(v,v,w), 3*triple(v,w,w), triple(w,w,w)]
            reduced = [a % prime for a in coeff]
            if reduced[0] and all(((reduced[0]*x+reduced[1])*x+reduced[2])*x % prime
                                 != (-reduced[3]) % prime for x in range(prime)):
                cert = dict(prime=prime, v=v, w=w, binary_coefficients=coeff,
                            reduced_coefficients=reduced, trials=trial+1)
                break
        outcomes[i] = dict(c2=c2, cubic_tensor=d, irreducibility_certificate=cert,
                           status="irreducible_over_Q" if cert else "not_excluded_by_this_test")
        print(i, outcomes[i]["status"], flush=True)
    result = dict(python=platform.python_version(), sympy=sp.__version__, input_sha256=hashes,
                  chosen_count=len(data), zero_euler=zero_euler, product_hodge_candidates=pairs,
                  candidate_results=outcomes)
    save("root_product_tests.json", result)
    print(json.dumps(dict(zero_euler=zero_euler, candidates=pairs)), flush=True)


def positive_c2():
    data, inventory, hashes = root_inputs()
    results, cached = {}, {}
    for count, i in enumerate(sorted(data), 1):
        key = tuple(map(tuple, data[i]["working_conf"]))
        if key not in cached:
            d, c2 = cubic_data(data[i])
            cs = list(zip(*key))
            ns = [sum(row)-1 for row in key]
            m = len(ns)
            eta3 = sum((n+1)*d[j][j][j] for j,n in enumerate(ns))
            eta3 -= sum(q[a]*q[b]*q[c]*d[a][b][c] for q in cs
                        for a in range(m) for b in range(m) for c in range(m))
            assert eta3 % 3 == 0
            cached[key] = (c2, eta3//3)
        c2, eta = cached[key]
        assert eta == inventory[i]["official_fields"]["Eta"]
        results[i] = dict(c2=c2, euler=eta)
        if count % 1000 == 0:
            print("root positivity", count, flush=True)
    summary = dict(count=len(results), smallest_pairing=min(min(x["c2"]) for x in results.values()),
                   zero_euler=[i for i,r in results.items() if r["euler"]==0],
                   nonpositive_c2=[i for i,r in results.items() if min(r["c2"])<=0])
    save("all_root_c2_and_euler.json", dict(input_sha256=hashes, summary=summary, results=results))
    print(json.dumps(summary), flush=True)


def square_zero():
    import numpy as np
    import sympy as sp
    product = json.loads((HERE / "root_product_tests.json").read_text())
    unfinished = {int(i):r for i,r in product["candidate_results"].items()
                  if r["irreducibility_certificate"] is None}
    expected_scope = set(product["product_hodge_candidates"]["4,8"])
    assert set(unfinished) <= expected_scope, "unresolved product types need a different argument"
    results = {}
    for i, r in unfinished.items():
        c2 = sp.Matrix(r["c2"])
        m = len(c2)
        ds = r["cubic_tensor"]
        B = sp.Matrix(m,m,lambda j,k:sum(ds[j][k]))
        pivot = next(j for j in range(m) if c2[j] != 0)
        other = [j for j in range(m) if j != pivot]
        v0 = sp.zeros(m,1)
        v0[pivot] = sp.Rational(24,c2[pivot])
        K = sp.zeros(m,m-1)
        for col,j in enumerate(other):
            K[j,col] = 1
            K[pivot,col] = -c2[j]/c2[pivot]
        H = -K.T*B*K
        minors = [H[:j,:j].det() for j in range(1,m)]
        assert all(a>0 for a in minors)
        inverse = H.inv()
        b = K.T*B*v0
        centre = inverse*b
        R = (v0.T*B*v0)[0] + (b.T*inverse*b)[0]
        bounds = []
        for j in range(m-1):
            alpha,beta = map(int,sp.fraction(centre[j]))
            a,bden = map(int,sp.fraction(R*inverse[j,j]))
            T = math.isqrt((beta*beta*a)//bden)
            lower = -((-alpha+T)//beta)
            upper = (alpha+T)//beta
            assert lower == int(sp.ceiling(sp.Rational(alpha-T,beta)))
            bounds.append((lower,upper))
        box_size = math.prod(b-a+1 for a,b in bounds)
        ci = np.array(list(c2),dtype=np.int64)
        Bi = np.array(B.tolist(),dtype=np.int64)
        Di = np.array(ds,dtype=np.int64)
        max_other = max(max(abs(a),abs(b)) for a,b in bounds)
        max_pivot = (24+sum(abs(int(ci[j]))*max_other for j in other))//abs(int(ci[pivot]))+1
        mv = max(max_other,max_pivot)
        assert m*m*max(abs(int(x)) for x in B)*mv*mv < 2**62
        assert m*m*max(abs(x) for layer in ds for row in layer for x in row)*mv*mv < 2**62
        points, boundary, isotropic = [], [], []
        stream = it.product(*(range(a,b+1) for a,b in bounds))
        while True:
            chunk = list(it.islice(stream,8192))
            if not chunk:
                break
            z = np.asarray(chunk,dtype=np.int64)
            numerator = 24-z@ci[other]
            ok = numerator % ci[pivot] == 0
            z,numerator = z[ok],numerator[ok]
            v = np.zeros((len(z),m),dtype=np.int64)
            v[:,other] = z
            v[:,pivot] = numerator//ci[pivot]
            q = np.einsum('bi,ij,bj->b',v,Bi,v)
            points.extend(v[q>=0].tolist())
            v = v[q==0]
            boundary.extend(v.tolist())
            sq = np.einsum('bi,ijk,bj->bk',v,Di,v)
            isotropic.extend(v[np.all(sq==0,axis=1)].tolist())
        # Recheck the small output with Python arbitrary-precision integers.
        for v in isotropic:
            assert sum(v[j]*int(c2[j]) for j in range(m)) == 24
            assert all(sum(v[a]*v[b]*ds[a][b][k] for a in range(m) for b in range(m))==0
                       for k in range(m))
        results[i] = dict(pivot=pivot, H=[[str(x) for x in row] for row in H.tolist()],
                          positive_leading_minors=list(map(str,minors)),
                          centre=list(map(str,centre)),R=str(R),bounds=bounds,box_size=box_size,
                          points=points,boundary=boundary,square_zero=isotropic,
                          counts=[len(points),len(boundary),len(isotropic)])
        print(i,box_size,results[i]["counts"],flush=True)
    save("square_zero_lattice_tests.json",dict(python=platform.python_version(),
         sympy=sp.__version__,numpy=np.__version__,results=results))


def root_background():
    data, inventory, hashes = root_inputs()
    certfile = ROOT / "e1_e2_direct_7820_20260920/e1_e2_certificates_7820.jsonl"
    if certfile.exists():
        known = {r["Num"]:r for r in map(json.loads,certfile.read_text().splitlines())}
        cert_sha=sha(certfile)
    else:
        snap=json.loads((HERE/"input_snapshot.json").read_text())
        known={r["Num"]:r for r in snap["direct_certificates"]}
        cert_sha=snap["direct_certificate_sha256"]
    direct = [i for i,r in inventory.items() if r["official_fields"]["KahlerPos_original"]]
    extended = sorted(set(data)-set(direct))
    assert len(direct)==4874 and len(extended)==2635
    for i in direct:
        assert known[i]["canonical_hash_working"]==data[i]["canonical_hash_working"]
        assert known[i]["E1_and_E2_certified"]
        assert all(r["vertical_line_top_chern_B_i"]!=0 for r in known[i]["row_witnesses"])
    definite = {}
    for ct,i in enumerate(extended,1):
        d,c = cubic_data(data[i]); m=len(c)
        B=[[sum(d[a][b]) for b in range(m)] for a in range(m)]
        p=min(range(m),key=lambda a:abs(c[a]))
        inds=[a for a in range(m) if a!=p]
        H=[[-(c[p]**2*B[a][b]-c[p]*c[b]*B[a][p]-c[p]*c[a]*B[p][b]+c[a]*c[b]*B[p][p])
            for b in inds] for a in inds]
        # Bareiss elimination: each diagonal pivot is a leading principal minor.
        A=[row[:] for row in H];prev=1;minors=[]
        for k in range(m-1):
            pivot=A[k][k];minors.append(pivot)
            assert pivot>0,(i,k,pivot)
            for a in range(k+1,m-1):
                for b in range(k+1,m-1):
                    num=pivot*A[a][b]-A[a][k]*A[k][b]
                    assert num%prev==0
                    A[a][b]=num//prev
            prev=pivot
        definite[i]=dict(c2=c,pivot=p,positive_leading_minors=minors)
        if ct%1000==0:print("definiteness",ct,flush=True)
    save("root_background_tests.json",dict(input_sha256=hashes,
        direct_certificate_sha256=cert_sha,direct_curve_certificates_checked=len(direct),
        note="Direct-class vertical-line numbers are checked against the existing certified file, not re-enumerated here. Extended-class definiteness is recomputed from the configurations.",
        extended_definiteness_recomputed=len(definite),extended_results=definite))
    print("direct certificates",len(direct),"extended fresh definiteness",len(definite),flush=True)

def additional_section():
    """Appendix D.3. Check the two-root parametrization and the fourth section."""
    import sympy as sp
    t0, t1, s0, s1, u0, u1 = sp.symbols("t0 t1 s0 s1 u0 u1")
    v = sp.Matrix([t1*s1, -(t0*s1 + t1*s0), t0*s0])
    quadratic = v[0]*u0**2 + v[1]*u0*u1 + v[2]*u1**2
    assert sp.expand(quadratic - (t1*u0 - t0*u1)*(s1*u0 - s0*u1)) == 0

    # For each projective t the map s -> v has rank two, including at s=t.
    M = v.jacobian([s0, s1])
    minors = [M.extract(pair, [0, 1]).det() for pair in it.combinations(range(3), 2)]
    assert minors == [t1**2, -t0*t1, t0**2]

    basis = [t0*s0, t0*s1, t1*s0, t1*s1]
    extra = t0*s1 - t1*s0
    sections = sp.Matrix([*v, extra])
    coeff = sp.Matrix([[f.coeff(m) for m in basis] for f in sections])
    assert coeff * sp.Matrix(basis) == sections
    assert coeff[:3, :].rank() == 3 and coeff.rank() == 4
    return dict(quadratic_factorization_verified=True, fibre_minors=list(map(str, minors)),
                basis=list(map(str, basis)), fourth_section=str(extra),
                section_matrix=[list(map(int, row)) for row in coeff.tolist()],
                coordinate_rank=coeff[:3, :].rank(), section_rank=coeff.rank())


def geometry_identities():
    """Exact calculations for the determinant constructions and additional section."""
    import sympy as sp
    if not __debug__:
        raise RuntimeError("Run without -O so that certificate checks are enabled.")
    section = additional_section()
    aa=sp.symbols('a0:2');bb=sp.symbols('b0:2')
    A=sp.Matrix(2,2,sp.symbols('A0:4'));B=sp.Matrix(2,2,sp.symbols('B0:4'))
    block=A.adjugate().row_join(B).col_join(sp.Matrix([[aa[0],aa[1],0,0],[0,0,bb[1],-bb[0]]]))
    assert sp.expand(block.det()-(sp.Matrix([aa])*A*B*sp.Matrix(bb))[0])==0
    l0,l1,r0,r1=sp.symbols('l0 l1 r0 r1')
    matrix3=sp.Matrix([[l0,l1,0],[0,aa[0],aa[1]],[r1,0,r0]])
    assert sp.expand(matrix3.det()-(l0*aa[0]*r0+l1*aa[1]*r1))==0
    t0,t1,L0,L1,L2=sp.symbols('t0 t1 L0 L1 L2')
    F1=sp.Matrix([[aa[0],aa[1],0],[t0,0,t1],[L0,L1,L2]])
    assert sp.expand(F1.det()-(-aa[0]*t1*L1-aa[1]*t0*L2+aa[1]*t1*L0))==0
    coeff=sp.Matrix(3,3,sp.symbols('P0:9'));lam=sp.Symbol('lambda')
    resultant=sp.Matrix([[0,1,0],[-1,0,0],[0,0,0]])
    polynomial=sp.Poly((coeff+lam*resultant).det(),lam)
    assert polynomial.coeff_monomial(lam**2)==coeff[2,2]
    # B(t)=-P02*t1+P12*t0, C(t)=-P20*t1+P21*t0.
    assert polynomial.coeff_monomial(lam).subs(coeff[2,2],0)==coeff[1,2]*coeff[2,0]-coeff[0,2]*coeff[2,1]
    save("geometry_identities.json",dict(python=platform.python_version(),sympy=sp.__version__,
         additional_section=section,
         four_by_four_determinant_identity=True,three_by_three_determinant_identity=True,
         F1_determinant_identity=True,bilinear_pencil_coefficients_verified=True))
    print("D.2 determinant calculations passed. D.3 root parametrization verified.",
          "Section ranks before and after adding the fourth section",
          section["coordinate_rank"], section["section_rank"], flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["cores", "roots", "positive-c2", "square-zero", "background", "geometry", "snapshot"])
    args = ap.parse_args()
    start = time.monotonic()
    if args.mode == "cores":
        marked(surfaces())
    elif args.mode == "roots":
        roots()
    elif args.mode == "positive-c2":
        positive_c2()
    elif args.mode == "square-zero":
        square_zero()
    elif args.mode == "background":
        root_background()
    elif args.mode == "geometry":
        geometry_identities()
    else:
        snapshot_inputs()
    print("elapsed_seconds", round(time.monotonic() - start, 3), flush=True)
