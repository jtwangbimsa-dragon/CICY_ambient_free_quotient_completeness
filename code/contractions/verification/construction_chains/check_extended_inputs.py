"""Independent reconstruction of the 2,635 recorded split and graph paths."""
import ast
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import re
import sys


HERE = Path(__file__).resolve().parent
CONTRACTIONS = HERE.parents[1]
sys.path.insert(0, str(CONTRACTIONS))
from audit_contractions import canonical, chow_product

DATA = HERE / "data"
CATALOGUES = HERE / "catalogues"
PATHS = HERE / "paths"


def parse_matrix(value):
    return json.loads(value.replace("{", "[").replace("}", "]"))


def published_matrices():
    oxford = CATALOGUES / "oxford_cicylist.txt"
    parts = re.split(r"(?m)^Num\s*:\s*(\d+)\s*$", oxford.read_text())[1:]
    original = {int(n): [parse_matrix(x) for x in block.splitlines() if x.startswith("{")]
                for n, block in zip(parts[::2], parts[1::2])}
    vt = CATALOGUES / "vt_favourcicylist.m"
    blocks = re.split(r"\bNum\s*->\s*(\d+)", vt.read_text())[1:]
    selected = {int(n): parse_matrix(re.search(r"\bConf\s*->\s*(\{\{[^;]*?\}\})", block)[1])
                for n, block in zip(blocks[::2], blocks[1::2])}
    assert len(original) == len(selected) == 7890
    return original, selected


def release_table(path):
    records = {}
    for line in path.read_text().splitlines():
        m = re.match(r"\s*(\d+)-><\|", line)
        if not m:
            continue
        n = int(m[1])
        assert n not in records
        def field(name):
            return parse_matrix(re.search('"' + name + r'"->(\{\{[\d,{}]+\}\})', line)[1])
        records[n] = (field("OriginalConf"), field("WorkingConf"),
                      re.search(r'"WorkingSource"->"([^"]+)"', line)[1],
                      re.search(r'"GraphEmbedded"->(True|False)', line)[1] == "True")
    assert len(records) == 7509
    return records


def schur_terms(active):
    pairs = list(combinations(active, 2))
    a = Counter(tuple(sorted(i + j)) for i in pairs for j in pairs)
    b = Counter(tuple(sorted((i,) + j)) for i in active for j in combinations(active, 3))
    assert all(a[k] >= v for k, v in b.items())
    return a - b


# Appendix D.2, in manuscript order. Each letter stands for one unit of
# degree on its row, e.g. "ta" denotes t+a. Keep the split parts separate
# from the unchanged internal columns, even if two degrees coincide.
#             (split parts,         unchanged columns)
D2 = {
    "i":     (("ta", "tb"),         ()),
    "ii":    (("t", "a", "tb"),     ()),
    "iii":   (("t", "t", "a", "b"), ()),
    "iv":    (("z", "za"),          ()),
    "v":     (("z", "z", "a"),      ()),
    "vi":    (("t", "a", "b"),      ()),
    "vii":   (("z", "ta"),          ("zt",)),
    "viii":  (("z", "t", "a"),      ("zt",)),
    "ix":    (("w", "w"),           ()),
    "x":     (("x", "y"),           ("xy",)),
    "xi":    (("x", "y"),           ("xt", "yt")),
}


def reconstruction_types():
    """Match the eleven displayed partitions to the D.1 enumeration."""
    dimension = dict(t=1, a=1, b=1, x=2, y=2, z=2, w=3)
    types = {}
    for label, (split, unchanged) in D2.items():
        rows = sorted(set("".join(split + unchanged)))
        ns = [dimension[r] for r in rows]
        parts = [[u.count(r) for r in rows] for u in split]
        Q = [[q.count(r) for r in rows] for q in unchanged]
        c = list(map(sum, zip(*parts)))
        b = [n + 1 - c[i] - sum(q[i] for q in Q) for i, n in enumerate(ns)]
        key = canonical(ns, b, Q, c, parts)
        assert key not in types
        types[key] = label
    records = json.loads((CONTRACTIONS / "marked_partitions.json").read_text())["final"]
    candidates = {canonical(r["ns"], r["b"], r["Q"], r["p"], r["parts"]) for r in records}
    assert len(candidates) == len(records) == 14 and len(types) == 11
    assert types.keys() <= candidates
    return types


def classify_step(q, kept, active, new, types):
    """Check the minimal surface, the external curve class and the D.2 type."""
    ns = [sum(row) - 1 for row in new]
    merged, *unchanged = zip(*new)
    rows = set(range(len(ns)))

    def support(column):
        return {i for i, d in enumerate(column) if d}

    # Search supersets of supp(c) in increasing size. Only supersets of
    # already qualified blocks can be skipped when testing uniqueness.
    required = support(merged)
    optional = sorted(rows - required)
    supports = [support(qj) for qj in unchanged]
    minimal = []
    for size in range(len(optional) + 1):
        for extra in combinations(optional, size):
            I = required.union(extra)
            if any(J <= I for J in minimal):
                continue
            d = sum(ns[i] for i in I) - sum(s <= I for s in supports)
            if d <= 3:
                assert d == 3, (new, I, d)
                minimal.append(I)
    assert len(minimal) == 1, (new, minimal)
    I = minimal[0]
    inside, outside = sorted(I), sorted(rows - I)
    internal = [col for col, s in zip(unchanged, supports) if s <= I]
    external = [col for col, s in zip(unchanged, supports) if not s <= I]
    ext_ns = [ns[i] for i in outside]
    ext_cols = [[col[i] for i in outside] for col in external]
    assert sum(ext_ns) == len(ext_cols) + 1
    assert chow_product(ext_ns, ext_cols), ("zero external Chow product", new, I)

    b = [sum(col[i] for col in external) for i in inside]
    Q = [[col[i] for i in inside] for col in internal]
    c = [merged[i] for i in inside]
    parts = [[q[kept[i]][j] for i in inside] for j in active]
    assert all(map(any, parts)) and list(map(sum, zip(*parts))) == c
    key = canonical([ns[i] for i in inside], b, Q, c, parts)
    assert key in types, ("no D.2 reconstruction", key)
    return types[key]


def validate_step(q, step):
    i = step["row_zero_based"]
    assert 0 <= i < len(q) and all(len(row) == len(q[0]) for row in q)
    kept = [j for j in range(len(q)) if j != i]
    active = [j for j, a in enumerate(q[i]) if a]
    outside = [j for j, a in enumerate(q[i]) if not a]
    assert len(active) >= 2 and all(q[i][j] == 1 for j in active)
    assert step["selected_columns"] == active and step["outside_columns"] == outside
    assert step["other_rows"] == kept
    capacity = [sum(q[j]) - 1 for j in kept]
    assert sum(capacity) == len(outside) + 4
    terms = schur_terms(active)
    witnesses = step["schur_hall_witnesses"]
    assert len(witnesses) == len(terms)
    for w in witnesses:
        term = tuple(w["schur_columns"])
        assert terms.pop(term) == w["multiplicity"]
        factors = outside + list(term)
        labels = w["hall"]["factor_indices"]
        assert len(labels) == len(set(labels)) and all(0 <= j < len(factors) for j in labels)
        used = {h for h, k in enumerate(kept) if any(q[k][factors[j]] for j in labels)}
        assert sum(capacity[h] for h in used) < len(labels)
    assert not terms
    new = [[sum(q[k][j] for j in active)] + [q[k][j] for j in outside] for k in kept]
    assert new == step["matrix_after"]
    return new, len(active) - 1, len(witnesses)


def check_graph(row):
    source = row["original_selected_conf"]
    columns = list(map(list, zip(*source)))
    metadata = row["obstruction_mappings"]
    mappings = {m["original_column_index_1based"] - 1: m for m in metadata}
    assert len(mappings) == len(metadata)
    src_rows = {m["p1_row_index_1based"] - 1 for m in metadata}
    tgt_rows = {m["target_row_index_1based"] - 1 for m in metadata}
    assert src_rows.isdisjoint(tgt_rows)
    for k in range(len(mappings) + 1):
        for subset in combinations(mappings, k):
            working = []
            dims = [sum(q) - 1 for q in source]
            for c, col in enumerate(columns):
                if c not in subset:
                    working.append(col)
                    continue
                m = mappings[c]
                r, t = m["p1_row_index_1based"] - 1, m["target_row_index_1based"] - 1
                assert dims[r] == 1
                assert col == m["old_multidegree"] == [2 * (j == r) + (j == t) for j in range(len(col))]
                linear = [int(j in (r, t)) for j in range(len(col))]
                assert m["replacement_multidegrees"] == [linear, linear]
                if len(subset) == len(mappings):
                    assert m["replacement_working_column_indices_1based"] == [len(working) + 1, len(working) + 2]
                working.extend([linear, linear])
                dims[t] += 1
            Q = list(map(list, zip(*working)))
            assert [sum(q) - 1 for q in Q] == dims
            assert sum(dims) - len(working) == 3
            if len(subset) == len(mappings):
                assert Q == row["working_conf"] and dims == row["working_ambient_dimensions"]


def fills_product(monomial, available, q):
    slots = [i for i in available for _ in range(sum(q[i]) - 1)]
    assert len(slots) == len(monomial)
    choices = [[k for k, r in enumerate(slots) if q[r][j]] for j in monomial]
    owner = {}
    def augment(factor, visited):
        for k in choices[factor]:
            if k in visited:
                continue
            visited.add(k)
            if k not in owner or augment(owner[k], visited):
                owner[k] = factor
                return True
        return False
    return all(augment(f, set()) for f in range(len(monomial)))


def verify_closure(source, seeds, types):
    def as_state(matrix):
        return tuple(sorted(zip(*matrix)))
    def digits(value, count):
        assert value < 16 ** count
        return tuple(value // 16**j % 16 for j in range(count))
    declared = {}
    for i, rs, ds, cols in re.findall(r"^def m(\d+) : Config := ⟨(\d+),(\d+),(\[[\d,]+\])⟩$", source, re.M):
        n = int(rs)
        state = tuple(sorted(digits(c, n) for c in ast.literal_eval(cols)))
        assert [sum(row) - 1 for row in zip(*state)] == list(digits(int(ds), n))
        declared[int(i)] = state
    proof_edges = {}
    for i, proof in re.findall(r"^def w(\d+) : List Observation := \[(.*)\]$", source, re.M):
        s = declared[int(i)]
        entries = proof.split(",")
        assert len(entries) == len(s[0])
        for r, obs in enumerate(entries):
            if obs.startswith(".g "):
                child = re.fullmatch(r"\.g \d+ \d+ \d+ m(\d+)", obs)
                proof_edges[s, r] = declared[int(child[1])]
    # Enumerate exact zero Schur coefficient edges on literal matrices, independently of the witnesses.
    todo = [as_state(q) for _, q in seeds.values()]
    reached = set()
    edges = {}
    closure_types = Counter()
    while todo:
        s = todo.pop()
        if s in reached:
            continue
        reached.add(s)
        q = list(zip(*s))
        for i, row in enumerate(q):
            if max(row) != 1 or sum(row) < 2:
                continue
            kept = [r for r in range(len(q)) if r != i]
            active = [j for j, x in enumerate(row) if x]
            outside = [j for j, x in enumerate(row) if not x]
            if any(fills_product(outside + list(m), kept, q) for m in schur_terms(active)):
                continue
            child = [[sum(q[r][j] for j in active)] + [q[r][j] for j in outside] for r in kept]
            closure_types[classify_step(q, kept, active, child, types)] += 1
            edges[s, i] = as_state(child)
            todo.append(edges[s, i])
    assert len(declared) == len(set(declared.values())) and set(declared.values()) == reached
    assert proof_edges == edges
    return len(reached), len(edges), closure_types


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so that certificate checks are enabled.")
    types = reconstruction_types()
    path_types, graph_types = Counter(), Counter()
    cohort = json.loads((DATA / "extended_2635_nums.json").read_text())
    nums = sorted(set(cohort["nums"]))
    assert len(nums) == len(cohort["nums"]) == cohort["count"] == 2635
    original, selected = published_matrices()
    inputs = [json.loads(line) for line in (DATA / "cicy_criteria_input_7820.jsonl").read_text().splitlines()]
    inputs = {r["Num"]: r for r in inputs}
    assert len(inputs) == 7820
    release = release_table(DATA / "cicy_certified_7509_original_and_working_confs.wl")
    assert set(nums) == {n for n, (_, _, src, _) in release.items() if src == "FavourConf"}
    counts, edges, dimensions, schur, depths = (Counter() for _ in range(5))
    all_paths = sha256()
    double = []
    gr = {}
    for n in nums:
        r = inputs[n]
        assert r["source"] == "FavourConf" and r["original_selected_conf"] == selected[n]
        assert r["original_ambient_dimensions"] == [sum(row) - 1 for row in selected[n]]
        assert len(original[n]) < r["official_fields"]["H11"] == len(selected[n])
        ngraph = len(r["obstruction_mappings"])
        assert release[n] == (original[n], r["working_conf"], r["source"], bool(ngraph))
        assert r["presentation_relation"] == ("scheme_isomorphic_graph_embedding" if ngraph else "identical_presentation")
        check_graph(r)
        counts[ngraph] += 1
        if ngraph:
            gr[n] = (r["original_ambient_dimensions"], selected[n])
        if ngraph == 2:
            double.append(n)
        path = PATHS / f"Num{n:04d}.json"
        raw = path.read_bytes()
        all_paths.update(f"{n} {sha256(raw).hexdigest()}\n".encode())
        p = json.loads(raw)
        assert p["Num"] == n and p["selected"] == selected[n] and p["original"] == original[n]
        state = selected[n]
        for step in p["steps"]:
            before = state
            state, dim, terms = validate_step(state, step)
            label = classify_step(before, step["other_rows"], step["selected_columns"], state, types)
            path_types[label] += 1
            if ngraph:
                graph_types[label] += 1
            edges[bool(ngraph)] += 1
            dimensions[dim] += 1
            schur[bool(ngraph)] += terms
        depths[len(p["steps"])] += 1
        order = p["terminal_permutation"]
        i, j = order["rows_current_to_original"], order["columns_current_to_original"]
        assert sorted(i) == list(range(len(original[n]))) and sorted(j) == list(range(len(original[n][0])))
        assert state == [[original[n][a][b] for b in j] for a in i]

    # The 71 literal Lean records are identified by their matrix entries, dimensions, and source number.
    source = (HERE / "PregraphMatrices.lean").read_text()
    regex = r"^def input(\d+) : Raw := ⟨(\d+),(\[[\d,]+\]),(\[\[[\d,\[\]]+\]\])⟩$"
    literal = {}
    for name, key, ds, q in re.findall(regex, source, re.M):
        n = int(key)
        assert n not in literal and name == key
        literal[n] = ast.literal_eval(ds), ast.literal_eval(q)
    assert literal == gr, (len(literal), sorted(set(gr) - set(literal)))
    members = re.search(r"^def entries : List Raw := \[([^\n]+)\]$", source, re.M)[1].split(",")
    assert members == [f"input{n}" for n in sorted(gr)]
    states, zero, closure_types = verify_closure(source, gr, types)
    assert len(gr) == 71 and double == [4087, 5150]
    assert sum(path_types.values()) == 5584 and len(path_types) == 6
    assert sum(graph_types.values()) == edges[True] == 144
    assert (states, zero) == (431, 737)

    def frequency(counts):
        return " ".join(f"({t}) {counts[t]}" for t in D2 if counts[t])

    print(f"{len(nums)} recorded chains, {sum(path_types.values())} steps, "
          f"{len(path_types)} D.2 types — {frequency(path_types)}")
    print(f"Subset for the {len(gr)} graph entries, {sum(graph_types.values())} steps "
          f"— {frequency(graph_types)}")
    print(f"Nonzero external Chow products on {sum(path_types.values())} recorded steps, "
          f"including {sum(graph_types.values())}/{edges[True]} steps before graph embeddings")
    print("Pregraph closure matrices and zero Schur coefficient edges", states, zero)
    print(f"Separate pregraph closure, {len(closure_types)} D.2 types — {frequency(closure_types)}")
    print("Graph counts", sorted(counts.items()), "double graph entries", double)
    print("Contraction steps, by whether graph follows", sorted(edges.items()))
    print("Steps by deleted dimension", sorted(dimensions.items()))
    print("Verified Schur support terms, by whether graph follows", sorted(schur.items()))
    print("Path lengths", sorted(depths.items()))
    print("Ordered path inventory SHA-256", all_paths.hexdigest())
    print("71 pregraph Lean matrices match VT and release JSON exactly.")


if __name__ == "__main__":
    main()
