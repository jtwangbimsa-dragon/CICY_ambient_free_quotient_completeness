"""Expanded lookup tables. All labels here use the generator order, starting at 1."""
from collections import Counter, defaultdict
from pathlib import Path
import csv
import json
from sympy import Matrix

here = Path(__file__).resolve().parent


def table(name, header, rows):
    with (here/name).open('w', encoding='utf-8', newline='') as f:
        writer = csv.writer(f, lineterminator='\n')
        writer.writerow(header.split())
        writer.writerows(rows)


def compact(values):
    return json.dumps(values, separators=(',', ':'))


def register(raw, parent, top, reps, sizes, starts, sources, euler):
    def vertex(i):
        # Each digit describes one row, so the column order is preserved exactly.
        dims, *cols = raw[i].split('|')[1].split()
        return i, top(i), euler[i], dims, ' '.join(cols)
    assert len(parent) == 74254
    table('vertices.csv', 'matrix tree Euler dimensions columns',
          (vertex(i) for i in sorted(parent)))
    table('tree_index.csv', 'tree representative Euler size first_start starts start_matrices',
          ((t, reps[t], euler[t], sizes[t], min(ns, default=''), compact(ns),
            compact([starts[n] for n in ns]))
           for t in sorted(reps) for ns in [sorted(sources.get(t, []))]))
    all_counts = Counter(euler[t] for t in reps)
    compared = sum(all_counts[euler[t]] - 1 for t in sources)
    assert compared == 721343
    different = sum(t != reps[t] for t in reps if t not in sources)
    print('Ordered equal-Euler comparisons between different trees:', compared, flush=True)
    print('Trees with no start using a representative above the smallest label:', different, flush=True)


def cross(raw, reps, sources, sizes, vectors):
    # The row images of u are in the ordered basis of t. Reversing the roles
    # is an independent necessary test whenever both trees have a start.
    assert len(vectors) == 64
    assert all(t in sources and u in sources and (u,t) in vectors for t,u in vectors)
    rows = []
    det = Counter()
    mass = 0
    for (t,u), V in sorted(vectors.items()):
        M = Matrix(V)
        delta = int(M.det())
        assert abs(delta) == 1
        det[delta] += 1
        weight = len(sources[t]) * sizes[u]
        mass += weight
        rows.append((t,u,reps[t],reps[u],min(sources[t]),min(sources[u]),
                     weight,delta,compact(V)))
    assert mass == 797
    table('cross_tree_witnesses.csv', 'source target source_matrix target_matrix source_entry target_entry weight determinant target_rows_in_source_basis', rows)
    print('Directed pairs with independently tested reverse:', len(rows), 'weight:', mass,
          'determinants:', dict(det), flush=True)


def expand(raw, sizes, sources, matches, member_tree):
    from forest import canonical, pack, decode, records
    vertices = defaultdict(list)
    for m,t in member_tree.items():
        vertices[t].append(m)
    rows = []
    for t, ns in sources.items():
        for u in matches[t]:
            assert len(vertices[u]) == sizes[u]
            for n in ns:
                rows.extend((n, j, 'realized' if u==t else 'undecided', t,u,'')
                            for j in vertices[u])
    ten = list(records('../ten/classes.csv'))
    wanted = {}
    for record in ten:
        key = canonical(pack(json.loads(record['ambient dimensions']),
                             zip(*json.loads(record['rows']))))
        assert key not in wanted
        wanted[key] = (int(record['Num']),int(record['state']))
    assert len(wanted) == 35
    # A separate search handles the ten cases. Link every state to a label
    # in the 95,443-matrix universe, even when absent from the forest.
    shapes = {tuple(sorted(json.loads(rec['ambient dimensions']))) for rec in ten}
    for j in range(1, len(raw)):
        D,Q = decode(raw[j])
        if tuple(sorted(D)) not in shapes:
            continue
        key = canonical(pack(D,Q))
        if key in wanted:
            n,s = wanted.pop(key)
            rows.append((n,j,'realized','','',s))
    assert not wanted
    assert Counter(row[2] for row in rows) == {'realized':65297,'undecided':797}
    assert len({r[:2] for r in rows}) == len(rows)
    table('pairs.csv','Num matrix status source_tree target_tree ten_state', sorted(rows))
