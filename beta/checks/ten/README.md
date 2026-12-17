# Free quotients in the ten exceptional extended-class families

See Section 5.2 of the revised manuscript. The [ten chosen matrices](ten.csv) are taken from the [extended-class table](../../../data/chosen_configurations/02_extended_class_2635.csv). The [catalogue comparison](../../catalogues) verifies the original matrices against the same numbered entries in the [construction chains](../../../data/contractions/extended2635/summary_2635.csv).

For the existence proof, [recovery.csv](recovery.csv) gives ten complete paths, with 14 steps. It keeps the increasing order of original chosen-row numbers. The column `current_row` gives the position among the rows still present. At each step remove the incident columns and append their sum with the plane coordinate removed. The external degree is the product of the remaining columns restricted to the external factors, paired with the sum of their hyperplane classes. Each final record includes one-based row and column selections that turn `rows_after_step` into the original matrix with the same number. To carry a smooth free catalogue member back, apply the inverse permutations, then recover the planes in reverse order. The geometric recovery argument is in the paper.

[ten_chains.csv](../ten_chains.csv) and [reconstruction.csv](reconstruction.csv) retain all 22 nonempty ordered sequences, including proper prefixes. [links.py](../../links.py) compares them and checks the ten endpoints. The 35-state exhaustive search is a separate computation.

## Reproduce the finite checks

Run the following from this directory in an environment with Python 3.10 or newer and SymPy. The recorded run used Python 3.12.2 and SymPy 1.14.0. No network service, external table or computer algebra system beyond these libraries is needed. Assertions must remain enabled.

```
python3 -B run.py
```

The program uses one process at a time. It regenerates the tables in this directory and a local intermediate file called filt.tmp. The two inputs are ten.csv and oxford_ten.json. The recorded output is in verification.txt. SHA256SUMS covers the distributed files except itself.

## What the numbers mean

* universe.py generates connected nonnegative threefold matrices with the Calabi–Yau row sums after removing pure linear columns and pure bilinear diagonals between two projective lines. The 95,443 possibilities include matrices that need not admit a smooth threefold. allcores.py builds every path pattern of the compressed graph. burnside.py counts them independently by averaging over valency- and colour-preserving permutations. Distinct canonical incidence matrices are checked during generation.
* chow.py uses unbounded integers. It computes the triple tensor by multiplying the column forms, then the second Chern pairings and topological Euler characteristic by adjunction. In detail, twice the second Chern class is the sum of the squared column classes minus the sum of (n_i+1) times the squared row classes. Three times the Euler number is the integral of the sum of (n_i+1) times the cubed rows minus the sum of the cubed columns. The Euler test gives 12,799 matrices. Divisibility of the row pairings by six leaves 9,645. Two pairs of starting entries have the same Euler number. A matrix with a shared Euler number is tested against each such entry.
* rows.py parametrizes the integral affine hyperplane for each possible row pairing and enumerates its ellipsoid using a rational LDL decomposition. Its log groups numbers as (pairing, integral points before mixed tests, candidates left). rows.json records the candidate vector, cube and whether its square is nonzero. No primitivity assumption or coordinate cutoff is used.
* match.py matches the entire cubic tensor and row pairings using the same general nef cone for the starting and target rows. It permits repeated and dependent row classes. hits.jsonl gives one assignment to each surviving matrix. A core in this file consists of dimensions followed by columns. The assigned rows are vectors in the original ordered integral basis.
* independent.py checks the integral row sets again by eliminating a different coordinate and taking Schur complements over the integers. It repeats the tensor search with a separate implementation. Both computations use the same inputs and intersection formulas. Their agreement checks numerical implementation, with the geometry explained in Section 5.2.
* links.py compares the entire resulting set with a search starting at the ten chosen matrices and applying the displayed rules. The search revisits no reduced matrix and has no path-length bound. The exhaustive target argument does not rely on the choice of rules. The last four columns in the links log give the numerical count, the move count and the two set-difference counts. Both differences vanish for every entry.
* more.py verifies the index and orbit tests used for the ten exceptional entries, assuming the row-permutation theorem in Section 5.2. It checks both deletion orders where applicable, positivity of the external curve degree and the final match with the original configuration.

## Tables

| File | Meaning |
|---|---|
| ten.csv | Ten inputs, with chosen row order |
| summary.csv | Initial deletions, counts and move labels for each entry |
| classes.csv | The 35 reduced matrices, written by rows |
| changes.csv | Changes tested on these matrices, including moves that reduce to the same matrix |
| reconstruction.csv | One-based deletion paths, triples of projective lines and external degrees |
| quotients.csv | Quotient Hodge numbers |

States are numbered from 0 within each entry. State 0 is the chosen configuration up to column ordering. In the short form, dimensions precede the list of columns. Letters A, B, C and so on denote successive rows. A repeated letter records its multiplicity in that column. An edge L>R or R>L indicates a matrix substitution, without asserting that all smooth members transfer along that individual edge. For κ the graph construction sends the (2,1) presentation to the two bilinear equations. Only the shared smooth member is used when an edge is traversed in reverse. Alpha is filtered by the vanishing degeneracy number. Gamma is removed after every step.

The finite checks do not classify arbitrary complex structures lacking an ordinary product-projective CICY presentation. They do not replace the geometric arguments on projection, deformation, descent or the action on the three distinguished classes. This is a computational proof supplement, with no claim of Lean verification.
