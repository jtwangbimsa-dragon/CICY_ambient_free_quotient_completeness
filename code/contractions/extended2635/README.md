# All standard ineffective contraction sequences for the 2,635 extended-class entries

> This is an earlier, separate contraction calculation. Its section numbers,
> Appendix D references and move types are historical. The revised manuscript
> uses [the current Appendix D certificates](../../../beta/appendix_d) for the other 311 entries.

This independent numerical check accompanies the end of §5.2.2. Starting from the [2,635 chosen presentations](../../../data/chosen_configurations/02_extended_class_2635.csv), the two searches agree on all **781,624 nonempty sequences**. Every step has nonzero external Chow product and belongs to one of nine of the eleven types in Appendix D.2.

[Results by CICY number](../../../data/contractions/extended2635/summary_2635.csv) · [Counts by length](../../../data/contractions/extended2635/paths.json) · [Counts by type](../../../data/contractions/extended2635/closure.json) · [All records](../../../data/contractions/extended2635)

| Starting presentations | Matrices including starts | Candidate row deletions | Euler-preserving deletions | Nonempty sequences | Maximal sequences | Maximum length |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 2,635 chosen | 23,228 | 188,834 | 53,597 | 781,624 | 373,167 | 7 |
| 71 favourable, before graph embeddings | 431 | 2,653 | 737 | 1,365 | 734 | 4 |

Each sequence is specified by a CICY number and an ordered list of original row indices. We count all nonempty prefixes. A sequence is maximal if no further standard ineffective contraction is possible. Only original factors may be deleted. Matrices are counted once across all entries after sorting columns and keeping row order. A deletion is counted once per such matrix and current row. The 71 entries in the second line are also represented in the first line, so the totals should be read separately.

The [recorded construction chains](../../../data/contractions/extended2635/archive_replay.json) run from the favourable presentations to the Oxford matrices. Those 5,584 steps use only (ii), (v), (vi), (viii), (x) and (xi). Allowing all orders of contraction also gives (i), (iv) and (vii). This explains the distinction between six and nine types in §5.2.2.

## Reproduce the calculation

Run from the repository root with Python 3.10 or later, assertions enabled, and a C++17 compiler supporting signed overflow checks. The reference run used Python 3.12.2 and Apple Clang 21. No Python packages or network access are needed.

```sh
python3 -B code/contractions/extended2635/run.py
```

The driver runs the searches sequentially in an empty temporary directory, then compares all 20 computed files with the reference data. Large tables are stored in gzip format. The driver reads the original and favourable catalogues from the existing [input archive](../../../data/contractions/inputs_and_certificates.zip). See [catalogue sources](../../../data/PROVENANCE.md). It consults the recorded paths and earlier enumeration only after the two searches and the classification have finished.

To list the nonempty sequences for a single entry, use

```sh
python3 -B code/contractions/extended2635/list_chains.py 55 > chains55.csv
python3 -B code/contractions/extended2635/list_chains.py 4087 --favourable > chains4087F.csv
```

The second command starts before the graph embeddings. For the 2,564 entries without a graph embedding, the chosen and favourable matrices coincide.

## What is checked

1. [Koszul calculation](scan.cpp). At every reachable matrix try all rows with entries zero or one. Delete the row and sum the columns meeting it. Compute the topological Euler characteristic of the resulting configuration from the line bundle Euler indices $P(L)$ and continue exactly when it is unchanged. With $q_\alpha$ the columns, the Koszul resolution, Euler sequence and conormal sequence give

   $$P(L)=\sum_{A\subseteq\{1,\dots,k\}}(-1)^{|A|}\prod_i\binom{n_i+L_i-\sum_{\alpha\in A}q_{i\alpha}}{n_i},$$

   $$\chi_{\rm top}=2\left(\sum_i(n_i+1)P(J_i)-\sum_\alpha P(q_\alpha)\right).$$

   Binomial coefficients use the polynomial convention. If $L_i=0$, a nonzero term selects either all or none of the columns incident to row $i$. Finite differences recover the cubic tensor and $12P(J_i)-2J_i^3$ recovers the second Chern pairing. Each accepted edge is checked against restriction to the surviving rows.

2. [Starting cubic](cubic_search.py). Compute the intersection tensor once per starting matrix by multiplying the columns in the ambient Chow ring. Rebuild each intermediate matrix directly from its deleted set by identifying columns incident to each deleted row. For the proposed merged column $c$, follow the edge exactly when $c^3=0$ on the starting threefold. Agreement with the first calculation is checked over this finite dataset, including the rejected choices. Neither search uses the surface types or the earlier list of contractions to select edges.

3. [Local geometry](classify.py). Enumerate all row sets containing the support of $c$ with $d_I\leq3$. Their intersection must qualify and give $d_I=3$. Compute the surface intersection numbers and the external Chow product, and match the local data up to permutations with Appendices D.2 and D.3. The minimum sum of external curve degrees is 3 for the chosen matrices and 6 for the 71 additional starts. All observed blocks have $B_0=2$ or $3$.

4. [Paths](paths.py) and [labelled transitions](summarize.py). Compare ordered path counts from the two searches and check the actual row and column permutations to the Oxford matrices. Every favourable start reaches its Oxford matrix. All 5,584 recorded steps are replayed, including 144 before graph embeddings. For the 71 pairs, 498 pairs of states indexed by entry and deleted set have the same allowed rows and types. Applying the graph embeddings at each such state gives the corresponding chosen-side matrix.

5. [Coefficient maps](differential.py) and [minor verification](verify_minors.py). For each observed type, differentiate the determinant with respect to the coefficients of the matrix entries. Add the directions allowed by the unchanged equations. These are $Qa_0,Qa_1$ in (vii) and (viii), $Q$ in (x), and the resultant $\Delta$ in (xi), as in Appendix D.2. Type (x) is checked for both ranks two and three of $Q$. The ten nonzero maximal minors are recomputed with cofactors and rational elimination. They establish dominance for the indicated forms. Reconstruction on every special smooth member still uses the geometric argument in Appendix D.2.

6. [Comparison](compare_prior.py). Compare the candidate Euler differences with twice the degeneracy numbers in the previous calculation, then check each earlier state, edge, local block and ordered path. The historical records are restricted to the relevant starting entries and their descendants. Their internal matrix IDs belong to that calculation.

## Reading the records

The [data directory](../../../data/contractions/extended2635) uses C for chosen matrices and F for the 71 additional favourable starts. The per-entry totals in `paths.json` count a shared matrix once for each entry in which it occurs. The global totals in `closure.json` count it once overall. Totals in `labelled_checks.json` distinguish both the entry and the deleted set.

- `catalogue.jsonl.gz` contains chosen, favourable and Oxford matrices, marked C, F and X. `roots.txt` and `index.tsv` associate each start with a matrix key and ID.
- `numbers.tsv.gz` lists the ID, key, Euler characteristic, second Chern pairings and cubic tensor in lexicographic order for $i\leq j\leq k$. A key separates columns with dots and reads each column from top to bottom. `arrows.tsv.gz` gives source, zero-based row, target (−1 for rejection), proposed target Euler number and merged cube.
- `cubic_states.tsv.gz` gives entry, mode, original deleted rows, matrix key, candidate cubes (−1 where inapplicable) and restricted starting tensor. `cubic_counts.csv` contains independent path counts.
- `blocks.jsonl.gz` lists source ID, one-based row, target ID, type, minimal row set, number of qualifying sets, support size, external degrees on the surface rows, anticanonical square, external curve degrees, rows with $c^2J_i=0$, surface square of $c$, and $c^2J_i$ on all surviving rows. Row sets use the one-based numbering before deletion.
- `labelled_transitions.csv.gz` gives original row labels for every transition. `by_number.csv` gives counts per starting matrix, `Oxford_maps.jsonl` the permutations, and `replayed.csv` the individual steps on the recorded paths.
- `determinant_minors.json` contains exact coefficient vectors and minors. `minor_checks.json` records their independent verification. `previous/` holds the earlier state, path and degeneracy records for the separate comparison in `old_comparison.json`.
