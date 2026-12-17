# Appendix D by entry and by involution

[All 311 entries](chosen_311.csv) · [All 7,820 results in English](../entries.csv) · [Reproduction guide](../README.md)

These tests concern the chosen presentation. Of the 311 entries, 175 have no nontrivial finite free action and 136 have an example. Among the latter, 6502 satisfies the universal ambient statement, 67 have a counterexample, and 68 remain open for that statement.

## D.1. The 172 exclusions

Start with [involutions.csv](involutions.csv). Within each entry `number_within_entry` is the one-based index in the screened list. The other line references below count JSONL records from one. Matrix indices inside these JSON files start at zero.

| Field | Linked evidence |
| --- | --- |
| `screen_line` | [screens.jsonl](../checks/extra/picard/results/screens.jsonl) gives the entry, index and permutation of the vector pool. For each index i of the basis, its image is `pool[permutation[base[i]]]` from the [entry group file](../checks/extra/picard/results/groups). |
| `first_line` | [certificates.jsonl](../checks/extra/first/certificates.jsonl) contains the same permutation, the rows removed, the induced row action and the projected columns for the successful first tests. |
| `surface_line` | When the first proof is empty, [matrices.jsonl](../checks/extra/second/matrices.jsonl) supplies the surface matrix, trace and any residual fixed-point test. Join [surfaces.jsonl](../checks/extra/second/surfaces.jsonl) by Num. |
| `witness`, `surface_trace`, `b_u`, `top_intersection` | First proof type or surface trace. In the 39 trace-two cases the last two fields give the bound for the eliminated equation and the positive top intersection on the fixed component. |

The [lattice counts](../checks/extra/picard/results/lattice.csv) use 117 unit-index certificates, 44 further Riemann–Roch exclusions and 11 cases requiring 18 curve witnesses. From 513,512 lattice elements and 30,946 prime-order elements, 4,082 involutions reach the projection tests. The first three proof types have counts 218, 683 and 1,666. The remaining traces −2, 0 and 2 have counts 203, 1,273 and 39. Among the 39 residual tests, 27 have b(u) = 3 and 12 have b(u) = 1. The top intersection is 2 or 4. An involution may admit more than one witness. The counts use the specific witnesses in these files.

## D.2. Further lattice tests

[lattice_checks.csv](lattice_checks.csv) records the candidate counts. [lattice_checks.json](lattice_checks.json) contains the surviving matrices, with images as columns. For 3918, 3966 and 5252 the 32, 32 and 4 involutions have the common fibre description in the manuscript. For 6502, testing all nontrivial powers of the 11 nonidentity elements of the order-12 group leaves two inverse order-three row permutations.

## D.3. Reconstruction

The rows of [recovery.csv](recovery.csv) link 135 chosen entries to 78 sources with 245 steps. To follow a row, take the indicated one-based row and column selections of its working matrix. This gives `original_selected_conf` for the source in [atlas.jsonl](inputs/atlas.jsonl). The atlas contains the 311 entries and a separate control matrix for 7800.

Use [steps.csv](steps.csv) with `source` equal to the Oxford number. All row positions in this CSV are one-based **before that deletion**. Replace the incident columns by their sum with the deleted coordinate removed. Put the merged column first and preserve the order of the other columns. Finally select the rows and columns marked `to_OriginalConf` in [recovery.csv](recovery.csv). The result is the original matrix at the indicated [Oxford record](../catalogues/oxford.csv). For recovery of the smooth free member follow the inverse operations in reverse order.

The local type names ii, vi, viii, x and xi correspond in order to the five rows of the determinant table in D.3, with multiplicities 38, 63, 38, 34 and 72. [check.py](check.py) checks the blocks, degeneracy numbers and positivity of every external intersection. [paths.jsonl](inputs/paths.jsonl) gives zero-based internal paths and terminal permutations. [examples.jsonl](inputs/examples.jsonl) contains number, record, covering Hodge pair, SmallGroups ID and quotient Hodge pair.

The remaining positive entry, 5636, uses the [Bini–Favale order-five example](https://arxiv.org/abs/1104.0247). The code checks the product configuration. Its geometric interpretation and the smooth free example are inputs from the paper and cited work.

## D.4. Ambient obstructions

[chosen_311.csv](chosen_311.csv) gives in order the number, representative, existence, evidence, group, quotient h11, source and record, obstruction, dimension, partition signature, one-based rows and index. The `Index` test excludes ambient realization for 33 entries. The `Group` test excludes 27 Klein four actions and one cyclic action of order six. Six more fail the `Picard rank` test. [permutations.csv](permutations.csv) lists admissible row orbit counts for each source. `Undecided` there describes the permutation screen alone. D.2 settles 6502 independently.

[Independent checks](independent.py) recompute the 67 obstructions by Koszul indices and a cycle search and test the three further exclusions. The full replay also recomputes all D.1 certificates, compares the resulting [172-entry summary](../checks/extra/second/summary.csv) byte for byte and checks the individual links.
