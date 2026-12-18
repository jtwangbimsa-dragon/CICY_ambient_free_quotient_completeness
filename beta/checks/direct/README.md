# Reduced matrices along identity chains, Section 5.1.3

For a CICY number, start with [the counts](entry_counts.csv) and filter [the matrices and paths](reachable.csv) by Num. The same chosen matrix can represent several list entries. All counts of pairs distinguish these entries. Each path starts with the chosen matrix up to permutations. The path of length zero is included.

## Reading the tables

- [entry_counts.csv](entry_counts.csv) gives the 4,874 entries, their starting labels, and the numbers of numerical candidates, excluded pairs and reachable matrices for each entry. The last column counts reachable matrices for which the multiset of ambient dimensions at least four differs from that at the start.
- [reachable.csv](reachable.csv) gives all 20,001 pairs, the ambient dimensions and degree matrix of each target, and one path to it. The last column gives consecutive matrix labels and moves. For example, entry 7886 has a graph return from 95361 to 94165. The ambient dimensions change from 1 and 5 to 1 and 4, up to row permutations. A total of 8,574 pairs across 494 entries change the multiset of dimensions at least four.
- [targets.csv](targets.csv) gives the 14,387 distinct targets. Matrices are given by rows with the corresponding ambient dimensions in the same order. Internal labels start at one and refer to the generator order in allcores.py. They are separate from the Oxford CICY numbers.
- [pairs.csv](pairs.csv) includes all 23,608 pairs that pass the numerical tests. The normal_root_label is the starting matrix reached by tracing the target back along the tree in [edges.csv](edges.csv). If this differs from start_label, the two roots are incompatible by Appendix C.5. There are 3,607 such pairs. A target can be excluded for one entry and reachable for another. For example, target 17438 is excluded for 7447 and reachable for 7487.
- [big_rows.csv](big_rows.csv) records the number of positive row cubes and the total second Chern pairing of those rows on both sides of every numerical pair. These two quantities are computed directly from the two matrices. The verification uses all 23,608 pairs, including all 3,607 pairs later excluded by normalization.
- [edges.csv](edges.csv) gives the 9,772 edges linking the targets to 4,615 distinct roots. A path from the root follows parent to child. To verify an edge, apply the operation below to the parent when reverse is false and to the child when reverse is true. Compare matrices up to row and column permutations. Row indices in first and second start at zero.

| Operation | Rule | first | second | Edges |
|---|---|---|---|---:|
| alpha | Delete a row and merge its incidence columns | Row to delete | Bit mask for I in the surviving row order, with the lowest bit for row zero | 8,942 |
| zeta | Replace the (2,1) surface by its two rulings | Projective line | Projective plane | 275 |
| kappa | Replace a (2,1) column with two (1,1) columns and enlarge the target factor | Projective line | Factor to enlarge | 555 |

These are paths of configurations sharing smooth members with compatible divisor markings. The arrows in the table describe how to check the matrix operation. Traversing an edge in either direction only uses the existence of a common smooth member. No conifold transition is included. The result classifies the possible reduced matrices. It does not assert that a prescribed map factors into the recorded moves or that every complex structure in the deformation type occurs on a chain.

## Reproducing the computation

The [input](../../../data/chosen_configurations/01_direct_class_4874.csv) comes from the direct table. From beta/checks/direct run

    python3 -B check.py

Use Python 3.10 or later with assertions enabled and a C++17 compiler supporting unsigned 128-bit integers, such as Clang or GCC. Set CXX to the compiler executable if needed. The standard Python library suffices. Temporary files are removed on completion. [verification.txt](verification.txt) records the expected counts. To check the two equalities on the supplied numerical pairs without any paths or normalization labels, run

    python3 -B check.py --big-rows

To check the equalities and the path tables while skipping regeneration of the full matrix list, run

    python3 -B check.py --paths

The full run generates the connected reduced matrices directly from the row sums and dimension condition. The count includes 95,443 matrices before any smoothness test. The independent Burnside count first includes disconnected graphs and then subtracts the disconnected cases for excess four and six. Row and column permutations are handled by colour refinement and individualization, a standard method described in [Practical graph isomorphism, II](https://arxiv.org/abs/1301.1493).

For each matrix chow.py computes the triple intersections, second Chern pairings and Euler characteristic in the ambient Chow ring. The 65 Euler values of the starting entries leave 68,405 target matrices and 13,358,105 pairs. For each pair scan.cpp tests all assignments of a single original generator or a sum of two, allowing repetition. It checks full support, equality of the Chern pairings and every triple product. With nonnegative triples and full support, a candidate row has a nonzero square pairing with some starting row precisely when it does with some assigned row. This permits an early test using a row's self-cube, square and Chern pairing. The search stops at the first assignment for each pair. It compares the entire resulting set of pairs with pairs.csv.

Every vertex has positive degree against the cube of the sum of ambient hyperplanes. For each alpha edge the program checks the strict dimension inequality in Section 5.1.3 using the recorded subset. For each of the 102 unordered pairs of distinct roots, it compares both the canonical matrices and the sum over columns of the cubes of the column weights, where column q has weight sum_i (n_i q_i + 12 q_i^2). Different weights suffice to separate the roots here. The proof of the normalization property is in Appendix C.5 of the manuscript.
