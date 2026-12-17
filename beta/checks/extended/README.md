# Extended-class entries and reachable matrices in Section 5.2

[The 2,635 entries](../../CICY_2635_status.csv) give two results for each list number. The first columns report the group restriction in Theorem 5.5 and the quotient Hodge numbers when a nontrivial action exists. The last columns count distinct reduced matrices, up to row and column permutations, that can be reached by identity chains as in Section 5. A chain may have length zero. The chosen matrix is counted for each entry.

The group restriction holds throughout the smooth projective deformation type. Theorem 5.6 gives equivariant isomorphism coverage whenever there is an ordinary CICY presentation, without requiring an identity chain. The 52 entries with undecided matrix pairs all have combined index gcd one. No nontrivial finite free action is possible for any of them.

## Verification

From this directory, run

    python3 -B check.py

Use Python 3.10 or later with assertions enabled, SymPy and a C++17 compiler supporting the overflow checks in Clang or GCC. CXX can specify the compiler executable. The calculation uses one process at a time for the numerical searches. It writes intermediate tables and the compiled matcher in a temporary directory. See [verification.txt](verification.txt) for the recorded output.

The inputs are [the chosen matrices](../02_extended_class_2635.csv), [the descent calculations](../indices.csv), [the ten-entry table](../ten/classes.csv) and the files in this directory. The tests in [the parent directory](../check.py) and [the ten-entry directory](../ten/run.py) reproduce the descent calculations and the 35 matrices separately. The generator and exact intersection routines are shared with [Section 5.1.3](../direct/README.md).

## Matrix calculations

1. The program regenerates the 95,443 reduced matrices of Section 5.1.3. The one-based labels in [starts.csv](starts.csv) refer to that generator order. The 2,625 entries with combined gcd one have 42 Euler characteristics, all negative. They leave 74,254 vertices. Nonzero Euler characteristic implies that the product of the columns is nonzero.
2. [trees.csv](trees.csv) records 67,361 edges. The program checks every move, including the diagonal eliminations and comparison up to permutations. For alpha, the number is the one-based deleted row and the verifier finds a set satisfying the dimension inequality of Section 5.1.3. The other moves are the graph embedding kappa from the (2,1) equation to the two bilinear equations, zeta from the (2,1) surface to its two rulings and eta from two planes to three projective lines. The arrows describe the matrix checks. Each edge needs a common smooth member. No conifold transition is used.
3. Each tree is labelled by its smallest vertex. The [representatives](representatives.csv) cover all 6,893 trees. The 2,625 starting entries belong to 2,217 of them. Each of these trees uses a chosen presentation with integral Picard basis as its representative. The other trees do not require such a basis.
4. Any connection between two trees by additional identities would put their representatives in the same smooth projective deformation type. For each starting representative, the program compares every representative of the same Euler characteristic. It enumerates the lattice points for the prescribed Chern pairings by exact rational completion of squares. It checks negative definiteness on the kernel of the pairing and imposes the mixed product conditions in the proof of Theorem 5.6. Target rows may repeat or be dependent. The matcher checks the entire cubic tensor. No arbitrary search radius is used.
5. The program verifies the matches within each starting tree and the [64 ordered pairs of different trees](other_trees.csv). For the latter it substitutes the resulting row vectors back into all Chern pairings and triple products using Python integers. A numerical match between different trees leaves reachability undecided.

The trees account for 65,262 pairs of an entry and a reduced matrix among the 2,625 entries. Each of 2,573 entries has a complete list. The 64 ordered matches involve 48 trees with 52 starting entries and give 797 undecided pairs. Including the other ten entries gives 65,297 realized pairs and complete lists for 2,583 entries. The program checks every count against the entry table. The geometric arguments are given in the manuscript.

## Reconstructing the pair list

[vertices.csv](vertices.csv) gives the vertex label, tree, Euler characteristic, dimensions and columns. Read the last two fields as text. Each digit represents a row, and spaces separate columns. [tree_index.csv](tree_index.csv) gives the size of each tree, the selected representative, the smallest starting CICY number, every starting CICY number and their corresponding matrix labels. The tree label is the smallest vertex in the tree.

For every tree with a start, take the chosen matrix of the smallest starting CICY number. For the other 4,676 trees use exactly the representative in [representatives.csv](representatives.csv). In 1,042 cases this differs from the tree label. The representative determines the numerical screen.

There are 721,343 ordered equal-Euler comparisons of distinct trees with a start on the source side. [cross_tree_witnesses.csv](cross_tree_witnesses.csv) supplies the 64 accepted assignments. Each vector is one target row in the ordered basis of the source vertex in [vertices.csv](vertices.csv). Both trees have starts in every surviving pair. The reverse assignment is checked separately using the other starting basis. All 64 ordered pairs survive this test. The weights equal the number of starts in the source tree times the number of vertices in the target tree.

[audit.py](audit.py) recomputes the Chow products by increasing degree, tests every witness, verifies the 33 negative and 31 positive unit determinants, and repeats the two tests for 4774 and 4846. The selected representatives fail in both directions. For example, using the five-row vertex 21408 in the 54-vertex tree of 4846 can instead give a one-way numerical match from 4774. This change illustrates why the representative table is part of the certificate.

[pairs.csv](pairs.csv) expands the verified tree membership and the surviving numerical comparisons. For the ten exceptional entries, the `ten_state` column points to [classes.csv](../ten/classes.csv), with states numbered from zero within each entry. [register.py](register.py) matches those 35 states to generator labels as well. In all there are 65,297 realized pairs and 797 undecided pairs. The latter have numerical matches only, with no path asserted.

The [full replay](../../README.md) runs both the complete comparison and this independent check. For just the positive assignments and the representative example, run `python3 -B audit.py` here.
