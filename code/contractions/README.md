# Ineffective contractions

> This is an earlier, separate contraction calculation. Its section numbers,
> Appendix D references and move types are historical. The revised manuscript
> uses [the current Appendix D certificates](../../beta/appendix_d) for the other 311 entries.

These programs accompany §§5.2.2–5.2.3 and Appendix D. The [input and certificate archive](../../data/contractions/inputs_and_certificates.zip) contains the chosen matrices, the finite lists and numerical certificates, and a separate path for each of the 2,635 extended-class entries.

| Calculation | Entry point | Result to check |
| --- | --- | --- |
| Enumerate the surface configurations and partitions, compute characteristic numbers and check polynomial identities | [audit_contractions.py](audit_contractions.py) | Fourteen candidate contraction types remain for `B₀ ≥ 2`. Appendix D.2 gives determinant constructions for eleven. Appendix D.3 excludes the other three. |
| Check the product-surface exclusions from the matrices by an independent calculation | [check_certificates.py](check_certificates.py) | 45 of the 50 candidates for unequal, noncoprime degrees have a cubic irreducibility certificate. Each of the five remaining entries has eleven classes satisfying the square-zero test. |
| Follow the recorded contractions and check the graph presentations | [verify.py](verification/construction_chains/verify.py) · [check_extended_inputs.py](verification/construction_chains/check_extended_inputs.py) | The 2,635 chains use six types in 5,584 steps. The external Chow product is nonzero at every step, including all 144 steps for the 71 entries requiring graph embeddings. |

For each step the checker finds the unique minimal row set, matches its merged column, partition and unchanged internal columns to Appendix D.2 up to permutations, and multiplies the external divisor classes in the ambient Chow ring.

| Steps counted with multiplicity | (ii) | (v) | (vi) | (viii) | (x) | (xi) | Total |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| All recorded construction chains | 187 | 840 | 1,963 | 187 | 1,110 | 1,297 | 5,584 |
| Of these, chains for the 71 graph entries | 5 | 24 | 45 | 5 | 30 | 35 | 144 |

A separate enumeration starts from the 71 favourable matrices before graph embedding and follows every eligible row deletion. It finds 431 distinct labelled matrices and 737 choices of a matrix and a row, spanning nine D.2 types.

For Appendix D.3, the `geometry` calculation verifies the factorization of the binary quadratic and the rank of the map from the second root to the coefficient vector. In the four monomials of bidegree (1,1), adjoining `t₀s₁ − t₁s₀` to the three coordinates raises the rank from three to four. The geometric argument for pulling these sections back to the threefold is in the paper.

## The degree-two and degree-four identities

Run the [checker](identity_products.py) from the repository root with Python 3.10 or later. It reads the [certificates](../../data/contractions/identity_products.json), the two chosen-matrix tables and the archive directly. The default check uses only the standard library. To regenerate the file, add `--generate` with SymPy installed.

```bash
python3 code/contractions/identity_products.py
```

For each of the 7,509 starting entries the program checks the chosen matrix against the input snapshot and the Hodge numbers against the Oxford list. It matches (20 − d − e, 20 − d − e + de) for 2 ≤ e ≤ 9, including coprime pairs. This test asks whether the product presentation can occur. The 50-entry test above asks which products might admit a nontrivial finite free action. The two counts overlap.

| First degree | Second degree | Hodge matches | Of these, extended | Excluded by the cubic | Linear factor on the kernel |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 6 | 3 | 3 | 3 | 0 |
| 2 | 7 | 11 | 11 | 11 | 0 |
| 2 | 8 | 35 | 34 | 35 | 0 |
| 2 | 9 | 98 | 82 | 98 | 0 |
| 4 | 5 | 2 | 2 | 0 | 2 |
| 4 | 7 | 3 | 3 | 1 | 2 |
| 4 | 8 | 9 | 9 | 4 | 5 |
| 4 | 9 | 11 | 9 | 6 | 5 |

All omitted pairs have zero matches. The checker recomputes the triple products and the second Chern pairing from the matrix. Each term of a polynomial is stored as its integer coefficient followed by zero-based row indices. In the cubic the coefficient includes the multiplicity of the monomial.

* Each binary witness gives two integral vectors in the kernel of the Chern pairing. The four coefficients are ordered by descending power of the first variable. The restriction is nonzero at (1,0) and at each (x,1) modulo 101, so no rational linear factor can exist.
* Each remaining certificate gives an exact polynomial identity `scale * D = linear * quadratic + c2 * correction`. Both factors are nonzero polynomials in the first m − 1 variables and the last Chern coefficient is nonzero. Restricting to the kernel thus gives a genuine linear factor. This necessary condition alone does not establish a product presentation.

Entry 7233 supplies an actual degree-four example. Permuting the Oxford rows by [1,2,0,3] in zero-based order gives [[1,1],[1,1],[2,0],[0,3]], the right side of (θ) with external surface P². The checker also compares the endpoints of its recorded construction chain. The two degrees are 4 and 9, so divisibility excludes a nontrivial finite free action. The argument for all degree-four cases is in Appendix D.4.

## Run the contraction calculations

Use the [repository requirements](../../requirements.txt) for the enumeration. The independent certificate checker and the chain checker use the Python standard library. The reference run used Python 3.12.2, NumPy 1.26.4 and SymPy 1.14.0. Use Python's default mode so that assertions are enabled.

From the repository root, copy the programs to a working directory and unpack the inputs beside them.

```bash
mkdir -p reproduction_output
cp -R code/contractions reproduction_output/
python3 -m zipfile -e data/contractions/inputs_and_certificates.zip reproduction_output/contractions
cd reproduction_output/contractions
```

The archive includes the certificates, so both independent checks can run immediately.

```bash
python3 check_certificates.py
python3 verification/construction_chains/verify.py
```

To recompute the Appendix D results from the supplied input snapshot, run the following commands in the same directory. The `roots` calculation supplies the cubic tensors used by `square-zero`.

```bash
python3 audit_contractions.py cores
python3 audit_contractions.py roots
python3 audit_contractions.py positive-c2
python3 audit_contractions.py square-zero
python3 audit_contractions.py geometry
python3 audit_contractions.py background
```

The chain checker reads the Oxford and favourable catalogues, the published configuration records, and the individual paths in `verification/construction_chains/paths/`. It reads `PregraphMatrices.lean` as a table of matrices and recomputes the possible row deletions in Python. Original catalogue sources are listed in [data provenance](../../data/PROVENANCE.md).
