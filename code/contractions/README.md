# Ineffective contractions

These programs accompany §5.2.2 and Appendix D. The [input and certificate archive](../../data/contractions/inputs_and_certificates.zip) contains the chosen matrices, the finite lists and numerical certificates, and a separate path for each of the 2,635 extended-class entries.

| Calculation | Entry point | Result to check |
| --- | --- | --- |
| Enumerate the surface configurations and partitions, compute characteristic numbers and check polynomial identities | [audit_contractions.py](audit_contractions.py) | Fourteen candidate contraction types remain for `B₀ ≥ 2`. Appendix D.2 gives determinant constructions for eleven. Appendix D.3 excludes the other three. |
| Check the product-surface exclusions from the matrices by an independent calculation | [check_certificates.py](check_certificates.py) | 45 of the 50 candidates have a cubic irreducibility certificate. Each of the five remaining entries has eleven classes satisfying the square-zero test. |
| Follow the recorded contractions and check the graph presentations | [verify.py](verification/construction_chains/verify.py) · [check_extended_inputs.py](verification/construction_chains/check_extended_inputs.py) | The 2,635 chains use six types in 5,584 steps. The external Chow product is nonzero at every step, including all 144 steps for the 71 entries requiring graph embeddings. |

For each step the checker finds the unique minimal row set, matches its merged column, partition and unchanged internal columns to Appendix D.2 up to permutations, and multiplies the external divisor classes in the ambient Chow ring.

| Steps counted with multiplicity | (ii) | (v) | (vi) | (viii) | (x) | (xi) | Total |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| All recorded construction chains | 187 | 840 | 1,963 | 187 | 1,110 | 1,297 | 5,584 |
| Of these, chains for the 71 graph entries | 5 | 24 | 45 | 5 | 30 | 35 | 144 |

A separate enumeration starts from the 71 favourable matrices before graph embedding and follows every eligible row deletion. It finds 431 distinct labelled matrices and 737 choices of a matrix and a row, spanning nine D.2 types.

For Appendix D.3, the `geometry` calculation verifies the factorization of the binary quadratic and the rank of the map from the second root to the coefficient vector. In the four monomials of bidegree (1,1), adjoining `t₀s₁ − t₁s₀` to the three coordinates raises the rank from three to four. The geometric argument for pulling these sections back to the threefold is in the paper.

## Run the calculations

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
