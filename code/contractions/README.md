# Ineffective contractions

These programs accompany §5.2.2 and Appendix E. The [input and certificate archive](../../data/contractions/inputs_and_certificates.zip) contains the chosen matrices, the finite lists and numerical certificates, and a separate path for each of the 2,635 extended-class entries.

| Calculation | Entry point | Result to check |
| --- | --- | --- |
| Enumerate the auxiliary surface configurations and merged-column partitions, compute characteristic numbers and check the determinant identities | [audit_contractions.py](audit_contractions.py) | Fourteen candidate contraction types remain for `B₀ ≥ 2`. The paper gives determinant constructions for eleven and excludes the other three. |
| Check the product-surface exclusions from the matrices by an independent calculation | [check_certificates.py](check_certificates.py) | 45 of the 50 candidates have a cubic irreducibility certificate. Each of the five remaining entries has eleven classes satisfying the square-zero test. |
| Follow the recorded contractions from each favourable matrix to its original matrix and check the graph presentations | [verify.py](verification/construction_chains/verify.py) · [check_extended_inputs.py](verification/construction_chains/check_extended_inputs.py) | 2,635 entries and 5,584 contraction steps. For the 71 graph cases, the separate check starting before the graph embeddings finds 431 matrices and 737 choices of a matrix and a row. |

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

To recompute the Appendix E results from the supplied input snapshot, run the following commands in the same directory. The `roots` calculation supplies the cubic tensors used by `square-zero`.

```bash
python3 audit_contractions.py cores
python3 audit_contractions.py roots
python3 audit_contractions.py positive-c2
python3 audit_contractions.py square-zero
python3 audit_contractions.py geometry
python3 audit_contractions.py background
```

The chain checker reads the Oxford and favourable catalogues, the published configuration records, and the individual paths in `verification/construction_chains/paths/`. It reads `PregraphMatrices.lean` as a table of matrices and recomputes the possible row deletions in Python. Original catalogue sources are listed in [data provenance](../../data/PROVENANCE.md).
