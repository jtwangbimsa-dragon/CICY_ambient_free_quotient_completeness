# Additional checks for Beta

Run `sh checks.sh` from this folder on a Unix-like system with Python 3.10 or later, NumPy and SymPy. The recorded run used Python 3.12.2, NumPy 1.26.4 and SymPy 1.14.0. Run with assertions enabled. The script works serially, limits numerical-library threads, and regenerates intermediate files. See verification.txt for the reference counts. Memory diagnostics vary by machine.

## Exclusions throughout the deformation type

The direct folder contains the 4,874 inputs and the permutation and prime tests. Running `python3 -B crosscheck.py` there needs only the standard library. It independently compares the intersection calculation with Koszul indices, generates all cubic and Chern-pairing permutations and checks every applicable prime. The file direct_test.csv gives the results per entry. Exactly 4,501 entries have no surviving prime. The other 373 require more information. For the 2,625 extended-class exclusions see ../indices.csv and ../check.py.

## Fixed points in the 172 additional chosen presentations

The inputs in picard/working_172.jsonl specify the original and chosen matrices for these entries. The shorter picard/open.jsonl supplies the corresponding working rows to the lattice calculation. The first stage checks agreement by number and matrix. All counts concern numbered entries. Positions in lists and permutations start at zero.

1. The E3 check and picard/prime.py recover E1, the section bounds and the possible prime-order lattice actions. The multidegrees in supports.json specify candidate curve witnesses. The stable-map counts are recalculated. See picard/results/lattice.csv for the route and counts per entry, and picard/results/screens.jsonl for the 4,082 surviving involutions.
2. In first, fixed.py computes the row projections and the possible fixed loci. The verifier checks 2,567 exclusions. The other 1,515 go to the next step.
3. In second, certify.py and verify.py test the surface projections, traces and residual fixed points. The 47 surface records and the matrices are in surfaces.jsonl and matrices.jsonl. The file summary.csv includes every entry, with the final number of surviving involutions in the last column.

These computations verify the finite parts of the arguments. The geometric steps are in Section 5 and Appendix D of the longer Beta. The fixed-point test uses the actual row maps on the chosen presentation. It supplies no exclusion on an arbitrary deformation.
