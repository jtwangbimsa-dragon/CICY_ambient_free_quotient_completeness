# Checking the results by CICY number

Start with [entries.csv](entries.csv), keyed by the original CICY number. The first two matrix classes are [direct](checks/01_direct_class_4874.csv) and [extended](checks/02_extended_class_2635.csv). The remaining 311 entries appear in [Appendix D](appendix_d). The program checks all 7,820 working matrices against the [original and working configuration tables](../data/PROVENANCE.md).

## How to read a row

| Field | Interpretation |
| --- | --- |
| `free_action_on_some_member` | Existence of a nontrivial finite free action on some smooth member of the chosen presentation. |
| `every_free_action_ambient` | `yes` applies to every smooth member. It includes 7,600 exclusions and 85 positive cases. `counterexample` means a particular nonambient action exists. `open` leaves ambient realization undecided. |
| `obstruction_to_ambient` | For counterexamples, `row` is the fixed divisor index, `Klein` the commuting involution test, `order` the order-six test and `h11` the quotient Picard number. |
| `deformation_type_exclusion` | `excluded` is an exclusion throughout the smooth projective deformation type. `C3_only` is a restriction on nontrivial groups. `undecided_by_test` leaves the direct-class exclusion test inconclusive. `not_tested` indicates that Section 5 did not apply this test. |
| `identical_P1_pair` | Records whether a direct matrix has two identical projective-line rows. Blank for other classes. |
| `evidence` | Direct exclusion by the prime screen or the fixed-point test, extended exclusion by index, or the source of the example. D.1–D.3 point to the existence arguments in Appendix D. For the ambient statement on 6502 use D.2, and for the 67 obstructions use D.4. |
| `Oxford_Num`, `Oxford_record` | One example indexed by the number and the one-based position within that number in [oxford.csv](catalogues/oxford.csv). Entry 5636 uses Bini–Favale. |

For example, entry 395 uses record 1 of Oxford number 400. [recovery.csv](appendix_d/recovery.csv) gives the row and column permutations to use before and after the steps indexed by 400 in [steps.csv](appendix_d/steps.csv). Its quotient has Picard number 8. The admissible orbit counts are 6 and 7, giving the obstruction `h11`.

## Reproduction and expected results

Run these commands at the repository root after installing [requirements.txt](../requirements.txt). The reference checks use Python 3.12.2, NumPy 1.26.4, SymPy 1.14.0 and Apple Clang 21. Use a Unix-like environment and a C++17 compiler supporting unsigned 128-bit integers and signed overflow checks. Set `CXX` to a compiler executable if needed. Keep Python assertions enabled. Input and expected output files are all local.

```sh
python3 -B beta/replay.py
python3 -B beta/replay.py --full
```

[replay.py](replay.py) checks the root [SHA-256 manifest](../SHA256SUMS), copies just those files to a temporary directory and checks their hashes again after execution. The first command uses supplied tables. It reruns [the catalogue links](links.py), [the witness and classification checks](verify.py), and [the independent cross-tree checks](checks/extended/audit.py). It should end with `PASS table checks`.

The second command also executes the searches below, one at a time. The three larger core ledgers are regenerated locally and compared with [their digests](core.sha256). The finite Picard test for E2χ uses the stabilizer-chain code for the full extended class. The alternative single-matrix E2χ program in the repository root and the earlier exhaustive contraction study have separate entry points. Individual scripts may regenerate files in their own directories. Use a disposable copy when invoking them directly.

| Computation | Expected result |
| --- | --- |
| [Core criteria](../README.md) | E3 on 7,820 entries, 57,885 rows. Direct E1–E2 on 4,874. Extended integral E1 in batches of 2,200, 403 and 32. |
| [Extended E2χ](checks/extra/picard/extended_e2chi.py) | Among 1,929,082 lattice elements, 6,902 permute the rows, 1,179,594 fail Euler divisibility and 742,586 fail the remaining tests. [Counts by entry](checks/extra/picard/e2screen.jsonl) omit zero fields. |
| [Surface bound](../data/surface_rank) and [recorded chains](../code/contractions) | 50,219 qualifying supports, at most three zero rows. The 2,635 construction chains have 5,584 steps, including 144 before graph embeddings. |
| [Direct prime and fixed-point tests](checks/extra/direct) | 12,591 prime tests, 980 survivors on 373 entries. The degrees exclude 118 triples. The remaining 862 have 4,593 character distributions. Of these, 169 survive on 153 triples on the 74 entries with catalogue examples. |
| [Extended prime tests](checks/extended_prime.py) | 7,926 triples leave 22 on ten entries. [Combined indices](checks/indices.csv) give gcd one on the other 2,625. |
| [Appendix D](appendix_d) | 175 exclusions, 136 positive entries, 67 nonambient examples, 68 open ambient cases and one positive universal ambient case. |
| [Direct paths](checks/direct) | 95,443 reduced candidates. 23,608 numerical pairs, 3,607 excluded and 20,001 realized on 14,387 matrices. All big-row counts and Chern sums agree. |
| [Ten exceptional entries](checks/ten) | 35 matrices, including 13 for number 7800. Both search implementations agree. All ten complete recovery paths reach the corresponding original matrices. |
| [Extended trees](checks/extended) | 74,254 vertices, 67,361 edges, 6,893 trees, 64 ordered cross-tree matches. Overall 65,297 realized pairs and 797 undecided. |

A successful full run ends with `PASS full computation`. The [261 repeated-row entries](checks/coverage_261.csv) comprise 210 deformation-wide exclusions, another 29 chosen exclusions and 22 known positive entries. The full classification gives 220 positives, 7,685 universal ambient cases and 7,126 deformation-wide exclusions. The last number is 4,501 direct plus 2,625 extended.

## Scope

The input includes the published favourable ranks and [catalogued examples](catalogues). Smoothness and freeness of those examples are literature inputs. There is no separate claim of checking their Jacobian ideals here. A successful computation verifies finite statements under the geometric hypotheses and arguments of the paper. The calculations do not establish a count of distinct quotients or a formal proof of the full manuscript.
