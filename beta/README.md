# Computations by CICY number

The [results](entries.csv) use the original CICY number as the key. [Input data](../data/cicy_criteria_input_7820.jsonl) cover 7,820 numbers. The two classes below cover 7,509 of them.

## Chosen configurations

The [direct](../data/chosen_configurations/01_direct_class_4874.csv) and [extended](../data/chosen_configurations/02_extended_class_2635.csv) tables give the working matrices. The [programs](../code) check the conditions on divisor classes and sections. The [catalogues](catalogues) provide the examples used in the comparison.

Of the 4,874 direct entries, the [prime test](checks/extra/direct/direct_test.csv) excludes 4,501 throughout the deformation type and the [fixed-point test](checks/extra/direct/fixed_direct.csv) excludes another 299 in the chosen presentations. This leaves 74 entries with examples. The 2,635 extended entries have [Picard-action tests](checks/extra/picard/extended_e2chi.py), [prime tests](checks/extended_prime.py) and [indices](checks/indices.csv). Of these, 2,625 admit no nontrivial finite free action throughout their deformation type. The [ten exceptions](checks/ten) admit only the cyclic group of order three as a possible nontrivial freely acting group.

## Changes of presentation

| Paper | File label | Change |
| --- | --- | --- |
| (α) | `alpha` | Ineffective splitting or contraction |
| (β) | `zeta` | Surface of bidegree (2,1) |
| (γ) | `kappa` | Graph construction |
| (δ) | `eta` | Degree-six del Pezzo identity |

The file label `gamma` denotes the diagonal curve identity. To follow
the four changes in [changes.csv](checks/ten/changes.csv), start at state
0 of each entry and allow `kappa` in both directions. The two presentations
share a smooth member. For example, for 7800 the path 0 → 1 → 3 → 5 → 2
uses `alpha`, `zeta`, the reverse of the recorded `kappa` edge 5 → 3,
and `alpha`. This convention reaches all 13 states of 7800 and all 35
[matrices](checks/ten/classes.csv) across the ten entries.

For the direct class, the [enumeration](checks/direct) gives [counts](checks/direct/entry_counts.csv) and [paths](checks/direct/reachable.csv) for 20,001 pairs of a starting number and a reduced matrix. The table contains 14,387 distinct reduced matrices. The [surface rank test](../data/surface_rank) is independent of the path enumeration.

The [4,613 entries](../data/chosen_configurations/06_mixed_chains_isomorphism_4613.csv) without repeated projective-line rows admit isomorphism recovery. Of the [other 261](checks/coverage_261.csv), 239 have no nontrivial finite free action along the chains in the paper. For the remaining 22 the paper gives coverage up to free equivariant deformation. The extended class uses the index obstruction and the [35 target matrices and their tests](checks/ten).

## Reading the results

The first two claims in each row concern the chosen presentation. The existence field records examples or exclusions. The field every_free_action_ambient also applies when there is no nontrivial free action. The deformation field records an exclusion, a restriction to the group of order three, or an inconclusive test. The Oxford columns identify a catalogue example when available.

## Verification

From the repository root, `python3 -B beta/replay.py` verifies the checksums
and the distributed tables. Adding `--full` repeats the numerical searches,
including the [rational Picard check](../code/check_uniform_picard.py), and
checks the main certificate files against [their digests](core.sha256).
See the [instructions](../README.md) for dependencies. The code works on temporary copies. Keep Python assertions enabled.
