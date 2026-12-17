# Catalogue comparison

The following are compact numerical extracts. The field `record` counts from one within the source number. A matrix digest is SHA-256 of the UTF-8 JSON array of rows without spaces or a final newline. The full original and working matrices are in [the configuration inventory](../../data/PROVENANCE.md).

| Extract | Source and selection |
| --- | --- |
| [oxford.csv](oxford.csv) | [Oxford CicyQuotients](https://www-thphys.physics.ox.ac.uk/projects/CalabiYau/CicyQuotients/cicyquotients.m) with the actions of [Braun](https://arxiv.org/abs/1003.3235) and quotient Hodge data of [Constantin, Gray and Lukas](https://arxiv.org/abs/1607.01830). All 1,695 records on 195 numbers. The matrix is the original configuration. |
| [gray_wang.csv](gray_wang.csv) | `CyclicSymData.m` associated with [Gray and Wang](https://arxiv.org/abs/2112.12683). All 129 records on 99 numbers. Within a symmetry record, positions four and five give the historical Boolean flags `smooth` and `new`, encoded here as 1 for true and 0 for false. The matrix is the selected presentation before graph re-embedding. |

The Oxford numbers divide into 74 direct, ten extended, 87 other and 24 outside the study. These counts use the number printed in the original list. For tests on the chosen configuration, use the relabellings in [direct.csv](direct.csv). Every direct entry maps to its `Original_Num` by selecting the given one-based rows and columns in order. The 74 chosen direct entries with examples refer to 55 source numbers and 216 source records. Reusing a source for multiple chosen entries gives 282 references.

The cyclic numbers divide into ten extended and 89 other numbers. The 74 records with `smooth=1` and the 33 with `new=1` all lie among the 89. The intersection contains 23 records on 20 numbers. A zero smooth flag carries no negative smoothness claim. The new flag reports the original catalogue comparison and does not establish inequivalence of quotients. The ten extended existence arguments use [recovery from the Oxford matrices](../checks/ten/recovery.csv).

## Input versions

The SHA-256 of the source file, before parsing or newline conversion, identifies the version used here.

| File | SHA-256 |
| --- | --- |
| cicyquotients.m | `9681ede0a604090a136802a14d7b8700a8ac290a337b98030322f2746d86c39c` |
| CyclicSymData.m | `6bcddbdeb4cd7c3f82cacee7e931458e0a6df5ef8901f0bd27a73b8124abae2b` |

The extracts are sufficient for the offline replay. To regenerate both from copies of the original files, run the optional [extractor](extract.py) in a disposable checkout, then recheck the digests and joins.

```sh
python3 -B beta/catalogues/extract.py cicyquotients.m CyclicSymData.m
python3 -B beta/replay.py
```

The extractor reads text fields and never executes the Mathematica files. [links.py](../links.py) compares every in-scope Oxford matrix digest to the original with that number and every cyclic digest to the selected matrix. It checks all 116 records used as candidates by the Appendix D recovery calculation.
