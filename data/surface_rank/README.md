# Surface Picard numbers in Section 5.1.2

This is an independent numerical check of the bound $\rho(S)\leq 3$ for the 4,874 direct-class entries in Theorem 5.2. It uses the integral cubic form of the chosen presentation and the general nef-cone inclusion proved in the paper. It does not use the classification of surface models or enumerate chains of identities.

## Data and reproduction

The [input matrices](../chosen_configurations/01_direct_class_4874.csv) fix the order of the original row classes $J_i$. All indices below start at 1.

| File | Contents |
| --- | --- |
| [by_entry.csv](by_entry.csv) | One row per CICY number, including the 53 entries without a qualifying support. A maximum of zero means there are none. |
| [cubic.csv](cubic.csv) | Nonzero triple intersections for $i\leq j\leq k$. Other triples follow by symmetry or are zero. |
| [supports.csv](supports.csv) | Every qualifying support $I$, its zero set $Z(I)$, the size of that set, $D_I^2w$, and all $D_I^2J_j$ in row order. |

Run the [verification program](../../code/configuration_changes/verify_surface_rank.py) from the repository root with Python 3.10 or later. It uses only the standard library and exact integers.

~~~bash
python3 code/configuration_changes/verify_surface_rank.py
~~~

The default run recomputes every table and compares the bytes with the published files. Add `--write` to regenerate the three tables.

## Why this checks the bound

Write $w=\sum_iJ_i$ and $D_I=\sum_{i\in I}J_i$. The program computes the coefficient of $\prod_i x_i^{n_i}$ in $x_i x_j x_k\prod_\alpha(\sum_r q_{r\alpha}x_r)$ for each triple of rows. These coefficients are nonnegative. For every nonnegative combination $D$ with support $I$, the vanishing of $D^3$ and of each $D^2J_j$ agrees with the vanishing for $D_I$. A positive cube rules out every larger support.

For a surjection $p:Y\to S$ as in Theorem 5.2, let $D=p^*A$ for $A$ ample on $S$. Transport the class to the starting threefold. It has nonnegative coefficients, zero cube and nonzero square, so $D_I^3=0$ and $D_I^2w>0$. For any nef class $Q$ on $S$, the coefficients of $p^*Q$ are also nonnegative. Since $D^2p^*Q=0$, only rows in $Z(I)=\{j:D_I^2J_j=0\}$ can occur. Pullback is injective on numerical divisor classes and the nef cone spans the surface divisor space. Thus $\rho(S)\leq |Z(I)|$.

Of 734,360 nonempty subsets, 50,219 qualify, in 4,821 entries. There are 28,603 distinct pairs of a CICY number and a zero set.

| Size of $Z(I)$ | Qualifying supports |
| ---: | ---: |
| 1 | 2,649 |
| 2 | 26,850 |
| 3 | 20,720 |
| 4 or more | 0 |

Several supports can give the same zero set. The counts measure supports and give an upper bound on Picard numbers. They do not count geometrically distinct fibrations.
