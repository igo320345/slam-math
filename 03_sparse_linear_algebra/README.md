# 3 · Sparse linear algebra

[Source](examples/sparse.cpp) · [Symbolic elimination](../common/eliminate.hpp) · Run `./build/sparse`

## Predict the work before doing arithmetic

The information matrix has seven diagonal entries and eight undirected edges. A symmetric factor needs only one triangle. A lower factor with no new edges would store $7+8=15$ entries.

Eliminating $k$ changes an entry by $-H_{ik}H_{kj}/H_{kk}$. Two surviving neighbors of $k$ can become connected even when $H_{ij}=0$. This is fill-in. The symbolic algorithm connects those neighbors into a clique, records the column pattern and removes $k$. It never computes a square root.

![Two permutations and the resulting factors](figures/sparse.svg)

Orange cells are new entries. The exact minimum-degree heuristic recomputes degrees on the filled graph and breaks ties by original index. It does not guarantee minimum fill in general.

| Order in original indices | Fill edges | Stored entries in L |
|---|---:|---:|
| 0 1 2 3 4 5 6 | 4 | 19 |
| 0 5 1 2 3 4 6 | 0 | 15 |

After eliminating 0 in natural order, eliminating 1 connects 2 to landmark 5. Try tracing the other three edges before looking at the orange cells.

## Factor and solve

$P$ gathers variables into elimination order. Factor $PHP^\top=LL^\top$, solve $LL^\top y=P\eta$, and scatter back with $q=P^\top y$. Eigen's compressed sparse matrix stores column offsets, row indices and values. The code explicitly selects natural ordering **after** applying $P$ so a second permutation cannot hide the effect.

The elimination tree parent is the earliest later neighbor in each column. A column without one is a root, printed as $-1$. Follow parent links to see where a column's update propagates. Structural predictions can overestimate numerical nonzeros when entries cancel.

The second solve uses Eigen SparseQR with COLAMD on the rectangular Jacobian. Compare its estimate with the Cholesky solves. Its internal column ordering is independent of the two permutations shown above.

**Reading.** Davis, Rajamanickam and Sid-Lakhdar, *A Survey of Direct Methods for Sparse Linear Systems*. Dellaert and Kaess, *Factor Graphs for Robot Perception*, Chapters 3–4. Continue to [graphical models](../04_probabilistic_graphical_models/).
