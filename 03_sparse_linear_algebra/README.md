# 3 · Sparse linear algebra

[Source](examples/sparse.cpp) · [Symbolic elimination](../common/eliminate.hpp) · Run `./build/sparse`

## Predict the work before doing arithmetic

In [§2.6](../02_numerical_linear_algebra/), eliminating the first landmark connected two poses that previously shared only an indirect constraint. We can predict that connection from the graph alone.

Start with $`\Lambda=A^\top A`$ from Chapter 2. Draw one vertex per pose or landmark and connect two vertices when their off-diagonal block is nonzero. Eliminating variable $`k`$ updates each surviving block by

```math
\Lambda_{ij}\leftarrow\Lambda_{ij}-\Lambda_{ik}\Lambda_{kk}^{-1}\Lambda_{kj}.
```

Even if $`\Lambda_{ij}=0`$, the update can connect two neighbors of $`k`$. This is **fill-in**. Symbolic elimination predicts possible fill by connecting the remaining neighbors into a clique before removing $`k`$.

![Lower triangular factors in natural and minimum-degree orders](figures/sparse.png)

Orange marks new blocks in $`L`$. In landmark-first order, eliminating $`\ell_1`$ connects $`p_1`$ and $`p_3`$. Each later landmark adds a similar link between the first and last poses that observe it.

The right panel chooses a variable with the fewest remaining neighbors at each step. This avoids fill here, though minimum degree cannot guarantee minimum fill in general.

## Factor and solve

$`P`$ gathers variables into elimination order. Factor $`P\Lambda P^\top=LL^\top`$, solve $`LL^\top y=P\eta`$, and scatter back with $`\delta^\star=P^\top y`$. Eigen's compressed sparse matrix stores column offsets, row indices and values. The code explicitly selects natural ordering **after** applying $`P`$ so a second permutation cannot hide the effect.

The elimination tree parent is the earliest later neighbor in each column. A block column without a later neighbor is a root. Follow parent links to see where a column's update propagates. Structural predictions can overestimate numerical nonzeros when entries cancel.

The second solve uses Eigen SparseQR with COLAMD on the rectangular whitened Jacobian. Compare its estimate with the Cholesky solves. Its internal column ordering is independent of the two permutations shown above.

**Reading.** Davis, Rajamanickam and Sid-Lakhdar, *A Survey of Direct Methods for Sparse Linear Systems*. Dellaert and Kaess, *Factor Graphs for Robot Perception*, Chapters 3–4. Continue to [graphical models](../04_probabilistic_graphical_models/).
