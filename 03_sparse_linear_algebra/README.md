# 3 · Sparse linear algebra

In **smoothing and mapping (SAM)** we estimate the entire trajectory and the map jointly. Why keep the previous poses when we only need the current pose and map?

Look back at [§2.6, Figure 4](../02_numerical_linear_algebra/README.md#26--marginalizing-the-previous-poses). With the trajectory in the state, the two bearings from $`p_3`$ each connect one landmark to that pose. After marginalization, a new block connects the landmarks directly. Across the trajectory, these new blocks fill the entire map information matrix in our example.

## 3.1 · Sparsity of the Jacobian and information matrix

Return to the full problem from Chapter 2. At a fixed linearization point we solve

```math
\delta^\star=\arg\min_\delta\|A\delta-b\|_2^2,\qquad
\delta=(\delta\ell,\delta p).
```

### From measurements to the Jacobian

The state grows with every new pose and landmark. The number of variables involved in a single measurement usually stays small. That difference explains the sparsity of the whitened Jacobian $`A`$.

![Whitened Jacobian and normal equations of the running example](../02_numerical_linear_algebra/figures/dense.png)

**Figure 1.** Read the row for $`z_2`$ on the left. Moving $`\ell_1`$ or $`p_1`$ can change this bearing. Moving $`p_3`$ cannot. Only the columns for those two variables contain nonzero blocks in this row.

Each block row of $`A`$ comes from one measurement or prior. A prior touches one variable, odometry touches consecutive poses, and a bearing touches one landmark and one pose.

Imagine adding another hundred poses to the trajectory. The row for $`z_2`$ gets wider, but it still has only two nonzero blocks. A dense representation stores the entire row. A sparse representation stores the two blocks and their positions. When computing the predicted change in this bearing, the solver only needs to multiply those two blocks by their corresponding corrections.

### From the Jacobian to the information matrix

Write $`A_{ij}`$ for the block in measurement or prior row $`i`$ and variable column $`j`$. Then

```math
\Lambda_{jk}=\sum_i A_{ij}^\top A_{ik}.
```

A term can contribute only if the two columns are active in the same row. This lets us predict possible nonzeros in $`\Lambda`$ by inspecting $`A`$. Exact cancellation can make a predicted block zero.

Trace $`z_2`$ again. It contributes to the diagonal blocks for $`\ell_1`$ and $`p_1`$ and to their symmetric cross blocks. The bearing $`z_4`$ involves $`\ell_1`$ and $`p_3`$. No row contains both $`p_1`$ and $`p_3`$, so $`\Lambda_{p_1p_3}=0`$. Their covariance can already be nonzero, as Chapter 1 showed.

Each new bearing can add at most one pair of off-diagonal blocks. Repeated observations of the same landmark from the same pose update the same positions. This is why most of the information matrix in Figure 1 stays empty.

## 3.2 · Variable order and the square root information matrix

The upper triangular **square root information matrix** $`R`$ satisfies $`R^\top R=\Lambda`$. How sparse is $`R`$? To answer this, keep the measurements and linearization point fixed and change only the order of the variables.

Let $`P`$ permute whole variable blocks and write $`u=P\delta`$. The columns of the Jacobian move with the variables. The information matrix changes by the same permutation of its rows and columns.

```math
A_P=AP^\top,\qquad
\Lambda_P=A_P^\top A_P=P\Lambda P^\top,\qquad
\|A_Pu-b\|_2^2=\|A\delta-b\|_2^2.
```

![Information matrix in landmark-first and block COLAMD order](figures/permutation.png)

**Figure 2.** Follow the row for $`\ell_1`$ in both panels. Its off-diagonal blocks still belong to $`p_1,p_2,p_3`$. A permutation preserves the number of nonzero blocks in both $`A`$ and $`\Lambda`$.

Now compute the upper triangular factor $`R_P`$ for each order.

```math
R_P^\top R_P=\Lambda_P.
```

Simply permuting the original factor to $`PRP^\top`$ would preserve this product, but the result generally loses its upper triangular form. Computing a triangular square root in the new order can change its nonzero pattern.

![Square root information matrices with fill blocks in orange](figures/sparse.png)

**Figure 3.** Compare each panel with the upper triangle of the corresponding panel in Figure 2. Blue blocks are nonzero in both matrices. Orange blocks are **fill-in**. Each orange block counts once, regardless of its scalar dimensions.

```math
\mathrm{fill}(R_P)=
\#\{(i,j):j > i,\;(\Lambda_P)_{ij}=0,\;(R_P)_{ij}\ne 0\}.
```

### Why can a zero block become nonzero?

Read the $`(p_1,p_3)`$ block in the landmark-first order. No measurement involves both poses, so this block of $`\Lambda`$ is zero. Yet the corresponding block of $`R`$ is orange. The product $`R^\top R`$ explains why. For block indices $`j > i`$,

```math
R_{ii}^\top R_{ij}
=\Lambda_{ij}-\sum_{k=1}^{i-1} R_{ki}^\top R_{kj}.
```

The earlier row for $`\ell_1`$ has nonzero blocks in both pose columns. Their product contributes to the sum. In this example $`R_{p_1p_3}`$ must be nonzero to cancel that contribution. Changing the column order changes which rows enter the sum.

### Choosing an order

Finding a minimum-fill ordering is NP-hard. The **column approximate minimum degree** heuristic (COLAMD) uses the structural pattern of the Jacobian to seek a low-fill order. [column_order.hpp](examples/column_order.hpp) passes Eigen one column per variable and one row per measurement or prior. The resulting permutation keeps each pose and landmark intact. COLAMD avoids all block fill in this example. Other problems can retain fill.

## 3.3 · Sparse matrix factorization

Chapter 2 gave two routes to the same $`R_P`$. With full column rank and positive diagonal signs, both give the same triangular factor for a fixed order.

- **Sparse Cholesky** factors $`\Lambda_P=LL^\top`$ and uses $`R_P=L^\top`$.
- **Sparse QR** works directly on $`A_P`$. Its reduced QR factorization $`A_P=Q_PR_P`$ gives $`A_P^\top A_P=R_P^\top R_P`$ because $`Q_P^\top Q_P=I`$.

### Why does sparsity save work?

Look at the row for $`p_1`$ in Figure 3(a). During back substitution, the corrections for $`p_2`$ and $`p_3`$ are already known. To solve for the correction at $`p_1`$, we only need the two blocks to the right of the diagonal.

Let $`n=3T+2M`$ be the number of scalar unknowns and $`c_i`$ the number of stored entries in scalar row $`i`$ of $`R_P`$, including the diagonal. The figures group these entries into pose and landmark blocks.

| Cost | Dense triangular factor | Sparse triangular factor |
|---|---|---|
| Store $`R_P`$ | $`O(n^2)`$ | $`O(\sum_i c_i)`$ |
| Solve $`R_P u=d`$ by back substitution | $`O(n^2)`$ | $`O(\sum_i c_i)`$ |
| Compute $`R_P`$ by Cholesky from $`\Lambda_P`$ | $`O(n^3)`$ | $`O(\sum_i c_i^2)`$ |

Back substitution visits each stored entry once. Cholesky does more work because each row updates **pairs** of entries among its active columns. If each row of the factor has at most $`w`$ stored entries, storage and back substitution take $`O(nw)`$, and Cholesky takes $`O(nw^2)`$. If $`w`$ stays bounded as the trajectory grows, all three costs grow at most linearly with $`n`$.

This is where ordering matters. The orange block at $`(p_1,p_3)`$ in Figure 3(a) adds entries to the pose rows and an extra block product during back substitution. The same problem in Figure 3(b) avoids that fill.

### Symbolic analysis and the elimination tree

Fix the variable order and take the block pattern of the information matrix $`\Lambda_P=P\Lambda P^\top`$. Which blocks will its upper triangular Cholesky factor $`R_P`$ need? **Symbolic analysis** answers this in two steps.

#### 1. Construct the elimination tree from the information matrix

Let `S[i, j]` be true when block $`(i,j)`$ is structurally occupied in the ordered information matrix. The tree has one node per variable block. Number the block columns from 1 to $`N=T+M`$ in factorization order. A pose contributes three scalar coordinates and a landmark contributes two, but each contributes just one node.

```text
EliminationTree(S):
    parent[1..N] ← NONE
    for j = 1 to N:
        for each i < j with S[i, j]:
            root ← i
            while parent[root] ≠ NONE:
                root ← parent[root]
            if root ≠ j:
                parent[root] ← j
    return parent
```

For example, consider column $`p_3`$ in landmark-first order. Its earlier occupied rows are $`\ell_1,\ell_2,p_2`$. By this step $`\ell_1`$ already belongs to the branch $`\ell_1\to p_1\to p_2`$, and $`\ell_2`$ is a separate root. The two new parent links are $`p_2\to p_3`$ and $`\ell_2\to p_3`$.

#### 2. Predict one column of the square root with elimination reach

This is the symbolic step of **up-looking Cholesky factorization** (Davis et al., §5.2). The reference uses the lower triangular factor $`L=R_P^\top`$, so predicting column $`j`$ of $`R_P`$ is equivalent to predicting row $`j`$ of $`L`$ from earlier rows.

```text
EliminationReach(S, parent, j):
    marked ← {j}                       # include the diagonal
    for each i < j with S[i, j]:
        row ← i
        while row ∉ marked:
            add row to marked
            row ← parent[row]
    return marked

parent ← EliminationTree(S)
for j = 1 to N:
    rows[j] ← EliminationReach(S, parent, j)
    fill[j] ← {i in rows[j] where S[i, j] is false}
```

Each call starts with fresh marks. The returned rows are the predicted block positions in column $`j`$ of $`R_P`$.

For $`p_3`$, the path from $`\ell_1`$ visits $`p_1`$ before it reaches $`p_2`$. This predicts the new block $`(p_1,p_3)`$. The path starting at $`p_2`$ stops immediately because that row is already marked.

![Figure 4. Elimination reach follows the tree and predicts fill under both variable orderings.](figures/etree.gif)

[Open the MP4](figures/etree.mp4) for playback, pause and seeking.

**Figure 4.** Follow column $`p_3`$ from the information matrix through the elimination tree to the predicted square root. Orange marks fill. Across all columns, landmark-first ordering creates five fill blocks and block COLAMD creates zero.

[etree.cpp](examples/etree.cpp) checks these structural predictions against numerical Cholesky for the running example. In general, a structurally occupied block can evaluate to zero through cancellation.


### Which Eigen solver fits the problem?

The choice depends on which matrix you have. [Eigen’s built-in sparse direct solvers](https://libeigen.gitlab.io/eigen/docs-nightly/group__TopicSparseSystems.html) cover four common cases.

| Eigen class | Input | What it computes |
|---|---|---|
| `Eigen::SparseQR` | Rectangular Jacobian $`A_P`$ | Solves least squares directly using QR. |
| `Eigen::SimplicialLLT` | Symmetric positive definite $`\Lambda_P`$ | Computes $`LL^\top`$. Transpose $`L`$ to obtain the square root in Figure 3. |
| `Eigen::SimplicialLDLT` | Symmetric positive definite $`\Lambda_P`$ | Computes $`LDL^\top`$, keeping the diagonal scaling in a separate matrix $`D`$. |
| `Eigen::SparseLU` | General square matrix | Uses LU when the system has no symmetry or positive definiteness guarantee. |

In [sparse.cpp](examples/sparse.cpp), `SparseQR` takes $`A_P`$ and $`b`$, while `SimplicialLLT` takes $`A_P^\top A_P`$ and $`A_P^\top b`$. We choose the column order first and pass `Eigen::NaturalOrdering` to both solvers so they keep that order for the comparison. After undoing the permutation, both recover the same correction $`\delta^\star`$ to the trajectory and map.

## Run the computation

After [building](../README.md#run-the-experiments), run the examples from the repository root.

| Run | What to check |
|---|---|
| [`./build/permutation`](examples/permutation.cpp) | Compare nonzero block counts in the two Jacobians and information matrices. |
| [`./build/sparse`](examples/sparse.cpp) | Compare fill in the triangular factors and verify that the solutions agree. |
| [`./build/etree`](examples/etree.cpp) | Trace parent links and verify the predicted block pattern for both orderings. |

## Reading

- *SLAM Handbook*, Chapter 1, §1.5.3, Figure 1.9. Compare the triangular factors for two column orders.
- Dellaert and Kaess, *Factor Graphs for Robot Perception*, §§3.1.2–3.1.3 and 4.1–4.4.
- Davis, Rajamanickam and Sid-Lakhdar, *A Survey of Direct Methods for Sparse Linear Systems*, §§4.1–4.3 on symbolic analysis, §5.2 on sparse Cholesky, §7.1 on symbolic QR and §§8.4–8.5 on minimum degree orderings.

[Full bibliography](../docs/references.md) · [Next chapter — probabilistic graphical models](../04_probabilistic_graphical_models/)
