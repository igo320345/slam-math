# 4 · Probabilistic graphical models

In [Chapter 3](../03_sparse_linear_algebra/) we predicted fill by tracing a column of the information matrix. Now look at the same problem through the robot's observations. The robot sees $`\ell_1`$ from $`p_1,p_2,p_3`$. Why does eliminating that landmark create a coupling between $`p_1`$ and $`p_3`$?

The graph lets us answer this question by tracing connections. Each graph makes a different part of the same Gaussian MAP problem visible.

## 4.1 · Matrices and their graphical models

We use the Gaussian approximation from Chapter 2 at a fixed linearization point. With the measurements $`z`$ held fixed, write

```math
p(\delta\mid z)\propto
\exp\!\left(-\tfrac12\|A\delta-b\|^2\right),
\qquad \Lambda=A^\top A=R^\top R.
```

We use the landmark-first order from Chapter 3. Variable nodes carry the names of the poses and landmarks whose corrections we estimate. The edges show which blocks interact. The numerical entries and right-hand sides tell us how strongly the measurements constrain the solution.

| Matrix | Graph | Question we can answer |
|---|---|---|
| Whitened Jacobian $`A`$ | Factor graph | Which variables does each measurement involve? |
| Information matrix $`\Lambda`$ | Markov random field | Which variables become independent when we fix the others? |
| Square-root information matrix $`R`$ | Bayes net | Which variables must we solve for before we can recover a given correction? |

### Jacobian and factor graph

Each block row of $`A`$ comes from one factor. For the local Jacobian $`A_i`$ and the corrections $`\delta_i`$ used by that factor,

```math
p(\delta\mid z)\propto\prod_i\phi_i(\delta_i),
\qquad
\phi_i(\delta_i)=\exp\!\left(-\tfrac12\|A_i\delta_i-b_i\|^2\right).
```

![Factor graph of the trajectory and landmarks](figures/factors.png)

**Figure 1.** Each square is a factor and each circle is a variable. The bearing $`z_2`$ touches $`\ell_1`$ and $`p_1`$. These are the two occupied columns in its [Jacobian block row](../02_numerical_linear_algebra/figures/dense.png).

Fix all poses. Each remaining factor depends on at most one landmark, so the landmark densities separate. The landmarks are **conditionally independent given the trajectory**.

```math
p(\delta\ell\mid\delta p,z)=\prod_j p(\delta\ell_j\mid\delta p,z).
```

### Information matrix and Markov random field

Connect variables that share a factor. Each shared row can contribute to the corresponding off-diagonal block of $`\Lambda`$. For the Gaussian, draw an undirected edge for each nonzero off-diagonal block pair.

![Information submatrix and undirected graph for the first landmark and three observing poses](figures/connections.png)

**Figure 2.** No measurement directly couples $`p_1`$ and $`p_3`$. Their information block is zero, so the edge is absent. In a nonsingular Gaussian, this means the two poses are conditionally independent given all other variables.

The graph also shows which variables separate them. Every path from $`p_1`$ to $`p_3`$ passes through $`p_2`$ or $`\ell_1`$. Conditioning on both variables blocks every path. Fixing $`p_2`$ alone leaves the path through the landmark open.

### Square-root information matrix and Bayes net

Read one block row of $`R`$ at a time. The diagonal identifies the **child**. Each nonzero block to its right identifies a **parent**. Draw an arrow from each parent to the child.

![First block row of R and the three arrows into the first landmark](figures/conditional.png)

**Figure 3.** The first row encodes $`p(\delta\ell_1\mid\delta p_1,\delta p_2,\delta p_3,z)`$. Once these three poses are known, the other poses and landmarks provide no further information about $`\ell_1`$.

More generally, a node in a Bayes net is conditionally independent of its non-descendants given its parents. How do we obtain these parent sets from the original measurement factors?

## 4.2 · Variable elimination from a factor graph to a Bayes net

Eliminate $`v=\delta\ell_1`$ first. Gather its prior and the three bearing factors $`z_2,z_3,z_4`$. The other variables in these factors form the **separator** $`s=(\delta p_1,\delta p_2,\delta p_3)`$.

Let $`\psi(v,s)`$ be the product of the gathered factors. Split it into two parts,

```math
\psi(v,s)=p(v\mid s,z)\,\tau(s),\qquad
\tau(s)=\int\psi(v,s)\,dv.
```

- **Save the conditional** $`p(v\mid s,z)=\psi(v,s)/\tau(s)`$ in the Bayes net. This gives the three arrows in Figure 3.
- **Return the factor** $`\tau(s)`$ to the active graph. It carries the information from the landmark observations into the remaining pose problem.

The next step uses the current factors, including any separator factors from previous steps.

```text
Eliminate(factors, order):
    net ← one node per unknown, with no arrows
    for v in order:
        gather and remove all factors containing v
        s ← the other variables in those factors
        ψ ← product of the gathered factors
        τ ← integrate ψ over v
        save ψ / τ as the conditional for v with parents s
        if s is nonempty:
            insert τ into factors
    return net
```

![Conversion of the active factor graph into the posterior Bayes net](figures/bayes_net.gif)

**Figure 4.** Follow $`\ell_1`$ from the upper graph into the lower one. Yellow marks the gathered factors. The green square replaces them with $`\tau`$. When $`p_1`$ is eliminated, this factor makes $`p_3`$ one of its parents, shown by the orange arrow. [Play or pause the animation](figures/bayes_net.mp4)

The last variable has no parents. Its density forms the root of the Bayes net. All the original unknowns remain, each with one saved conditional. Writing $`s_j`$ for the parents of block $`\delta_j`$ in elimination order gives

```math
p(\delta\mid z)=\prod_{j=1}^{N}p(\delta_j\mid s_j,z).
```

## 4.3 · Elimination as sparse matrix factorization

### Partial QR computes the two outputs

Multiplying Gaussian factors adds their squared residuals. Stack just the rows gathered for $`\ell_1`$. Write $`F`$ for its columns, $`E`$ for the separator columns and $`c`$ for the right-hand side. Triangularize $`F`$ and apply the same reflections to the entire stack.

```math
Q^\top[F\ E\mid c]=
\begin{bmatrix}
R_{11}&T_1&d_1\\
0&A_\tau&b_\tau
\end{bmatrix}.
```

The top rows encode the saved conditional. The bottom rows depend only on $`s`$ and encode the new factor $`\tau(s)`$. The remaining measurements stay in place. Repeating this local computation builds the sparse triangular system $`R\delta=d`$ one block row at a time.

![Sparse QR showing active rows, the equivalent information update and the saved triangular rows](figures/sparse_qr.gif)

**Figure 5.** The left panel gathers the yellow rows. The middle panel shows the equivalent Schur complement update. Eliminating $`\ell_1`$ creates an orange block at $`(p_1,p_3)`$. It appears on the right when we save the row for $`p_1`$. This is the fill predicted in Chapter 3. [Play or pause the matrix updates](figures/sparse_qr.mp4)

### The sparse Cholesky factor as a Gaussian Bayes net

For a fixed order and positive diagonal, QR and Cholesky give the same $`R`$. Write $`T_j`$ for the blocks to the right of $`R_{jj}`$ that multiply the parent variables $`s_j`$. The row residual $`R_{jj}\delta_j+T_js_j-d_j`$ defines a Gaussian conditional,

```math
p(\delta_j\mid s_j,z)=\mathcal N\!\left(
R_{jj}^{-1}(d_j-T_js_j),\,
(R_{jj}^\top R_{jj})^{-1}
\right).
```

![The triangular factor and the complete Gaussian Bayes net](figures/bayes_net.png)

**Figure 6.** The orange block in the row for $`p_1`$ gives the arrow $`p_3\to p_1`$. In Figure 2 we conditioned on the landmark. By the time we form the pose conditional, we have integrated the landmark out of the active graph. Its uncertainty now couples the poses.

### Solving the Bayes net by back substitution

Start at $`p_{11}`$, the last variable eliminated. Its mean gives the first correction. Follow the arrows to $`p_{10}`$ and then $`p_9`$. At each row, all parent corrections are already available.

```text
GaussianMAP(net, order):
    for j in reverse(order):
        rhs ← d[j]
        for k in parents(j):
            rhs ← rhs − R[j,k] δ[k]
        δ[j] ← triangular_solve(R[j,j], rhs)
    return δ
```

The last solve returns to $`\ell_1`$. Substitute the corrections for $`p_1,p_2,p_3`$ into the conditional saved at the first step. This makes its row residual zero. The same holds for every row, so the resulting correction minimizes $`\|R\delta-d\|^2`$ and maximizes the joint Gaussian density.

Back substitution therefore gives the MAP correction $`\delta^\star`$ for the linearized Gaussian model. To continue solving the nonlinear problem from Chapter 1, update $`x^+=x^0+\delta^\star`$ and relinearize at $`x^+`$.

### What can we predict from the graph alone?

Return to the three neighbors of $`\ell_1`$ in Figure 2. Eliminating the landmark connects every pair of its neighbors. Odometry already connects $`p_1`$ to $`p_2`$ and $`p_2`$ to $`p_3`$. The only missing edge is $`(p_1,p_3)`$. We have just predicted the orange block in Figure 6 using only the graph.

Now start with $`p_1`$. Its neighbors $`\ell_1`$ and $`p_2`$ already share a bearing factor, so this step creates no fill. The measurements are identical in both cases. The choice of the first variable changes the work left for the solver.

[Chapter 5](../05_graph_theory/) uses this observation to compare orders before numerical factorization. How can we tell whether an entire order will avoid fill, and which variables can we process together?

## Run the computation

Run [`./build/bayes_net`](examples/bayes_net.cpp) from the repository root. Follow $`\ell_1`$ through the first QR step and the final back substitution. The program checks the saved rows against Cholesky and the linearized correction against the full QR solve.

## Reading

- *SLAM Handbook*, §§1.5.1–1.5.2 and 1.6.1–1.6.3.
- Dellaert and Kaess, *Factor Graphs for Robot Perception*, §§3.2–3.4.

[Full bibliography](../docs/references.md) · [Next chapter — graph theory](../05_graph_theory/)
