# 4 · Probabilistic graphical models

## From the information matrix to a graph

[Source](examples/connections.cpp) · Run `./build/connections`

[Chapter 3](../03_sparse_linear_algebra/) compared the nonzero patterns of the information matrix and its triangular square root. We can draw the same information using **vertices** for variables and an **undirected edge** for each nonzero off-diagonal block pair.

![A principal information submatrix and the corresponding undirected graph](figures/connections.png)

**Figure 1.** The left panel extracts the rows and columns for $`\ell_1,p_1,p_2,p_3`$ before elimination. On the right, the symmetric blocks $`(\ell_1,p_1)`$ and $`(p_1,\ell_1)`$ become a single edge. The empty $`(p_1,p_3)`$ block explains the missing edge across the bottom.

For the Gaussian in Chapter 2, this missing edge means that $`p_1`$ and $`p_3`$ are conditionally independent given **all** other variables in the full state. The displayed matrix is a submatrix of the original precision, with the other variables held fixed.

## From measurements to a factor graph

[Source](examples/factors.cpp) · Run `./build/factors`

The graph shows an edge between $`\ell_1`$ and $`p_1`$. Which observation produced it? To answer that question, return to the product of densities from Chapter 1. Each prior or measurement contributes a function of a small subset of variables. We call each function a **factor**.

A **factor graph** has two kinds of nodes. Each factor connects to exactly the variables on which it depends.

![Factor graph for the extended trajectory](figures/factors.png)

Circles represent variables and squares represent factors. Blue squares encode odometry, orange squares encode bearings, and white squares mark priors and the absolute observation $`z_1`$. Each square corresponds to one block row of $`A`$ in Chapter 2. For example, $`z_2`$ connects $`p_1`$ to $`\ell_1`$.

Joining variables that share a factor gives an undirected graph for a **Markov random field**. For our linearized Gaussian, these edges predict the off-diagonal block pattern of $`\Lambda`$. Several factors can contribute to one block.

## Eliminate one variable

Work with the Gaussian over corrections from Chapter 2, keeping the observations fixed. Pick a variable $`v`$ and gather all factors that contain it. Write $`s`$ for the other variables in those factors, called the **separator**. Multiply the gathered factors and integrate out $`v`$.

```math
\psi(v,s)=\prod_{i\,:\,v\in X_i} f_i(X_i),\qquad
\tau(s)=\int\psi(v,s)\,dv,\qquad
p(v\mid s)=\frac{\psi(v,s)}{\tau(s)}.
```

Here $`X_i`$ lists the arguments of factor $`f_i`$. Save the conditional for back substitution and replace the gathered factors by $`\tau`$. Every other factor stays in place. This works because those factors can be taken outside the integral.

The identity $`\psi(v,s)=p(v\mid s)\tau(s)`$ explains what elimination preserves. Let $`w`$ collect all remaining variables, including $`s`$. With observations implicit, the joint density factors as

```math
p(v,w)=p(v\mid s)\,p(w).
```

**Full factorization** keeps both terms. The remaining graph represents $`p(w)`$, and the saved conditional still represents $`v`$ given its separator. **Marginalization** gives $`p(w)`$ alone. If we discard the conditional, the marginal alone cannot recover the original joint density.

Eliminating $`\ell_1`$ gathers its prior and the three bearings $`z_2,z_3,z_4`$. The new factor joins all three poses $`p_1,p_2,p_3`$ into a **clique**, a set in which every pair is connected. Only the edge between $`p_1`$ and $`p_3`$ is new. It corresponds to the orange block at $`(p_1,p_3)`$ in Chapter 3, Figure 3(a).

Eliminating $`p_1`$ first leaves a factor on $`\ell_1,p_2`$. They already share the bearing $`z_3`$, so this step adds no edge.

![Information matrix before and after the first landmark is eliminated](figures/partial.png)

**Figure 2.** [partial.cpp](examples/partial.cpp) checks the first step using partial QR and the Schur complement. Orange marks the original landmark blocks on the left and the new pose coupling on the right.

![Remaining information matrices after two steps](figures/ordering.png)

**Figure 3.** [ordering.cpp](examples/ordering.cpp) compares two sequences. Removing $`\ell_1,\ell_2`$ from the active system creates two new pose pairs. Choosing the variable with the fewest current neighbors at each step gives $`p_1,\ell_1`$ and creates none.

## Eliminate the landmarks

Group all landmark corrections first and pose corrections second, as in Chapter 2.

```math
\Lambda=\begin{bmatrix}D&B^\top\\B&C\end{bmatrix},\qquad
\eta=\begin{bmatrix}\eta_\ell\\\eta_p\end{bmatrix}.
```

With $`K=D^{-1}B^\top`$ and $`h=D^{-1}\eta_\ell`$, completing the square gives

```math
p(\delta\ell,\delta p)=p(\delta\ell\mid\delta p)p(\delta p),\qquad
p(\delta\ell\mid\delta p)=\mathcal N(h-K\delta p,D^{-1}).
```

Given the poses, the landmarks are independent. Hence $`D`$ is block diagonal. Integrating out $`\ell_1`$ leaves a factor on $`p_1,p_2,p_3`$. The next landmark leaves a factor on $`p_3,p_4,p_5`$. These factors overlap at $`p_3`$.

The marginal pose precision is $`S=C-BK`$ and the information vector is $`g=\eta_p-Bh`$. Solve for the pose correction, then evaluate the conditional landmark mean. The executable verifies that the result matches full QR and that $`S^{-1}`$ equals the pose block of $`\Lambda^{-1}`$.

## From triangular rows to a Bayes net

In the order $`u=P\delta`$ from §3.2, the saved block row $`R_{jj}u_j+T_js_j=d_j`$ encodes a Gaussian conditional. Here $`T_j`$ contains only the blocks for the separator $`s_j`$. Its mean solves that row for fixed $`s_j`$, and its precision is $`R_{jj}^\top R_{jj}`$.

```math
p(u_j\mid s_j)=\mathcal N\!\left(
R_{jj}^{-1}(d_j-T_js_j),\,(R_{jj}^\top R_{jj})^{-1}
\right),\qquad
p(u)=\prod_j p(u_j\mid s_j).
```

Draw an arrow from each variable in $`s_j`$ to $`u_j`$. Every arrow points from a later variable to an earlier one, so cycles are impossible. This directed representation of the conditional densities is a **Bayes net**.

The [elimination tree from §3.3](../03_sparse_linear_algebra/README.md#symbolic-analysis-and-the-elimination-tree) can now be read from the separators. The parent of $`u_j`$ is the first variable in $`s_j`$ to be eliminated. A variable with an empty separator is a root. For landmark-first elimination, all three observing poses are parents of $`\ell_1`$ in the Bayes net. Only $`p_1`$ is its parent in the elimination tree.

**Reading.** Koller and Friedman, *Probabilistic Graphical Models*, Parts I–II. Dellaert and Kaess, *Factor Graphs for Robot Perception*, Chapters 2–3. Continue to [cliques and trees](../05_graph_theory/).
