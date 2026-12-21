# 4 · Probabilistic graphical models

[Source](examples/factors.cpp) · Run `./build/factors`

![Factor graph for the extended trajectory](figures/factors.png)

Circles represent variables and squares represent factors. Blue squares encode odometry, orange squares encode bearings, and white squares mark priors and the absolute observation $`z_1`$. Each square corresponds to one block row of $`A`$ in Chapter 2. For example, $`z_2`$ connects $`p_1`$ to $`\ell_1`$.

A **factor graph** keeps each function visible. Connecting variables that share a factor gives an undirected **Markov random field**. A **Bayes net** expresses the joint density as a product of normalized conditional densities.

## Eliminate the landmarks

The world-frame bearing factors are nonlinear. Work with the Gaussian over corrections from Chapter 2. Keep the landmark corrections first and the pose corrections second.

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

**Reading.** Koller and Friedman, *Probabilistic Graphical Models*, Parts I–II. Dellaert and Kaess, *Factor Graphs for Robot Perception*, Chapters 2–3. Continue to [cliques and trees](../05_graph_theory/).
