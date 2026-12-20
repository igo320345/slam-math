# 4 · Probabilistic graphical models

[Source](examples/factors.cpp) · Run `./build/factors`

![Nine factors over the five variables of the handbook example](figures/factors.svg)

Each orange square represents a factor. Blue circles represent variables. Read the graph using *SLAM Handbook* §1.1. The three prior factors constrain $p_1,\ell_1,\ell_2$. The remaining factors encode measured odometry $o_1,o_2$, the absolute observation $z_1$ and the three bearings $z_2,z_3,z_4$.

A **factor graph** keeps each function visible. Connecting variables that share a factor gives an undirected **Markov random field**. A **Bayes net** expresses the joint density as a product of normalized conditional densities.

## Eliminate the two landmarks

The world-frame bearing factors are nonlinear. Work with the Gaussian over corrections from Chapter 2. Group the corrections into pose and landmark blocks.

$$
\Lambda=\begin{bmatrix}C&B\\B^\top&D\end{bmatrix},\qquad
\eta=\begin{bmatrix}g\\d\end{bmatrix}.
$$

With $K=D^{-1}B^\top$ and $h=D^{-1}d$, completing the square gives

$$
p(\delta p,\delta\ell)=p(\delta\ell\mid\delta p)p(\delta p),\qquad
p(\delta\ell\mid\delta p)=\mathcal N(h-K\delta p,D^{-1}).
$$

The block $D$ contains two independent landmark blocks conditional on the poses. Integrating out the first landmark leaves a factor on $p_1,p_2$. Integrating out the second leaves a unary factor on $p_3$. Its prior constrains distance along the otherwise unobservable ray.

The marginal pose precision is $S=C-BK$ and the information vector is $g-Bh$. Solve for the pose correction, then evaluate the conditional landmark mean. The executable verifies that the result matches full QR and that $S^{-1}$ equals the pose block of $\Lambda^{-1}$.

**Reading.** Koller and Friedman, *Probabilistic Graphical Models*, Parts I–II. Dellaert and Kaess, *Factor Graphs for Robot Perception*, Chapters 2–3. Continue to [cliques and trees](../05_graph_theory/).
