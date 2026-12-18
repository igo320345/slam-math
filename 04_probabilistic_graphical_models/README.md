# 4 · Probabilistic graphical models

[Source](examples/factors.cpp) · Run `./build/factors`

![Factors and marginal pose precision](figures/factors.svg)

Each orange square represents one measurement factor. Each blue dot is a variable. A **factor graph** keeps each function visible, including the unary prior on the left. Connecting variables that share a factor gives an undirected **Markov random field** representation. A **Bayes net** instead writes the density as a product of normalized conditionals in a directed acyclic graph.

## Eliminate two landmarks

Write the precision and information vector in pose and landmark blocks.

$$
H=\begin{bmatrix}C&B\\B^\top&D\end{bmatrix},\qquad
\eta=\begin{bmatrix}g\\d\end{bmatrix}.
$$

Collect terms involving landmarks $\ell$ and complete the square. With $K=D^{-1}B^\top$ and $c=D^{-1}d$,

$$
p(x,\ell)=p(\ell\mid x)p(x),\qquad
\ell\mid x\sim\mathcal N(c-Kx,D^{-1}).
$$

Integrating the normalized conditional gives one. The remaining pose density has precision $S=C-BK$ and information vector $h=g-Bc$. These are exactly the Schur updates from Chapter 2. Minimizing over landmarks gives the same pose objective up to a constant here because $D$ is fixed.

For the first landmark the two factors give

$$
(L_1-x_0-2)^2+(L_1-x_1-0.8)^2
=2(L_1-1.4-(x_0+x_1)/2)^2
+\tfrac12(x_1-x_0-1.2)^2.
$$

The second term survives marginalization. It adds 0.5 to the odometry precision, explaining the $-1.5$ off-diagonal in the reduced matrix. The conditional variance of $L_1$ is $1/2$.

Solve $Sx=h$ and recover both landmarks with $c-Kx$. The executable checks the full estimate and the identity $S^{-1}=(H^{-1})_{xx}$. Simply deleting the landmark rows and columns would give a conditional precision $C$.

**Reading.** Koller and Friedman, *Probabilistic Graphical Models*, Parts I–II. Dellaert and Kaess, *Factor Graphs for Robot Perception*, Chapters 2–3. Continue to [cliques and trees](../05_graph_theory/).
