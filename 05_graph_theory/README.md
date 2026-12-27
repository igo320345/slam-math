# 5 · Graph theory

[Source](examples/trees.cpp) · Run `./build/trees`

[Chapter 4](../04_probabilistic_graphical_models/) showed how to predict one step of sparse factorization from the graph. The later neighbors of a vertex identify the blocks that can enter its row of $`R`$. Every missing edge among those neighbors predicts a possible fill block. By repeating this test we can estimate the storage and work for an ordering before computing the factor entries.

## Why add edges?

To trace one elimination by hand, take the subgraph with odometry $`o_1,o_2`$ and observations $`z_2,z_3,z_5`$. Each vertex represents a pose or landmark.

This subgraph has a perfect elimination order. For this experiment only, add a bearing from $`p_1`$ to $`\ell_2`$. This closes the chordless cycle $`p_1,p_2,p_3,\ell_2,p_1`$.

A graph is chordal if every cycle of length at least four has an edge between nonconsecutive vertices. Triangulation adds enough edges to achieve that property.

![Extended observation graph and corresponding Bayes tree](figures/trees.png)

The orange edge is computational fill. In landmark-first order, eliminating $`\ell_1`$ leaves the odometry edge between $`p_1`$ and $`p_2`$ in place. Eliminating $`\ell_2`$ then connects $`p_1`$ and $`p_3`$.

## From columns to cliques

A clique is a set of pairwise adjacent vertices. In a perfect order the later neighbors of every vertex form a clique. The program checks this on the completed graph. Each eliminated variable together with its later neighbors gives a candidate clique. Some candidates lie inside larger ones.

Visit the conditionals in reverse order. Attach each variable to the clique owning its earliest later neighbor. If the separator equals that entire parent clique, merge the variable into it. Otherwise start a child. The root has an empty separator.

Each displayed row $`F\mid S`$ encodes $`p(x_F\mid x_S)`$. For instance the leaf $`\ell_1\mid p_1,p_2`$ stores the first landmark conditional for this subgraph. The product of all rows reconstructs the Gaussian when numerical conditionals are supplied. This example constructs the structure only.

The elimination tree has one node per variable. A clique tree groups maximal cliques so the cliques containing any given variable form a connected subtree. This is the running intersection property. A Bayes tree additionally assigns frontal variables and directed conditionals to those cliques.

**Reading.** Blair and Peyton, *An Introduction to Chordal Graphs and Clique Trees*, §§2–4. Vandenberghe and Andersen, *Chordal Graphs and Semidefinite Optimization*, Chapters 3, 4 and 6. Kaess et al., *The Bayes Tree*, §§3–4. Continue to [incremental optimization](../06_nonlinear_and_incremental_optimization/).
