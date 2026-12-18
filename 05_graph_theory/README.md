# 5 · Graph theory

[Source](examples/trees.cpp) · Run `./build/trees`

## Why add edges?

The original graph already has a perfect elimination ordering. Add a measurement between poses 0 and 4. Its precision contribution is $aa^\top$ with $a=e_4-e_0$. The reading itself affects only the information vector, so we can study the graph without choosing its value.

The added edge closes a five-cycle with no chord. A graph is chordal if every cycle of length at least four has an edge between nonconsecutive vertices. Triangulation adds enough edges to achieve that property.

![Loop graph with fill edges and derived Bayes tree](figures/trees.svg)

The orange edges are computational fill. They carry no new measurements. Vertices 2, 5 and 6 tie at degree two. Selecting the smallest index first produces the order $2,5,0,1,3,4,6$. Removing 2 connects 1 and 3. Removing 0 later connects 1 and 4.

## From columns to cliques

A clique is a set of pairwise adjacent vertices. In a perfect order the later neighbors of every vertex form a clique. The program checks this on the completed graph. Each eliminated variable together with its later neighbors gives a candidate clique. Some candidates lie inside larger ones.

Visit the conditionals in reverse order. Attach each variable to the clique owning its earliest later neighbor. If the separator equals that entire parent clique, merge the variable into it. Otherwise start a child. The root has an empty separator.

Each displayed row $F\mid S$ encodes $p(q_F\mid q_S)$. For instance the leaf $5\mid 0,1$ stores the first landmark conditional from Chapter 4. The product of all rows reconstructs the Gaussian when numerical conditionals are supplied. This example constructs the structure only.

The elimination tree has one node per variable. A clique tree groups maximal cliques so the cliques containing any given variable form a connected subtree. This is the running intersection property. A Bayes tree additionally assigns frontal variables and directed conditionals to those cliques.

**Reading.** Blair and Peyton, *An Introduction to Chordal Graphs and Clique Trees*. Vandenberghe and Andersen, *Chordal Graphs and Semidefinite Optimization*, Chapters 3, 4 and 6. Kaess et al., *The Bayes Tree*. Continue to [incremental optimization](../06_nonlinear_and_incremental_optimization/).
