# 5 · Graph theory

[Chapter 4](../04_probabilistic_graphical_models/) ended with two choices. Eliminate $`\ell_1`$ first and we create a coupling between $`p_1`$ and $`p_3`$. Eliminate $`p_1`$ first and we create no new coupling. Can we keep making choices that avoid fill all the way to the last variable?

We will answer this question for the same trajectory and map, then add a single measurement between the first and last poses. The graph will also tell us which parts of the previous factorization we can reuse.

## 5.1 · Graph elimination and fill-in

Start with the undirected graph $`G=(V,E)`$ from §4.1. Each vertex represents a pose or landmark block. An edge joins two variables that share a factor. We use the structural pattern of $`\Lambda=A^\top A`$ throughout. A predicted block can vanish numerically through cancellation.

The **neighbors** of a vertex are the vertices joined to it by an edge. Their number is its **degree**. A **clique** is a set of pairwise adjacent vertices. To see why cliques appear, recall the separator factor $`\tau`$ from §4.2. After we eliminate a variable, this factor can couple every pair of its remaining neighbors.

Choose an order $`\pi=(v_1,\ldots,v_N)`$. Let $`S_i`$ be the neighbors of $`v_i`$ still active at step $`i`$, including neighbors acquired through earlier fill.

```text
EliminateGraph(G, order):
    active ← copy of G
    completed ← copy of G
    for v in order:
        S ← neighbors of v in active
        record v and S
        for each unordered pair u, w in S:
            if edge (u, w) is missing:
                add (u, w) to active and completed
        remove v and its incident edges from active
    return completed
```

The **active graph** shrinks after each step. The **filled graph** $`G_\pi^+`$ retains every original vertex and edge plus all the fill edges. It records the structure of the entire factorization.

![Step-by-step graph elimination and construction of R for landmarks first and block COLAMD](figures/graph_elimination.gif)

**Figure 1.** Yellow marks the pivot and its row of $`R`$. Each frame shows the new edges just before the pivot leaves the active graph. Orange marks fill. [First step](figures/graph_elimination.png) · [Play or pause](figures/graph_elimination.mp4)

Look at the first step. The neighbors of $`\ell_1`$ are $`p_1,p_2,p_3`$. Odometry supplies two of the three possible edges. Eliminating $`\ell_1`$ adds the missing edge $`(p_1,p_3)`$. It enters the triangular factor **later**, when we save the row for $`p_1`$.

In the bottom panel, the first pivot $`p_1`$ has just two neighbors, $`\ell_1`$ and $`p_2`$. They already share a bearing factor. A vertex whose neighbors form a clique is **simplicial**. Eliminating a simplicial vertex adds no edges.

For the factor $`R_P`$ in the chosen order, the structural rule is

```math
i < j,\qquad (R_P)_{ij}\text{ is structurally occupied}
\quad\Longleftrightarrow\quad v_j\in S_i.
```

[Elimination reach](../03_sparse_linear_algebra/) predicts the factor one column at a time. [Graph elimination](examples/graph_elimination.cpp) predicts the same pattern one row at a time.

## 5.2 · Chordal graphs and perfect elimination orderings

An order is a **perfect elimination ordering** (PEO) if each pivot is simplicial when we eliminate it. Whether such an order exists depends on the cycles of the original graph.

A **chord** joins two nonconsecutive vertices of a cycle. A graph is **chordal** if every cycle of length at least four has a chord.

> A graph is chordal if and only if it admits a perfect elimination ordering.

One direction follows from the first pivot on a chordless cycle. Its two neighbors on the cycle are still active and have no edge between them. Eliminating that pivot must create fill if no earlier step already did. The converse follows from the existence of a simplicial vertex in every nonempty chordal graph. Removing it preserves chordality, so we can repeat the argument.

![Original graph, added endpoint measurement and a triangulation of the pose cycle](figures/chordal.png)

**Figure 2.** The same poses are arranged around a circle to make cycles visible. Green marks the new measurement. Orange edges in the right panel complete the graph for a minimum-degree order.

The original graph is chordal. The block COLAMD order in Figure 1 gives a certificate because it finishes without adding any edge. Landmark-first elimination creates fill even on this chordal graph.

Now add the horizontal displacement measurement from [Chapter 6](../06_nonlinear_and_incremental_optimization/). It joins $`p_1`$ and $`p_{11}`$. The eleven poses alone form a chordless cycle. Paths through landmarks cannot act as chords because a chord must be a single edge between two vertices of the cycle.

Every ordering now creates fill. Adding edges to obtain a chordal graph is called **chordal completion** or **triangulation**. The filled graph $`G_\pi^+`$ is always chordal because $`\pi`$ is a perfect order for it.

### How can we test chordality?

[Maximum cardinality search](examples/chordal.cpp) constructs a candidate perfect order from last to first. Choose the vertex with the most already selected neighbors, breaking ties arbitrarily.

```text
MaximumCardinalitySearch(G):
    score[v] ← 0 for every vertex
    for i = N down to 1:
        v ← unnumbered vertex with largest score
        order[i] ← v
        mark v numbered
        for each unnumbered neighbor u of v:
            score[u] ← score[u] + 1
    return order
```

On a chordal graph this search always produces a PEO. We can therefore test the candidate by checking whether elimination adds any edges. A failed test with an arbitrary order would tell us much less, as the landmark-first example shows.

The two searches in [chordal.cpp](examples/chordal.cpp) answer different questions. Maximum cardinality search tells us whether a fill-free order exists. Once the loop closure rules that out, we use the minimum-degree heuristic to choose an order and draw its fill edges in Figure 2. A different order can give a different completion.

## 5.3 · Ordering and the cost of factorization

Return to the original graph. At step $`i`$, the diagonal block and the blocks for $`S_i`$ occupy one row of $`R_P`$. The number of occupied blocks in that row is $`b_i=1+|S_i|`$. Summing over the rows counts each vertex once and each edge in the filled graph once.

```math
\sum_{i=1}^{N}b_i=N+|E|+|E_{\mathrm{fill}}|.
```

[Chapter 3](../03_sparse_linear_algebra/) counted scalar entries. For scalar variables, or as an asymptotic bound with uniformly bounded block sizes, the same argument gives

```math
\begin{aligned}
\text{Storage and back substitution} &:\quad O\!\left(\sum_i b_i\right),\\
\text{Cholesky factorization} &:\quad O\!\left(\sum_i b_i^2\right).
\end{aligned}
```

The square appears because eliminating a vertex updates pairs of neighbors. The **width** of an order is its largest separator size. The **treewidth** of the graph is the smallest such width over all orders.

```math
w(\pi)=\max_i |S_i|,\qquad
\mathrm{tw}(G)=\min_\pi w(\pi).
```

The largest clique in the filled graph has $`w(\pi)+1`$ vertices. Each pivot and its remaining neighbors form a clique, and any clique is contained in the set formed by its earliest pivot and that pivot's later neighbors.

For a fixed order of width $`w=w(\pi)`$, every block row has $`b_i\leq w+1`$ occupied blocks. Substituting this bound into the two sums over $`N=T+M`$ rows gives

```math
\begin{aligned}
\text{Storage and back substitution} &:\quad O\!\left(N(w+1)\right),\\
\text{Cholesky factorization} &:\quad O\!\left(N(w+1)^2\right).
\end{aligned}
```

If we extend the trajectory while keeping the width bounded, both costs grow at most linearly in the number of variables. Treewidth tells us the smallest width we could achieve by reordering. The cost of the order we actually use depends on its own separators.

![Triangular patterns, fill, width and sum of squared block row counts for three orders](figures/ordering.png)

**Figure 3.** The work score is $`\sum_i b_i^2`$. It treats each occupied block as one unit. Actual arithmetic also depends on the block dimensions. A pose has three coordinates and a landmark has two.

The triangle $`\{\ell_1,p_1,p_2\}`$ forces width at least two in every order. The middle panel achieves width two, proving that this graph has treewidth two.

**Minimum fill** minimizes the total number of added edges. **Minimum width** minimizes the largest separator. These objectives can favor different orders. Practical solvers often use heuristics.

- **Minimum degree** selects a vertex with the fewest active neighbors and updates the graph after each step.
- **Approximate minimum degree** estimates degrees to reduce the cost of choosing pivots.
- **COLAMD** works from the column structure of the Jacobian. Our [block ordering](../03_sparse_linear_algebra/examples/column_order.hpp) keeps the coordinates of each variable together.

The last two panels happen to agree on all four measures here. Neither minimum degree nor COLAMD guarantees a perfect order on every chordal graph.

## 5.4 · Maximal cliques and separators

A **maximal clique** cannot be extended by adding another vertex. To find the maximal cliques of the filled graph, form the candidates $`\{v_i\}\cup S_i`$ and discard duplicates and strict subsets.

Start with the fill-free block COLAMD order. The first two maximal cliques encountered along the trajectory are

```math
C_a=\{\ell_1,p_1,p_2\},\qquad
C_b=\{\ell_1,p_2,p_3\}.
```

They overlap on $`C_a\cap C_b=\{\ell_1,p_2\}`$. Fixing the corrections for these two variables separates $`p_1`$ from the rest of the trajectory.

![Maximal cliques highlighted in the original graph and linked by shared variables](figures/clique_tree.gif)

**Figure 4a.** Follow $`\ell_1`$ through the first two cliques. Orange labels give the shared variables on each tree edge. [Complete tree](figures/clique_tree.png) · [Play or pause](figures/clique_tree.mp4)

The **clique intersection graph** connects maximal cliques that overlap. A **clique tree** selects a tree of these connections such that all cliques containing any given variable form a connected subtree. This is the **running intersection property**. For example, trace $`p_3`$ across the boundary between the first and second landmarks.

Cutting a tree edge separates the cliques into two groups. Running intersection guarantees that any variable appearing on both sides must belong to the intersection on the cut edge. This intersection is the **separator**. Given its variables, the exclusive variables on opposite sides are conditionally independent. We can therefore pass information between the two groups through the separator alone.

### How do we choose the tree edges?

In Figure 4a the clique intersection graph is already a tree. The chordal completion of the loop graph in Figure 2 gives us a more interesting choice. Several pairs of maximal cliques overlap, and keeping every connection would create cycles.

Give each edge a weight equal to the number of shared variable blocks,

```math
w_{ij}=|C_i\cap C_j|.
```

For a connected chordal graph, a **maximum-weight spanning tree** of the clique intersection graph is a clique tree. We can construct one with Kruskal's algorithm by considering the heaviest edges first.

```text
CliqueTree(cliques):
    start with each clique in its own component
    for each overlapping pair A, B in decreasing order of |A ∩ B|:
        if A and B belong to different components:
            keep edge (A, B)
            merge their components
    return the kept edges
```

![Three overlapping pose cliques and their two retained edges in the full clique tree](figures/spanning_tree.png)

**Figure 4b.** The left panel isolates three maximal cliques from the completed loop graph. The right panel shows the full tree. Green edges connect the same three cliques in both panels.

The top clique on the left shares $`\{p_3,p_{11}\}`$ with one neighbor and $`\{p_5,p_{11}\}`$ with the other. We keep both edges of weight two. The bottom pair shares only $`p_{11}`$. Its edge would close a cycle, so we skip it. The path between the bottom cliques still contains $`p_{11}`$ throughout.

### Why does maximum weight enforce running intersection?

Suppose a variable $`v`$ appears in $`k_v`$ cliques. Each tree edge joining two of those cliques contributes one unit to the total weight on behalf of $`v`$. These cliques induce a forest, so there are at most $`k_v-1`$ such edges. Equality holds exactly when they form a connected subtree.

Summing over variables bounds the total weight by $`\sum_v(k_v-1)`$. A connected chordal graph admits a clique tree, which attains this bound for every variable simultaneously. Any maximum-weight spanning tree must therefore satisfy running intersection for every variable. [spanning_tree.cpp](examples/spanning_tree.cpp) checks this property on both graphs.

## 5.5 · From the elimination tree to the Bayes tree

Return to the landmark-first order from Chapter 4. Each landmark and its three observing poses now form a four-variable clique. We will group the conditionals of the Gaussian Bayes net into these larger units.

The elimination tree has one node per variable. Its parent is the earliest later neighbor in the filled graph. A Bayes net conditional can depend on **several** later neighbors. For example, $`\ell_1`$ has elimination-tree parent $`p_1`$, while its conditional depends on $`p_1,p_2,p_3`$.

![Grouping the conditional rows of R and the elimination tree into Bayes tree cliques](figures/bayes_tree.gif)

**Figure 5.** Yellow identifies the frontal variables of one clique and their rows of $`R`$. Read the tree from its root at the top. [Complete diagram](figures/bayes_tree.png) · [Play or pause](figures/bayes_tree.mp4)

The elimination order determines the root clique. In Figure 5, $`p_{11}`$ is eliminated last. When we process the saved conditionals in reverse order, $`p_{11}`$ starts the root clique. We then merge $`p_{10}`$, $`p_9`$ and $`\ell_5`$ into it.

For a clique $`C_i`$ with parent $`C_j`$, define its separator and **frontal variables** by

```math
S_i=C_i\cap C_j,\qquad F_i=C_i\setminus S_i.
```

Here the index $`i`$ refers to a clique, so its separator may serve several frontal variables. The root has an empty separator. Every variable is frontal in exactly one clique. The **Bayes tree** stores a conditional for each frontal set given its separator.

```math
p(\delta\mid z)=\prod_i p(\delta_{F_i}\mid\delta_{S_i},z).
```

| Tree | What each node represents | What connects two nodes |
|---|---|---|
| Elimination tree | One variable block | A variable and its earliest later neighbor in the filled graph |
| Clique tree | A maximal clique | A shared separator chosen so running intersection holds |
| Bayes tree | A clique with a Gaussian conditional for its frontal variables | A parent supplies the separator corrections needed by its child |

For example, the first landmark's clique shares $`p_3`$ with its parent. Suppress the fixed measurements and write the variable labels for their corrections. The chain rule groups three rows of the Bayes net into one conditional.

```math
\begin{aligned}
p(\ell_1,p_1,p_2\mid p_3)
={}&p(\ell_1\mid p_1,p_2,p_3)\\
&\cdot p(p_1\mid p_2,p_3)\,p(p_2\mid p_3).
\end{aligned}
```

### Construct the tree from the saved conditionals

Process variables in reverse elimination order. The later neighbors of each pivot have already been assigned to cliques. The earliest later neighbor identifies the parent clique that contains the separator.

```text
BuildBayesTree(order, later):
    for v in reverse(order):
        S ← later neighbors of v
        if S is empty:
            C ← new root with frontal set {v}
        else:
            P ← clique owning the earliest member of S in order
            if S equals all variables of P:
                add v to the frontal set of P
                C ← P
            else:
                C ← new child of P with frontal set {v} and separator S
        owner[v] ← C
```

Why merge when the sets are equal? Adding the pivot enlarges the entire parent clique. Otherwise the pivot connects only to a subset of that clique, and the subset becomes the separator of a new child.

### Solve one clique at a time

Group the rows for $`F_i`$ and retain their original order within the group. The corresponding conditional has residual

```math
R_{F_iF_i}\delta_{F_i}+R_{F_iS_i}\delta_{S_i}-d_{F_i}.
```

The root can solve for its frontal corrections immediately. Each child then receives its separator corrections and solves

```math
R_{F_iF_i}\delta_{F_i}
=d_{F_i}-R_{F_iS_i}\delta_{S_i}.
```

This is the back substitution of §4.3 grouped by clique. In **multifrontal factorization**, the computation runs in the opposite direction. A front gathers local factors and contributions from its children, eliminates its frontal variables together and passes a factor on the separator to its parent. Separate branches can be processed independently until their contributions meet.

[bayes_tree.cpp](examples/bayes_tree.cpp) groups rows of the existing Cholesky factor and verifies the root-to-leaf solve against full QR. The code illustrates the solve phase only.

## 5.6 · Which conditionals can we reuse?

Now bring back the loop closure from Figure 2. We already have a Bayes tree for the original measurements. Which conditionals must we revisit when the new factor arrives?

At a fixed linearization point, find the clique that owns each endpoint as a frontal variable. Mark both cliques and their ancestors up to the root. The remaining subtrees can keep their conditionals.

![Trajectory order marks all five cliques while endpoints last marks only the root](figures/locality.png)

**Figure 6.** Both orders start with the landmarks. Orange marks the region to revisit, blue marks reusable conditionals and green identifies the new observation. The trees show the factorization **before** the update.

On the left we eliminate poses in trajectory order. The owner of $`p_1`$ is the deepest leaf, so the path to the root visits all five cliques.

On the right the pose order is

```math
p_2,p_4,p_6,p_8,p_{10},p_3,p_5,p_7,p_9,p_1,p_{11}.
```

Both endpoints are frontal in the root. This order creates more fill in the original factorization, but the new likelihood depends only on root variables. Multiplying the root density by that likelihood and normalizing leaves the other eight conditionals unchanged.

**Reusing a conditional does not freeze its variables.** A new separator value can change a child's solution even when its conditional rows stay identical. [locality.cpp](examples/locality.cpp) checks the reusable rows of both $`R`$ and $`d`$ against a full refactorization. [Chapter 6](../06_nonlinear_and_incremental_optimization/) starts with the numerical update for this same observation.

## Run the computation

After [building](../README.md#run-the-experiments), run the examples from the repository root.

| Run | What to check |
|---|---|
| [`./build/graph_elimination`](examples/graph_elimination.cpp) | Compare each separator with the corresponding Cholesky row. |
| [`./build/chordal`](examples/chordal.cpp) | Test the original graph, the loop closure and its completion. |
| [`./build/ordering`](examples/ordering.cpp) | Compare fill, width and work for three orders. |
| [`./build/clique_tree`](examples/clique_tree.cpp) | Verify maximal cliques and running intersection. |
| [`./build/spanning_tree`](examples/spanning_tree.cpp) | Trace Kruskal’s edge choices and verify running intersection on both graphs. |
| [`./build/bayes_tree`](examples/bayes_tree.cpp) | Recover the linearized correction by solving clique conditionals. |
| [`./build/locality`](examples/locality.cpp) | Check which conditional rows survive the loop closure. |

To regenerate the three animations after [setting up Manim](../README.md#render-the-figures), run the following commands. Both GIF and MP4 files go to `build/animations`.

```sh
cmake --build build --target scene_data
python3 visuals/render.py build/scenes animations graph_elimination clique_tree bayes_tree
```

## Reading

- Blair and Peyton, *An Introduction to Chordal Graphs and Clique Trees*, §§2–4.
- Vandenberghe and Andersen, *Chordal Graphs and Semidefinite Optimization*, §§3–4, 6 and 8.
- Dellaert and Kaess, *Factor Graphs for Robot Perception*, §§3.3.4, 4.1–4.6 and 5.4.1–5.4.2.
- Kaess et al., *The Bayes Tree*, §§3–4.

[Full bibliography](../docs/references.md) · [Next chapter — nonlinear and incremental optimization](../06_nonlinear_and_incremental_optimization/)
