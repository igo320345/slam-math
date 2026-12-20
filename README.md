# SLAM math

How does a noisy bearing become a row of a triangular system? Follow three poses and two landmarks from the *SLAM Handbook*, Chapter 1, through Gaussian inference, numerical factorization and graph elimination.

## Topics by chapter

Each chapter combines notes and C++ experiments. Topics marked *planned* still need a worked example.

### [1 · Probability theory](01_probability_theory/)

- Joint, marginal and conditional probability density functions
- Joint factorization, marginalization and conditional independence
- Bayes' rule, prior, likelihood, evidence and posterior
- Scalar and multivariate Gaussian densities
- Gaussian inference, conditioning and marginalization via the Schur complement
- Information matrix, information vector and information-form marginals
- Landmark SLAM posterior, odometry and bearing likelihoods
- MAP estimation and nonlinear least squares via the negative log posterior
- Posterior factors, covariance and information matrices for three poses and two landmarks

Run `./build/bayes`, `./build/gaussian`, `./build/probability` and `./build/matrices` from the repository root.

### [2 · Numerical linear algebra](02_numerical_linear_algebra/)

- Linearization of the nonlinear MAP objective and whitening
- Normal equations and the information matrix
- Symmetric Gaussian elimination, Cholesky factorization, forward and back substitution
- QR factorization by Householder reflections, modified Gram–Schmidt and Givens rotations
- Square-root information, Gaussian conditionals and the state update
- Schur complement, joint PDF factorization and landmark marginalization

Run `./build/dense`, `./build/elimination`, `./build/qr` and `./build/schur` from the repository root.

### [3 · Sparse linear algebra](03_sparse_linear_algebra/)

- Sparse QR
- Sparse Cholesky
- Fill-in
- Variable ordering
- Symbolic and numerical factorization
- Elimination trees
- Sparse matrix representation
- Sparsity patterns

Run `./build/sparse` from the repository root.

### [4 · Probabilistic graphical models](04_probabilistic_graphical_models/)

- Bayes nets
- Markov random fields
- Factor graphs
- Variable elimination
- Marginalization
- Gaussian factor graphs
- Factor graph to linear system conversion
- Gaussian conditionals

Run `./build/factors` from the repository root.

### [5 · Graph theory](05_graph_theory/)

- Cliques
- Chordal graphs
- Graph triangulation
- Perfect elimination ordering
- Clique trees
- Bayes trees
- Vertex elimination
- Maximum cardinality search *(planned)*
- Running intersection property

Run `./build/trees` from the repository root.

### [6 · Nonlinear and incremental optimization](06_nonlinear_and_incremental_optimization/)

- Gauss–Newton
- Levenberg–Marquardt
- Lie groups and Lie algebras with SE(2)
- Incremental QR
- Fluid relinearization
- Incremental variable reordering
- Nonlinear least squares
- Linearization
- Manifold optimization
- Robust cost functions *(planned)*
- Bayes tree updates using fixed landmark subtrees
- Incremental smoothing through separate QR and local update examples

Run `./build/incremental`, `./build/local`, `./build/poses` from the repository root.

## Run the experiments

Use a C++17 compiler, CMake 3.16 or newer and Eigen with its CMake package installed. Eigen is the only library dependency.

```sh
cmake -S . -B build
cmake --build build -j 2
(cd build && ctest --output-on-failure)
./build/probability
cmake --build build --target figures
```

Each executable prints the computation and runs numerical checks. Pass an optional SVG path to save one figure. The figures target regenerates all chapter images.

## The running experiment

![The three poses and two landmarks](01_probability_theory/figures/probability.svg)

The [shared model](common/problem.hpp) implements the graph of *SLAM Handbook* Figures 1.1–1.3. The state $x=(p_1,p_2,p_3,\ell_1,\ell_2)$ has three planar poses and two 2D landmark positions. All numerical data are illustrative. [Chapter 1](01_probability_theory/) introduces the priors and observations. The C++ model supplies their values and noise levels.

- $z_1$ measures the first pose. $z_2,z_3$ observe $\ell_1$ from $p_1,p_2$. $z_4$ observes $\ell_2$ from $p_3$.
- Bearings use $h(p,\ell)=\operatorname{atan2}(\ell_y-p_y,\ell_x-p_x)$ in world coordinates, following Eq. (1.13).
- Measured odometry $o_t$ has prediction $p_{t+1}-p_t$, following Eq. (1.16).

[Chapter 2](02_numerical_linear_algebra/) linearizes these nine factors into a Jacobian with one block row per factor and one block column per variable. Chapters 3–6 reuse the resulting system for sparse and incremental experiments. Chapter 6 also has a separate SE(2) demonstration.

## Literature

[Books and articles by chapter](docs/references.md)
