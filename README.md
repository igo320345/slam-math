# SLAM math

How does a noisy distance measurement turn into a row of a triangular matrix? Follow seven unknowns through Gaussian inference, numerical factorization and graph elimination. The final chapter adds a loop closure and a separate planar pose problem.

## Topics by chapter

Each chapter combines notes and C++ experiments. Topics marked *planned* still need a worked example.

### [1 · Probability theory](01_probability_theory/)

- Joint, marginal and conditional probability density functions
- Joint factorization, marginalization and conditional independence
- Bayes' rule, prior, likelihood, evidence and posterior
- Scalar and multivariate Gaussian densities
- Gaussian inference, conditioning and marginalization via the Schur complement
- Information matrix, information vector and information-form marginals
- Landmark SLAM posterior, probabilistic motion and sensor models
- MAP estimation and nonlinear least squares via the negative log posterior
- Posterior factors, covariance and information matrices for five poses and two landmarks

Run `./build/bayes`, `./build/gaussian`, `./build/probability` and `./build/matrices` from the repository root.

### [2 · Numerical linear algebra](02_numerical_linear_algebra/)

- Gaussian elimination
- QR factorization
- Cholesky factorization
- Givens rotations
- Schur complement
- Householder transformations
- Back substitution
- Least squares
- Normal equations
- Numerical stability and conditioning (notes only)

Run `./build/dense` from the repository root.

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

Each executable prints the computation and runs numerical checks. Pass an optional SVG path to save one figure. The figures target regenerates all chapter images. Blue cells indicate entries with magnitude at least $10^{-10}$. Gray cells are below that display threshold.

## The running experiment

[Problem](common/problem.hpp) uses the column order $x_0,x_1,x_2,x_3,x_4,l_1,l_2$. All positions are in metres along a line. Each independent measurement has standard deviation 1 m.

| Reading | Model | Values in row order |
|---|---|---|
| Anchor | $x_0$ | 0 |
| Odometry | $x_{i+1}-x_i$ | 1, 1, 1, 1 |
| First landmark | $l_1-x_0, l_1-x_1$ | 2, 0.8 |
| Second landmark | $l_2-x_3, l_2-x_4$ | 2, 1.3 |

![Running factor graph](04_probabilistic_graphical_models/figures/factors.svg)

The first two landmark observations suggest a displacement of 1.2 m. Odometry says 1 m. Subtracting two independent readings doubles the variance, so the landmark displacement gets half the weight. The compromise is $(1+1.2/2)/(1+1/2)=1.06667$ m. Look for that number in the examples in Chapters 2–4.

The full estimate is approximately $(0,1.06667,2.06667,3.06667,3.96667,1.93333,5.16667)$. Remove the anchor and translating every position by the same amount leaves all residuals unchanged. The resulting rank deficiency breaks the positive-definite solves used here.

## Literature

[Books and articles by chapter](docs/references.md)
