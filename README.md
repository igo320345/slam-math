# SLAM math

How does a noisy bearing become a row of a triangular system? Follow an expanded version of the landmark model in Chapter 1 of the *SLAM Handbook*, through Gaussian inference, numerical factorization and graph elimination.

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
- Posterior factors, covariance and information matrices for eleven poses and five landmarks

Run `./build/bayes`, `./build/gaussian`, `./build/probability` and `./build/matrices` from the repository root.

### [2 · Numerical linear algebra](02_numerical_linear_algebra/)

- Linearization of the nonlinear MAP objective and whitening
- Normal equations and the information matrix
- Symmetric Gaussian elimination, Cholesky factorization, forward and back substitution
- QR factorization by Householder reflections, modified Gram–Schmidt and Givens rotations
- Square-root information, Gaussian conditionals and the state update
- Schur complement, joint PDF factorization and marginalization of previous poses
- Fill-in in the current pose and map after marginalizing the pose history

Run `./build/dense`, `./build/elimination`, `./build/qr`, `./build/schur` and `./build/reduction` from the repository root.

### [3 · Sparse linear algebra](03_sparse_linear_algebra/)

- Why smoothing and mapping is sparse
- Block structure of the Jacobian and information matrix
- How variable order affects fill-in during square root factorization
- Landmark-first and block COLAMD orderings
- Sparse Cholesky and sparse QR
- Symbolic analysis, elimination trees and fill prediction
- How sparsity saves memory and computation

Run `./build/permutation`, `./build/sparse` and `./build/etree` from the repository root.

### [4 · Probabilistic graphical models](04_probabilistic_graphical_models/)

- Bayes nets
- From the information matrix to an undirected graph
- Markov random fields
- Factor graphs
- Variable elimination, separators and elimination trees
- Marginalization
- Gaussian factor graphs
- Factor graph to linear system conversion
- Gaussian conditionals

Run `./build/connections`, `./build/factors`, `./build/partial` and `./build/ordering` from the repository root.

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

Use a C++17 compiler, CMake 3.16 or newer and Eigen with its CMake package installed. Eigen is the only library dependency for the C++ examples.

```sh
cmake -S . -B build
cmake --build build -j 2
(cd build && ctest --output-on-failure)
./build/probability
```

Each executable prints the computation and runs numerical checks. The chapter images are included in the repository.

## Render the figures

The C++ examples export their computed geometry as SVG files in `build/scenes`. The [Manim renderer](visuals/render.py) builds each scene from that geometry. Titles, tick labels, legends and equations all use Manim’s default LaTeX font family.

Use Python with Cairo, Pango, LaTeX and `dvisvgm`. Install the rendering dependencies in a virtual environment and activate it before building the figures.

```sh
python3 -m venv build/venv
source build/venv/bin/activate
python3 -m pip install -r visuals/requirements.txt
cmake --build build --target figures
```

To render just the QR diagram, run

```sh
cmake --build build --target scene_data
python3 visuals/render.py build/scenes figures qr
```

The optional `animations` target uses the same Manim scenes with FFmpeg to produce MP4s in `build/animations`.

## The running experiment

![The eleven poses and five landmarks](01_probability_theory/figures/probability.png)

The [shared model](common/problem.hpp) extends the graph in *SLAM Handbook* Figures 1.1–1.3 to eleven planar poses and five landmarks. The state is $`x=(\ell_1,\ldots,\ell_5,p_1,\ldots,p_{11})`$.

All numerical data are illustrative. [Chapter 1](01_probability_theory/) introduces the priors and observations. The C++ model supplies their values and noise levels.

- $`z_1`$ measures the first pose. Each landmark is observed from three consecutive poses. Neighboring groups share a pose.

- Bearings use $`h(p,\ell)=\mathrm{atan2}(\ell_y-p_y,\ell_x-p_x)`$ in world coordinates, following Eq. (1.13).
- Measured odometry $`o_t`$ has prediction $`p_{t+1}-p_t`$, following Eq. (1.16).

[Chapter 2](02_numerical_linear_algebra/) linearizes each prediction $`h_i(x_i)`$ at $`x_i^0`$ and whitens its measurement Jacobian $`H_i`$ and prediction error. This gives the system $`A\delta\approx b`$ with one block row per factor and one block column per variable. Chapters 3–6 reuse the resulting system for sparse and incremental experiments. Chapter 6 also has a separate SE(2) demonstration.

## Literature

[Books and articles by chapter](docs/references.md)
