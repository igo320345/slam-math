# SLAM math

How can a robot estimate its trajectory and build a map from noisy measurements? Explore the mathematics of simultaneous localization and mapping (SLAM) through short notes, C++ experiments and visualizations.

The first five chapters follow [one robot](common/problem.hpp) through eleven poses as it observes five landmarks. Each chapter looks at the same estimation problem from a different mathematical perspective.

## Prerequisites

You should be comfortable with matrix multiplication, transposes, linear systems, partial derivatives and basic integration. Chapter 1 introduces probability densities and Gaussian inference. No prior SLAM experience is needed.

The notes and figures can be read directly on GitHub. To run the examples, you’ll need basic C++ and the tools listed under [Run the experiments](#run-the-experiments). Manim is only needed to regenerate the visuals.

## Chapters

### [1 · Probability theory](01_probability_theory/)

Combine prior knowledge, odometry and bearing observations using Bayesian inference. Express maximum a posteriori (MAP) estimation as nonlinear least squares.

![Prior, measurement likelihood and posterior for the robot’s initial horizontal position](01_probability_theory/figures/bayes.png)

### [2 · Numerical linear algebra](02_numerical_linear_algebra/)

Linearize the nonlinear objective and compute one state correction with QR or Cholesky factorization. Use the Schur complement to marginalize past poses.

![Block patterns of the whitened Jacobian and the information matrix in the normal equations](02_numerical_linear_algebra/figures/dense.png)

### [3 · Sparse linear algebra](03_sparse_linear_algebra/)

See how variable ordering changes fill-in and how elimination trees predict the sparsity of the triangular factor.

![The landmark-first ordering creates five orange fill blocks, while block COLAMD creates none in this example](03_sparse_linear_algebra/figures/sparse.png)

### [4 · Probabilistic graphical models](04_probabilistic_graphical_models/)

Read conditional independence from factor graphs, Markov random fields and Bayes nets. Convert a factor graph into a Bayes net by variable elimination and use back substitution to find the MAP correction for the linearized Gaussian model.

![The square-root information matrix and its Gaussian Bayes net, with corresponding fill blocks and arrows in orange](04_probabilistic_graphical_models/figures/bayes_net.png)

### [5 · Graph theory](05_graph_theory/)

Predict fill from graph elimination, group Gaussian conditionals into a Bayes tree and see which cliques a loop closure affects.

![Square-root information matrix, elimination tree and Bayes tree for the landmark-first order](05_graph_theory/figures/bayes_tree.png)

### [6 · Nonlinear and incremental optimization](06_nonlinear_and_incremental_optimization/) (TODO)

Gauss–Newton, Levenberg–Marquardt, optimization on manifolds and incremental smoothing.

## Run the experiments

Use a C++17 compiler, CMake 3.16 or newer and Eigen with its CMake package installed. Eigen is the only library dependency for the C++ examples.

From the repository root, build the examples, run the numerical checks and start the Chapter 1 experiment.

```sh
cmake -S . -B build
cmake --build build -j 2
(cd build && ctest --output-on-failure)
./build/probability
```

## Render the figures

The repository includes the rendered figures. To regenerate them from the C++ computations, install Python, Cairo, Pango, LaTeX and `dvisvgm`, then set up [Manim](visuals/render.py) in a virtual environment.

```sh
python3 -m venv build/venv
source build/venv/bin/activate
python3 -m pip install -r visuals/requirements.txt
cmake --build build --target figures
```

To render just the QR diagram, run

```sh
cmake --build build --target draw_qr
python3 visuals/render.py build/scenes figures qr
```

To render the MP4 animations in `build/animations`, install FFmpeg and run

```sh
cmake --build build --target animations
```

## License

The [MIT License](LICENSE) covers the code, notes, figures and animations in this repository.

## References

[Books and articles by chapter, with suggested sections](docs/references.md)
