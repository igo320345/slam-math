# References

## 1 · Probability theory

- Sebastian Thrun, Wolfram Burgard and Dieter Fox. *Probabilistic Robotics*. §2.2 covers probability and Bayes’ rule. §§5.4 and 6.6 describe odometry and feature observations.
- Timothy D. Barfoot. *State Estimation for Robotics*. Second edition draft. §2.1 introduces densities and Bayesian inference. §§2.2.1–2.2.5 cover joint Gaussians, conditionals, information form and marginals.
- Luca Carlone, Ayoung Kim, Timothy Barfoot, Daniel Cremers and Frank Dellaert, editors. *SLAM Handbook: From Localization and Mapping to Spatial Intelligence*. §§1.1.1–1.1.2 introduce landmark SLAM. §§1.2.1–1.2.3 turn the posterior into a nonlinear least-squares objective.
- Dellaert and Kaess. *Factor Graphs for Robot Perception*. §§2.1–2.2 formulate landmark SLAM and MAP inference.

## 2 · Numerical linear algebra

- Lloyd N. Trefethen and David Bau III. *Numerical Linear Algebra*. SIAM, 1997. Lectures 7–8 cover QR and Gram–Schmidt, 10–11 cover Householder triangularization and least squares, and 20 and 23 cover Gaussian elimination and Cholesky factorization.
- *SLAM Handbook*. §§1.3.1–1.3.3 cover linearization, the linear least-squares system and its factorization.
- Dellaert and Kaess. *Factor Graphs for Robot Perception*. §§2.2–2.4 connect MAP inference to whitening and direct least-squares solvers.
- Barfoot. *State Estimation for Robotics*. Second edition draft. §2.2.5 gives the Schur complement for Gaussian marginalization.

## 3 · Sparse linear algebra

- *SLAM Handbook*. §§1.5.1–1.5.3 connect the Jacobian and information matrix to sparse factorization. Figure 1.9 compares two orderings.
- Frank Dellaert and Michael Kaess. *Factor Graphs for Robot Perception*. §§3.1.2–3.1.3 explain the two sparsity patterns. §§4.1–4.4 cover computational cost, ordering and fill-in.
- Timothy A. Davis, Sivasankaran Rajamanickam and Wissam M. Sid-Lakhdar. *A Survey of Direct Methods for Sparse Linear Systems*. §§4.1–4.3 cover elimination trees and symbolic factorization. See §5.2 for up-looking Cholesky, §§7.1–7.3 for sparse QR and §§8.4–8.5 for minimum degree orderings.
- Frank Dellaert and Michael Kaess. *Square Root SAM: Simultaneous Localization and Mapping via Square Root Information Smoothing*. §§5.1–5.3 connect matrix structure and ordering to fill-in.

## 4 · Probabilistic graphical models

- *SLAM Handbook*. §§1.5.1–1.5.2 relate matrices to graphs. §§1.6.1–1.6.3 show how elimination produces a Gaussian Bayes net.
- Frank Dellaert and Michael Kaess. *Factor Graphs for Robot Perception*. §§3.1.2–3.1.3 introduce the graphical representations. §§3.2–3.4 derive variable elimination, partial QR and back substitution.
- Daphne Koller and Nir Friedman. *Probabilistic Graphical Models: Principles and Techniques*. §§3.2–3.3 and 4.2–4.3 explain conditional independence in Bayesian and Markov networks. §§9.2–9.3 cover variable elimination.
- Frank Dellaert. *Factor Graphs and GTSAM: A Hands-on Introduction*. §§1–2 introduce factor graphs and motion factors. §5 builds a landmark SLAM graph.

## 5 · Graph theory

- *SLAM Handbook*. §§1.5.3 and 1.6.1–1.6.3 connect sparse factorization, elimination and Gaussian conditionals.
- Dellaert and Kaess. *Factor Graphs for Robot Perception*. §3.3.4 covers multifrontal QR, §§4.1–4.6 cover ordering and fill, and §§5.4.1–5.4.2 introduce Bayes trees and their updates.
- Davis, Rajamanickam and Sid-Lakhdar. *A Survey of Direct Methods for Sparse Linear Systems*. §§4.1–4.3 cover elimination trees and symbolic analysis. See §5.2 for up-looking Cholesky and §§8.4–8.5 for minimum degree heuristics.
- Jean R. S. Blair and Barry W. Peyton. *An Introduction to Chordal Graphs and Clique Trees*. §§2–4 cover chordal graphs, clique trees and separators.
- Lieven Vandenberghe and Martin S. Andersen. *Chordal Graphs and Semidefinite Optimization*. §§3–4 cover chordality and perfect elimination orderings. §§6 and 8 connect graph elimination to sparse matrices.
- Michael Kaess, Viorela Ila, Richard Roberts and Frank Dellaert. *The Bayes Tree: An Algorithmic Foundation for Probabilistic Robot Mapping*. §3 constructs the Bayes tree. §4 shows how to update it incrementally.

## 6 · Nonlinear and incremental optimization

- Giorgio Grisetti, Rainer Kümmerle, Cyrill Stachniss and Wolfram Burgard. *A Tutorial on Graph-Based SLAM*. §§II and IV connect the probabilistic formulation to nonlinear graph optimization.
- Joan Solà, Jérémie Deray and Dinesh Atchuthan. *A micro Lie theory for state estimation in robotics*. §§II–III introduce Lie groups and differentiation on manifolds. Appendix C gives the formulas for planar rigid motion in SE(2).
- Nived Chebrolu, Thomas Läbe, Olga Vysotska, Jens Behley and Cyrill Stachniss. *Adaptive Robust Kernels for Non-Linear Least Squares Problems*. §III derives the adaptive kernel. §IV evaluates its response to outliers.
- Michael Kaess, Ananth Ranganathan and Frank Dellaert. *iSAM: Incremental Smoothing and Mapping*. §§III–IV cover incremental updates, loop closures and nonlinear measurements.
- Michael Kaess, Hordur Johannsson, Richard Roberts, Viorela Ila, John Leonard and Frank Dellaert. *iSAM2: Incremental Smoothing and Mapping Using the Bayes Tree*. §§3.2–3.4 cover Bayes tree construction, updates and ordering. §4 presents the iSAM2 algorithm.
- Dellaert and Kaess. *Factor Graphs for Robot Perception*. §§2.5.2–2.5.3 cover Gauss–Newton and Levenberg–Marquardt, §5.4 covers incremental smoothing and §6.3 covers Lie groups and retractions.
