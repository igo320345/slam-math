#include "density.hpp"
#include "plot_matrices.hpp"

// §1.7. Use the same variable order for the equations, code and figure.
enum Variable { x0, x1, x2, x3, x4, l1, l2, count };

// A relative measurement has residual (to - from) - reading.
// Its squared term adds +1 to each diagonal and -1 to each cross term,
// scaled by the precision. The reading affects b, not A.
void add_relative_factor(MatrixXd& A, Variable from, Variable to, double variance) {
    const double precision = 1.0 / variance;
    A(from, from) += precision;
    A(to, to)     += precision;
    A(from, to)   -= precision;
    A(to, from)   -= precision;
}

// Evaluate the nine PDFs at the candidate in §1.7. Each variance is one.
void check_negative_log() {
    const double x[] = {0, 1, 2, 3, 4};
    const double l[] = {2, 5};
    const double u[] = {1, 1, 1, 1};

    double weight = normal(x[0], 0, 1);
    for (int t = 1; t <= 4; ++t) {
        weight *= normal(x[t], x[t-1] + u[t-1], 1);
    }
    weight *= normal(2.0, l[0] - x[0], 1);
    weight *= normal(0.8, l[0] - x[1], 1);
    weight *= normal(2.0, l[1] - x[3], 1);
    weight *= normal(1.3, l[1] - x[4], 1);

    const double log_constant = 9 * 0.5 * std::log(2 * std::acos(-1.0));
    const double cost = -std::log(weight) - log_constant;
    std::cout << "Negative log minus constant = " << cost << '\n';
    check(std::abs(cost - 0.065) < 1e-12, "candidate cost");
}

int main(int argc, char** argv) {
    const double prior_variance = 1.0;
    const double motion_variance = 1.0;
    const double sensor_variance = 1.0;
    MatrixXd A = MatrixXd::Zero(count, count);

    // Prior p(x0) and four motion PDFs.
    A(x0, x0) = 1.0 / prior_variance;
    add_relative_factor(A, x0, x1, motion_variance);
    add_relative_factor(A, x1, x2, motion_variance);
    add_relative_factor(A, x2, x3, motion_variance);
    add_relative_factor(A, x3, x4, motion_variance);
    std::cout << "Pose information before observations\n" << A.topLeftCorner(5, 5) << '\n';

    // Each observation directly couples one pose to one landmark.
    add_relative_factor(A, x0, l1, sensor_variance);
    add_relative_factor(A, x1, l1, sensor_variance);
    add_relative_factor(A, x3, l2, sensor_variance);
    add_relative_factor(A, x4, l2, sensor_variance);

    // The anchor makes the full joint PDF proper. We want every covariance
    // entry for the figure, so form the full inverse for this small example.
    check(A.llt().info() == Eigen::Success, "joint precision must be positive definite");
    const MatrixXd Sigma = A.inverse();
    std::cout << "Joint information A\n" << A << "\nJoint covariance Sigma\n" << Sigma
              << "\nA(x0,x2) = " << A(x0, x2) << ", Sigma(x0,x2) = " << Sigma(x0, x2)
              << "\nSigma(l1,l2) = " << Sigma(l1, l2) << '\n';

    // Compare the full matrix with the nine factors used by later chapters.
    check(A.isApprox(Problem().H()), "factor contributions");
    check((A * Sigma).isApprox(MatrixXd::Identity(count, count)), "inverse");

    // Var(x1 - x0) must agree with the scalar derivation in probability.cpp.
    const double variance_d = Sigma(x1, x1) + Sigma(x0, x0) - 2 * Sigma(x0, x1);
    std::cout << "Var(x1 - x0) = " << variance_d << '\n';
    check(std::abs(variance_d - 2.0 / 3.0) < 1e-12, "displacement variance");

    check_negative_log();
    if (argc > 1) plot_matrices(argc, argv, Sigma, A);
}
