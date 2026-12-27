#include "linearize.hpp"
#include "triangular.hpp"
#include "panels.hpp"

// Each Cholesky step eliminates one scalar coordinate of the correction.
// At each step the remaining block is a Schur complement.
MatrixXd cholesky(MatrixXd remaining) {
    const int n = remaining.rows();
    MatrixXd R = MatrixXd::Zero(n, n);
    for (int k = 0; k < n; ++k) {
        check(remaining(k, k) > 0, "expected a positive pivot");
        R(k, k) = std::sqrt(remaining(k, k));
        for (int j = k + 1; j < n; ++j) {
            R(k, j) = remaining(k, j) / R(k, k);
        }
        // Trailing Schur complement S = C - w w^T, with w_i = R(k,i).
        for (int i = k + 1; i < n; ++i) {
            for (int j = k + 1; j < n; ++j) {
                remaining(i, j) -= R(k, i) * R(k, j);
            }
        }
        if (k == 0) {
            std::cout << "Schur complement after eliminating the first coordinate\n"
                      << remaining.bottomRightCorner(n - 1, n - 1) << '\n';
        }
    }
    return R;
}

VectorXd forward_substitute(const MatrixXd& L, const VectorXd& rhs) {
    VectorXd y(rhs.size());
    for (int i = 0; i < y.size(); ++i) {
        double remaining = rhs(i);
        for (int j = 0; j < i; ++j) {
            remaining -= L(i, j) * y(j);
        }
        y(i) = remaining / L(i, i);
    }
    return y;
}

int main(int argc, char** argv) {
    const Problem data;
    const VectorXd q0 = initial_state();
    const auto [A, b] = linearize(q0);
    const MatrixXd Lambda = A.transpose() * A;
    const VectorXd eta = A.transpose() * b;

    // Lambda delta = eta becomes Rᵀ y = eta followed by R delta = y.
    const MatrixXd R = cholesky(Lambda);
    const VectorXd y = forward_substitute(R.transpose(), eta);
    const VectorXd delta = back_substitute(R, y);
    const VectorXd updated = q0 + delta;
    std::cout << "R\n"
              << R << "\ny = " << y.transpose() << "\nCorrection " << delta.transpose()
              << "\nUpdated state " << updated.transpose() << '\n';
    check((R.transpose() * R).isApprox(Lambda), "Cholesky");
    check((R.transpose() * y).isApprox(eta), "transformed right-hand side");
    check(delta.isApprox(data.solve()), "Cholesky and QR give the same linearized correction");

    // For w selecting p2x - p1x, the local variance is wᵀ Lambda⁻¹ w = ||R⁻ᵀ w||².
    VectorXd w = VectorXd::Zero(A.cols());
    w(slam::pose_offset(0)) = -1;
    w(slam::pose_offset(1)) = 1;
    const double variance = forward_substitute(R.transpose(), w).squaredNorm();
    std::cout << "Displacement variance " << variance << '\n';
    check(std::abs(variance - w.dot(Lambda.inverse() * w)) < 1e-10, "variance");

    if (argc > 1) {
        using namespace figures;
        Plot plot(argc, argv, 374);
        panel(plot, 38, "(a)   Information   [ Λ | η ]", augment(Lambda, eta), states, states, "η");
        panel(plot, 414, "(b)   Square-root information   [ R | y ]", augment(R, y), states, states,
              "y");
        plot.finish();
    }
}
