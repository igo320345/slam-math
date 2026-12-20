#include "linearize.hpp"
#include "triangular.hpp"
#include "panels.hpp"

// Eliminate one variable at a time from the symmetric positive definite system.
// At each step the remaining block is a Schur complement.
MatrixXd cholesky(MatrixXd remaining) {
    const int n = remaining.rows();
    MatrixXd R = MatrixXd::Zero(n,n);
    for (int k = 0; k < n; ++k) {
        check(remaining(k,k) > 0, "expected a positive pivot");
        R(k,k) = std::sqrt(remaining(k,k));
        for (int j = k+1; j < n; ++j) {
            R(k,j) = remaining(k,j) / R(k,k);
        }
        for (int i = k+1; i < n; ++i) {
            for (int j = k+1; j < n; ++j) {
                remaining(i,j) -= R(k,i) * R(k,j);
            }
        }
        if (k == 0) std::cout << "After eliminating x0\n" << remaining.bottomRightCorner(n-1,n-1) << '\n';
    }
    return R;
}

VectorXd forward_substitute(const MatrixXd& L, const VectorXd& rhs) {
    VectorXd d(rhs.size());
    for (int i = 0; i < d.size(); ++i) {
        double remaining = rhs(i);
        for (int j = 0; j < i; ++j) remaining -= L(i,j) * d(j);
        d(i) = remaining / L(i,i);
    }
    return d;
}

int main(int argc, char** argv) {
    const Problem data;
    const VectorXd q0 = initial_state();
    const auto [A,b] = linearize(q0);
    const MatrixXd Lambda = A.transpose() * A;
    const VectorXd eta = A.transpose() * b;

    // Lambda delta = eta becomes Rᵀ d = eta followed by R delta = d.
    const MatrixXd R = cholesky(Lambda);
    const VectorXd d = forward_substitute(R.transpose(), eta);
    const VectorXd delta = back_substitute(R,d);
    const VectorXd updated = q0 + delta;
    std::cout << "R\n" << R << "\nd = " << d.transpose()
              << "\nCorrection " << delta.transpose() << "\nUpdated state " << updated.transpose() << '\n';
    check((R.transpose() * R).isApprox(Lambda), "Cholesky");
    check((R.transpose() * d).isApprox(eta), "transformed right-hand side");
    check(delta.isApprox(data.solve()), "updated MAP state");

    // Local uncertainty of the horizontal odometry displacement.
    VectorXd w = VectorXd::Zero(A.cols());
    w(0) = -1;
    w(3) = 1;
    const double variance = forward_substitute(R.transpose(), w).squaredNorm();
    std::cout << "Displacement variance " << variance << '\n';
    check(std::abs(variance - w.dot(Lambda.inverse()*w)) < 1e-10, "variance");

    if (argc > 1) {
        using namespace figures;
        Plot plot(argc, argv, 374);
        panel(plot, 38, "(a)   Information   [ Λ | η ]", augment(Lambda,eta), states, states, "η");
        panel(plot, 414, "(b)   Square-root information   [ R | d ]", augment(R,d), states, states, "d");
        plot.finish();
    }
}
