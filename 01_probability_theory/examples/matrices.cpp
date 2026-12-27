#include "panels.hpp"

int main(int argc, char** argv) {
    // Preview §2.2 by forming the local Gaussian for corrections about the initial state.
    const auto [A, b] = slam::linearize(slam::initial_state());
    MatrixXd Lambda = MatrixXd::Zero(A.cols(), A.cols());
    for (int i = 0; i < A.rows(); ++i) {
        const VectorXd row = A.row(i).transpose();
        Lambda += row * row.transpose();
    }
    check(Lambda.llt().info() == Eigen::Success, "local information matrix");
    const MatrixXd Sigma = Lambda.inverse();
    std::cout << "Local covariance\n" << Sigma << "\nLocal information\n" << Lambda << '\n';
    check((Lambda * Sigma).isApprox(MatrixXd::Identity(A.cols(), A.cols())), "inverse");
    const int i = slam::pose_offset(0), j = slam::pose_offset(1), k = slam::pose_offset(2);
    // Var(p2x - p1x) includes the covariance between the two pose corrections.
    const double variance = Sigma(i, i) + Sigma(j, j) - 2 * Sigma(i, j);
    std::cout << "Horizontal displacement variance " << variance << '\n';
    check(Lambda(i, k) == 0 && std::abs(Sigma(i, k)) > 1e-5, "indirect correlation");
    if (argc > 1) {
        using namespace figures;
        Plot plot(argc, argv, 374);
        panel(plot, 38, "(a)   Local covariance Σ", Sigma, states, states);
        panel(plot, 414, "(b)   Local information Λ", Lambda, states, states);
        plot.finish();
    }
}
