#include "panels.hpp"

int main(int argc, char** argv) {
    // The nonlinear posterior is approximated at the Chapter 1 candidate.
    const auto [A,b] = slam::linearize(slam::initial_state());
    MatrixXd Lambda = MatrixXd::Zero(A.cols(), A.cols());
    for (int i = 0; i < A.rows(); ++i) {
        const VectorXd row = A.row(i).transpose();
        Lambda += row * row.transpose();
    }
    check(Lambda.llt().info() == Eigen::Success, "local information matrix");
    const MatrixXd Sigma = Lambda.inverse();
    std::cout << "Local covariance\n" << Sigma << "\nLocal information\n" << Lambda << '\n';
    check((Lambda*Sigma).isApprox(MatrixXd::Identity(A.cols(),A.cols())), "inverse");
    const double variance = Sigma(0,0) + Sigma(3,3) - 2*Sigma(0,3);
    std::cout << "Horizontal displacement variance " << variance << '\n';
    check(Lambda(0,6)==0 && std::abs(Sigma(0,6))>1e-5, "indirect correlation");
    if (argc > 1) {
        using namespace figures;
        Plot plot(argc, argv, 374);
        panel(plot,38,"(a)   Local covariance Σ",Sigma,states,states);
        panel(plot,414,"(b)   Local information Λ",Lambda,states,states);
        plot.finish();
    }
}
