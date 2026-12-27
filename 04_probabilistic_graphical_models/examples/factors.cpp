#include "scene.hpp"

int main(int argc, char** argv) {
    constexpr int np = slam::poses, n = slam::variables, nl = slam::landmarks;
    const Problem data;
    const MatrixXd Lambda = data.Lambda();
    const VectorXd eta = data.eta();

    // Given the pose corrections and measurements, the landmark corrections
    // have conditional mean h - K * delta_p.
    const MatrixXd B = Lambda.bottomLeftCorner(np, nl);
    const auto D = Lambda.topLeftCorner(nl, nl).llt();
    const MatrixXd K = D.solve(B.transpose());
    const VectorXd h = D.solve(eta.head(nl));
    // Marginalizing the landmarks gives the pose system S * delta_p = g.
    const MatrixXd S = Lambda.bottomRightCorner(np, np) - B * K;
    const VectorXd g = eta.tail(np) - B * h;
    const VectorXd poses = S.llt().solve(g);
    VectorXd delta(n);
    delta << h - K * poses, poses;
    check(delta.isApprox(data.solve()), "joint recovery");
    check(S.inverse().isApprox(Lambda.inverse().bottomRightCorner(np, np)), "marginal");
    std::cout << "Conditional offset " << h.transpose() << "\nK\n"
              << K << "\nPose precision\n"
              << S << "\nCorrection " << delta.transpose() << '\n';

    if (argc > 1) {
        scene(argc, argv, slam::initial_state(), true);
    }
}
