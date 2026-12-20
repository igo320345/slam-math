#include "linearize.hpp"
#include "panels.hpp"

int main(int argc, char** argv) {
    const Problem data;
    const VectorXd q0 = initial_state();
    const auto [A,b] = linearize(q0);
    const MatrixXd Lambda = A.transpose() * A;
    const VectorXd eta = A.transpose() * b;

    // §2.6. Partition the information form in the order (poses, landmarks).
    const MatrixXd Lambda_pp = Lambda.topLeftCorner(9,9);
    const MatrixXd Lambda_pl = Lambda.topRightCorner(9,4);
    const MatrixXd Lambda_ll = Lambda.bottomRightCorner(4,4);
    const VectorXd eta_p = eta.head(9);
    const VectorXd eta_l = eta.tail(4);

    // Complete the square in l. The conditional mean is h - K delta_p.
    const auto landmark_factor = Lambda_ll.llt();
    const MatrixXd K = landmark_factor.solve(Lambda_pl.transpose());
    const VectorXd h = landmark_factor.solve(eta_l);

    // Integrating out l changes both information parameters.
    const MatrixXd S = Lambda_pp - Lambda_pl * K;
    const VectorXd g = eta_p - Lambda_pl * h;
    const VectorXd delta_p = S.llt().solve(g);
    const VectorXd delta_l = h - K * delta_p;
    std::cout << "Marginal pose information\n" << S << "\ng = " << g.transpose()
              << "\ndelta_p = " << delta_p.transpose() << "\ndelta_l = " << delta_l.transpose() << '\n';

    // QR gives the same marginal if we eliminate the landmark columns first.
    MatrixXd landmark_first(19,13);
    landmark_first << A.rightCols(4), A.leftCols(9);
    const auto qr = landmark_first.householderQr();
    const MatrixXd R = qr.matrixQR().topRows(13).triangularView<Eigen::Upper>();
    const VectorXd d = qr.householderQ().adjoint() * b;
    const MatrixXd R_p = R.bottomRightCorner(9,9);
    check((R_p.transpose() * R_p).isApprox(S), "marginal precision from QR");
    check((R_p.transpose() * d.segment(4,9)).isApprox(g), "marginal vector from QR");

    const VectorXd full = data.solve();
    check(delta_p.isApprox(full.head(9)) && delta_l.isApprox(full.tail(4)), "conditional recovery");
    const MatrixXd Sigma = Lambda.inverse();
    check(S.inverse().isApprox(Sigma.topLeftCorner(9,9)), "pose marginal covariance");

    if (argc > 1) {
        using namespace figures;
        Plot plot(argc, argv, 225);
        panel(plot, 38, "(a)   Pose block before elimination", augment(Lambda_pp,eta_p), poses, poses, "ηp");
        panel(plot, 414, "(b)   Marginal pose information", augment(S,g), poses, poses, "g", augment(Lambda_pp,eta_p));
        plot.finish();
    }
}
