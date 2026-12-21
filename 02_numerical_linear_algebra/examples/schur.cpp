#include "linearize.hpp"

int main() {
    constexpr int np = slam::poses, nl = slam::landmarks;
    const Problem data;
    const VectorXd q0 = initial_state();
    const auto [A,b] = linearize(q0);
    const MatrixXd Lambda = A.transpose() * A;
    const VectorXd eta = A.transpose() * b;

    // §2.6. Partition the information form in the order (landmarks, poses).
    const MatrixXd Lambda_pp = Lambda.bottomRightCorner(np,np);
    const MatrixXd Lambda_pl = Lambda.bottomLeftCorner(np,nl);
    const MatrixXd Lambda_ll = Lambda.topLeftCorner(nl,nl);
    const VectorXd eta_p = eta.tail(np);
    const VectorXd eta_l = eta.head(nl);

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

    // QR on the landmark columns separates their span from its orthogonal complement.
    const auto qr = A.leftCols(nl).householderQr();
    const MatrixXd projected = qr.householderQ().adjoint() * A.rightCols(np);
    const VectorXd rhs = qr.householderQ().adjoint() * b;
    const auto B = projected.bottomRows(A.rows()-nl);
    check((B.transpose() * B).isApprox(S), "marginal precision from QR");
    check((B.transpose() * rhs.tail(B.rows())).isApprox(g), "marginal vector from QR");

    const VectorXd full = data.solve();
    check(delta_p.isApprox(full.tail(np)) && delta_l.isApprox(full.head(nl)), "conditional recovery");
    const MatrixXd Sigma = Lambda.inverse();
    check(S.inverse().isApprox(Sigma.bottomRightCorner(np,np)), "pose marginal covariance");
}
