#include "pose_history.hpp"

// Obtain the same marginal directly from the whitened Jacobian.
int main(int argc, char** argv) {
    using namespace history;
    const Problem data;
    const MatrixXd A_h = data.A.middleCols(slam::landmarks, past);
    const MatrixXd A_r = keep_columns(data.A);

    // Apply the Householder reflections from A_h to [A_r | b]. The bottom rows depend only on r.
    const auto qr = A_h.householderQr();
    const MatrixXd rotated = qr.householderQ().adjoint() * A_r;
    const VectorXd rhs = qr.householderQ().adjoint() * data.b;
    const MatrixXd B = rotated.bottomRows(data.A.rows() - past);
    const VectorXd c = rhs.tail(B.rows());

    // Triangularize the remaining equations in landmark-first order.
    const auto reduced = B.householderQr();
    MatrixXd R_r = reduced.matrixQR().topRows(kept).triangularView<Eigen::Upper>();
    VectorXd d = (reduced.householderQ().adjoint() * c).head(kept);
    for (int i = 0; i < kept; ++i) {
        if (R_r(i, i) < 0) {
            R_r.row(i) *= -1;
            d(i) *= -1;
        }
    }

    const MatrixXd Lambda = data.Lambda();
    const MatrixXd covariance = Lambda.inverse();
    const MatrixXd S = keep_square(covariance).inverse();
    const VectorXd full = data.solve();
    VectorXd r(kept);
    r << full.head(slam::landmarks), full.tail(3);
    check((R_r.transpose() * R_r).isApprox(S), "marginal square root");
    check((R_r.transpose() * d).isApprox(S * r), "marginal information vector");
    check(R_r.triangularView<Eigen::Upper>().solve(d).isApprox(r), "retained correction");

    const MatrixXd R = Lambda.llt().matrixU();
    compare(argc, argv, R, R_r);
}
