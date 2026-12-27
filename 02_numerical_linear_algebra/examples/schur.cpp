#include "pose_history.hpp"

// Marginalize the previous poses at the current linearization point.
int main(int argc, char** argv) {
    using namespace history;
    const Problem data;
    const MatrixXd A_r = keep_columns(data.A);
    const MatrixXd A_h = data.A.middleCols(slam::landmarks, past);

    // r contains landmark and current pose corrections. h contains past pose corrections.
    const MatrixXd Lambda_rr = A_r.transpose() * A_r;
    const MatrixXd Lambda_hr = A_h.transpose() * A_r;
    const MatrixXd Lambda_hh = A_h.transpose() * A_h;
    const VectorXd eta_r = A_r.transpose() * data.b;
    const VectorXd eta_h = A_h.transpose() * data.b;

    // The conditional mean of h given r is a - K r.
    const auto factor = Lambda_hh.llt();
    const VectorXd a = factor.solve(eta_h);
    const MatrixXd K = factor.solve(Lambda_hr);
    const MatrixXd S = Lambda_rr - Lambda_hr.transpose() * K;
    const VectorXd g = eta_r - Lambda_hr.transpose() * a;

    const VectorXd r = S.llt().solve(g);
    const VectorXd h = a - K * r;
    VectorXd delta(slam::variables);
    delta << r.head(slam::landmarks), h, r.tail(3);
    check(delta.isApprox(data.solve()), "recover full correction");
    const MatrixXd covariance = data.Lambda().inverse();
    check(S.inverse().isApprox(keep_square(covariance)), "marginal covariance");

    const auto labels = kept_labels();
    const auto support = figures::pattern(S, labels, labels);
    check(support.minCoeff() == 1, "all retained pairs are coupled in this example");
    compare(argc, argv, data.Lambda(), S);
}
