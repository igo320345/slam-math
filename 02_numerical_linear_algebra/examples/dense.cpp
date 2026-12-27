#include "linearize.hpp"
#include "panels.hpp"

int main(int argc, char** argv) {
    const VectorXd x0 = initial_state();
    const auto [A, b] = linearize(x0);

    // Since b(x) whitens z - h(x), its derivative is -A. Reverse the difference to check A.
    const double step = 1e-6;
    for (int j = 0; j < A.cols(); ++j) {
        const VectorXd dx = step * VectorXd::Unit(A.cols(), j);
        const VectorXd column = (linearize(x0 - dx).b - linearize(x0 + dx).b) / (2 * step);
        check((A.col(j) - column).norm() < 1e-7, "Jacobian finite difference");
    }
    MatrixXd Lambda = MatrixXd::Zero(A.cols(), A.cols());
    VectorXd eta = VectorXd::Zero(A.cols());
    for (int i = 0; i < A.rows(); ++i) {
        const VectorXd a = A.row(i).transpose();
        Lambda += a * a.transpose();
        eta += a * b(i);
    }
    std::cout << "A\n"
              << A << "\nb = " << b.transpose() << "\nLambda\n"
              << Lambda << "\neta = " << eta.transpose() << '\n';
    check(Lambda.isApprox(A.transpose() * A), "information matrix");
    check(eta.isApprox(A.transpose() * b), "information vector");
    if (argc > 1) {
        using namespace figures;
        Plot plot(argc, argv, 596);
        panel(plot, 38, "(a)   Whitened Jacobian   [ A | b ]", augment(A, b), factors, states, "b");
        panel(plot, 414, "(b)   Normal equations   [ Λ | η ]", augment(Lambda, eta), states, states,
              "η");
        plot.finish();
    }
}
