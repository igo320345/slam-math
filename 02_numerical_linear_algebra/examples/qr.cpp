#include "linearize.hpp"
#include "triangular.hpp"
#include "panels.hpp"

// §2.4. Modified Gram-Schmidt constructs the reduced Q factor one column at a time.
struct ReducedQR {
    MatrixXd Q;
    MatrixXd R;
};

ReducedQR gram_schmidt(const MatrixXd& A) {
    const int n = A.cols();
    MatrixXd Q = A;
    MatrixXd R = MatrixXd::Zero(n, n);
    for (int k = 0; k < n; ++k) {
        R(k, k) = Q.col(k).norm();
        check(R(k, k) > 0, "dependent column");
        Q.col(k) /= R(k, k);

        // Remove the component along q_k from every remaining column.
        for (int j = k + 1; j < n; ++j) {
            R(k, j) = Q.col(k).dot(Q.col(j));
            Q.col(j) -= R(k, j) * Q.col(k);
        }
    }
    return {Q, R};
}

// Reflect the active column onto the first coordinate of the active rows.
// Apply exactly the same reflection to the whitened prediction error vector b.
void householder_step(MatrixXd& augmented, int k) {
    const int length = augmented.rows() - k;
    VectorXd v = augmented.col(k).tail(length);
    const double norm = v.norm();
    check(norm > 0, "dependent column");
    v(0) += std::copysign(norm, v(0));
    v.normalize();

    auto rows = augmented.bottomRows(length);
    const Eigen::RowVectorXd projection = v.transpose() * rows;
    rows -= 2 * v * projection;
}

// Rotate rows k and i so that the entry at (i,k) becomes zero.
void givens_step(MatrixXd& augmented, int k, int i) {
    const double a = augmented(k, k);
    const double b = augmented(i, k);
    if (b == 0) {
        return;
    }

    const double radius = std::hypot(a, b);
    const double cosine = a / radius;
    const double sine = b / radius;
    const Eigen::RowVectorXd top = augmented.row(k);
    const Eigen::RowVectorXd bottom = augmented.row(i);
    augmented.row(k) = cosine * top + sine * bottom;
    augmented.row(i) = -sine * top + cosine * bottom;
}

int main(int argc, char** argv) {
    const Problem data;
    const VectorXd q0 = initial_state();
    const auto [A, b] = linearize(q0);
    const int n = A.cols();

    const auto [Q, R] = gram_schmidt(A);
    const VectorXd d = Q.transpose() * b;
    const VectorXd delta = back_substitute(R, d);
    check((Q * R).isApprox(A), "reduced QR reconstruction");
    check((Q.transpose() * Q).isApprox(MatrixXd::Identity(n, n)), "orthogonality");
    check(delta.isApprox(data.solve()), "QR correction");

    MatrixXd reflected = figures::augment(A, b);
    MatrixXd rotated = reflected;
    for (int k = 0; k < n; ++k) {
        householder_step(reflected, k);
        for (int i = k + 1; i < A.rows(); ++i) {
            givens_step(rotated, k, i);
        }
    }

    // Fix the row signs to compare all methods using a positive diagonal.
    for (MatrixXd* result : {&reflected, &rotated}) {
        for (int k = 0; k < n; ++k) {
            if ((*result)(k, k) < 0) {
                result->row(k) *= -1;
            }
        }
        check(result->topRows(n).isApprox(figures::augment(R, d)), "same R and d");
        check(result->bottomRows(A.rows() - n).leftCols(n).norm() < 1e-12, "zero block");
        const double tail_cost = result->col(n).tail(A.rows() - n).squaredNorm() / 2;
        check(std::abs(tail_cost - (A * delta - b).squaredNorm() / 2) < 1e-12, "residual tail");
    }

    const VectorXd updated = q0 + delta;
    const VectorXd residual = A * delta - b;
    check((A.transpose() * residual).norm() < 1e-12, "residual orthogonality");
    const double true_cost = linearize(updated).b.squaredNorm() / 2;
    check(true_cost < b.squaredNorm() / 2, "nonlinear cost reduction");
    std::cout << "Updated state " << updated.transpose() << "\nCost before " << b.squaredNorm() / 2
              << ", predicted " << residual.squaredNorm() / 2 << ", actual " << true_cost << '\n';

    // The triangular factor is the same square root of the information matrix.
    const MatrixXd L = (A.transpose() * A).llt().matrixL();
    check(R.isApprox(L.transpose()), "QR and Cholesky factors");
    check((R.transpose() * d).isApprox(A.transpose() * b), "information vector");
    std::cout << "Q (reduced)\n"
              << Q << "\nR\n"
              << R << "\nd = " << d.transpose() << "\nCorrection " << delta.transpose() << '\n';

    if (argc > 1) {
        using namespace figures;
        Plot plot(argc, argv, 596);
        panel(plot, 38, "(a)   Before reflections", augment(A, b), factors, states, "b");
        panel(plot, 414, "(b)   Final triangular system", reflected, transformed, states, "d, e");
        plot.finish();
    }
}
