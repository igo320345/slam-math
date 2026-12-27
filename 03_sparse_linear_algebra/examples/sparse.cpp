#include "column_order.hpp"
#include <Eigen/Sparse>

int main(int argc, char** argv) {
    using namespace figures;
    using Sparse = Eigen::SparseMatrix<double>;
    Problem data;
    const Sparse A = data.A.sparseView();
    const VectorXd reference = data.solve();
    Plot plot(argc, argv, 374);
    for (bool use_colamd : {false, true}) {
        const BlockOrder order = column_order(data.A, use_colamd);
        const auto& P = order.P;
        // Apply the same variable order to QR and Cholesky.
        const Sparse transpose = P.transpose().sparseView();
        const Sparse columns = A * transpose;
        const Sparse permuted = columns.transpose() * columns;
        const VectorXd eta = columns.transpose() * data.b;
        Eigen::SparseQR<Sparse, Eigen::NaturalOrdering<int>> qr;
        qr.compute(columns);
        check(qr.info() == Eigen::Success && qr.rank() == columns.cols(), "sparse QR");
        check((P.transpose() * qr.solve(data.b)).isApprox(reference), "QR correction");

        Eigen::SimplicialLLT<Sparse, Eigen::Lower, Eigen::NaturalOrdering<int>> solver;
        solver.analyzePattern(permuted);
        solver.factorize(permuted);
        check(solver.info() == Eigen::Success, "sparse LLT");
        check((P.transpose() * solver.solve(eta)).isApprox(reference), "permuted solution");
        const Sparse L = solver.matrixL();
        // Convert to dense only for teaching checks and visualization.
        const MatrixXd R = MatrixXd(L).transpose();
        MatrixXd qr_R = MatrixXd(qr.matrixR()).topRows(columns.cols());
        for (int i = 0; i < qr_R.rows(); ++i) {
            if (qr_R(i, i) < 0) {
                qr_R.row(i) *= -1;
            }
        }
        check(R.isApprox(qr_R), "same square root for a fixed order");
        // Count numerical fill where R has a nonzero block above the diagonal and Lambda has zero.
        const MatrixXd Lambda(permuted);
        const MatrixXd input = pattern(Lambda, order.labels, order.labels);
        const MatrixXd root = pattern(R, order.labels, order.labels);
        int fill = 0;
        for (int i = 0; i < root.rows(); ++i) {
            for (int j = i + 1; j < root.cols(); ++j) {
                if (root(i, j) && !input(i, j)) {
                    ++fill;
                }
            }
        }

        const std::string name = use_colamd ? "Block COLAMD" : "Landmarks first";
        std::cout << name << " | R blocks: " << root.sum() << " | fill: " << fill << '\n';
        if (argc > 1) {
            const int left = use_colamd ? 414 : 38;
            panel(plot, left, (use_colamd ? "(b)   " : "(a)   ") + name, R, order.labels,
                  order.labels, "", Lambda, Highlight::NewBlocks);
            const auto counts = std::to_string(int(root.sum())) + " nonzero blocks, " +
                                std::to_string(fill) + " fill blocks";
            plot.text(left + 166, 359, counts, "middle", ink, 15);
        }
    }
    plot.finish();
}
