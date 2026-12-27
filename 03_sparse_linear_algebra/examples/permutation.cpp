#include "column_order.hpp"

int main(int argc, char** argv) {
    using namespace figures;
    const Problem data;
    const MatrixXd Lambda = data.Lambda();
    const MatrixXd rows = pattern(data.A, factors, states);
    const MatrixXd support = pattern(Lambda, states, states);

    Plot plot(argc, argv, 374);
    for (bool use_colamd : {false, true}) {
        const BlockOrder order = column_order(data.A, use_colamd);
        const MatrixXd A = data.A * order.P.transpose();
        const MatrixXd reordered = order.P * Lambda * order.P.transpose();
        check((A.transpose() * A).isApprox(reordered), "permuted normal matrix");

        const auto& labels = order.labels;
        const double jacobianBlocks = pattern(A, factors, labels).sum();
        const double informationBlocks = pattern(reordered, labels, labels).sum();
        check(jacobianBlocks == rows.sum(), "Jacobian block count");
        check(informationBlocks == support.sum(), "information block count");
        std::cout << (use_colamd ? "Block COLAMD" : "Landmarks first")
                  << " | nonzero blocks in A: " << jacobianBlocks
                  << " | in Lambda: " << informationBlocks << '\n';
        if (argc > 1) {
            panel(plot, use_colamd ? 414 : 38,
                  use_colamd ? "(b)   Block COLAMD" : "(a)   Landmarks first", reordered, labels,
                  labels, "");
        }
    }
    plot.finish();
}
