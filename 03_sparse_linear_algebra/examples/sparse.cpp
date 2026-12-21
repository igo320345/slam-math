#include "block_order.hpp"
#include <Eigen/Sparse>

int main(int argc, char** argv) {
    using namespace figures;
    using Sparse = Eigen::SparseMatrix<double>;
    Problem data;
    Eigen::SparseQR<Sparse,Eigen::COLAMDOrdering<int>> qr;
    Sparse A = data.A.sparseView();
    qr.compute(A);
    check(qr.info()==Eigen::Success && qr.solve(data.b).isApprox(data.solve()), "sparse QR");

    const MatrixXd structure = pattern(data.Lambda(), states, states);
    Plot plot(argc, argv, 374);
    for (bool greedy : {false,true}) {
        const Trace trace = eliminate(structure,greedy);
        const BlockOrder order(states,trace.order);
        const auto& P = order.P;
        const MatrixXd Lambda = P * data.Lambda() * P.transpose();
        const Sparse permuted = Lambda.sparseView();
        Eigen::SimplicialLLT<Sparse,Eigen::Lower,Eigen::NaturalOrdering<int>> solver;
        solver.analyzePattern(permuted);
        solver.factorize(permuted);
        check(solver.info()==Eigen::Success, "sparse LLT");
        check((P.transpose()*solver.solve(P*data.eta())).isApprox(data.solve()), "permuted solution");
        const Sparse L = solver.matrixL();
        const MatrixXd lower(L);
        const MatrixXd support = pattern(lower,order.labels,order.labels);
        const MatrixXd original = pattern(Lambda,order.labels,order.labels);
        std::cout << "Order and block elimination tree (child -> parent)\n";
        for (int i=0; i<trace.order.size(); ++i) {
            std::string parent = "root";
            for (int j=i+1; j<trace.order.size(); ++j) {
                if (trace.later[i].count(trace.order[j])) {
                    parent = order.labels[j].label;
                    break;
                }
            }
            std::cout << order.labels[i].label << " -> " << parent << '\n';
        }
        std::cout << "Symbolic fill blocks: " << trace.fill.size()
                  << ", stored scalar entries: " << L.nonZeros() << '\n';
        // Suppress new blocks in the reference so the panel highlights only fill.
        MatrixXd reference = lower;
        int r=0;
        for (int i=0; i<order.labels.size(); ++i) {
            int c=0;
            for (int j=0; j<i; ++j) {
                if (!original(i,j)) {
                    reference.block(r,c,order.labels[i].size,order.labels[j].size).setZero();
                    if (support(i,j)) check(trace.later[j].count(trace.order[i]), "unexpected fill");
                }
                c += order.labels[j].size;
            }
            r += order.labels[i].size;
        }
        if (argc>1) panel(plot,greedy?414:38,greedy?"(b)   Minimum degree":"(a)   Landmarks first",
                          lower,order.labels,order.labels,"",reference);
    }
    plot.finish();
}
