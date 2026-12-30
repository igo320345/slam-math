#include "graph.hpp"

int main(int argc, char** argv) {
    using namespace graph;
    const Problem data;
    const MatrixXd G = structure();
    Output out(argc, argv);
    for (bool colamd : {false, true}) {
        const Trace t = eliminate_graph(G, column_indices(data.A, colamd));
        const BlockOrder order(states, t.order);
        const MatrixXd A = data.A * order.P.transpose();
        const MatrixXd R = (A.transpose() * A).llt().matrixU();
        const MatrixXd actual = figures::pattern(R, order.labels, order.labels);

        for (int i = 0; i < N; ++i) {
            std::cout << states[t.order[i]].label << " |";
            for (int j = i + 1; j < N; ++j) {
                const bool adjacent = t.later[i].count(t.order[j]);
                check(adjacent == actual(i, j), "graph predicts R for this example");
                if (adjacent) {
                    std::cout << " " << states[t.order[j]].label;
                }
            }
            std::cout << '\n';
        }
        out.record(colamd ? "Block COLAMD" : "Landmarks first", G, t);
    }
}
