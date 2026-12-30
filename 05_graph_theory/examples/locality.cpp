#include "cliques.hpp"

// Mark the frontal owners of both endpoints and their paths to the root.
Nodes affected_cliques(const graph::Tree& tree) {
    Nodes affected;
    for (int i = 0; i < int(tree.size()); ++i) {
        const auto& F = tree[i].frontal;
        if (F.count(graph::first_pose) || F.count(graph::last_pose)) {
            for (int j = i; j >= 0; j = tree[j].parent) {
                affected.insert(j);
            }
        }
    }
    return affected;
}

MatrixXd conditional_rows(const MatrixXd& precision, const VectorXd& eta) {
    const MatrixXd R = precision.llt().matrixU();
    const VectorXd d = R.transpose().triangularView<Eigen::Lower>().solve(eta);
    return figures::augment(R, d);
}

int main(int argc, char** argv) {
    using namespace graph;
    const Problem data;
    Output out(argc, argv);
    const MatrixXd G = structure();
    for (bool endpoints_last : {false, true}) {
        auto indices = column_indices(data.A, false);
        if (endpoints_last) {
            indices.resize(slam::landmark_count);
            for (int p : {2, 4, 6, 8, 10, 3, 5, 7, 9, 1, 11}) {
                indices.push_back(first_pose + p - 1);
            }
        }
        const Trace t = eliminate_graph(G, indices);
        const Tree tree = build_tree(t);
        verify_tree(complete(G, t), tree);
        const Nodes affected = affected_cliques(tree);
        out.record(endpoints_last ? "Endpoints last" : "Trajectory order", G, t);
        show_tree(out, tree, affected);

        // A batch refactorization serves as an independent check of reuse.
        const BlockOrder order(states, indices);
        const MatrixXd A = data.A * order.P.transpose();
        const VectorXd a = order.P * loop_row();
        const MatrixXd H = A.transpose() * A;
        const VectorXd eta = A.transpose() * data.b;
        const MatrixXd before = conditional_rows(H, eta);
        const MatrixXd after = conditional_rows(H + a * a.transpose(), eta + 0.2 * a);
        int row = 0;
        for (int v : indices) {
            const int size = states[v].size;
            for (int i = 0; i < int(tree.size()); ++i) {
                if (tree[i].frontal.count(v) && !affected.count(i)) {
                    check(before.middleRows(row, size).isApprox(after.middleRows(row, size)),
                          "unmarked conditional remains valid");
                }
            }
            row += size;
        }
        check(affected.size() == (endpoints_last ? 1 : tree.size()), "scope of loop update");
        std::cout << "Revisit " << affected.size() << " of " << tree.size() << " cliques\n";
    }
}
