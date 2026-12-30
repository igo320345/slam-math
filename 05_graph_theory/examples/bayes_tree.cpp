#include "cliques.hpp"

// Convert a set of variable blocks to its scalar columns in the original order.
std::vector<int> coordinates(const Nodes& blocks) {
    std::vector<int> indices;
    for (int v : blocks) {
        const int start = v < graph::first_pose ? slam::landmark_offset(v)
                                                : slam::pose_offset(v - graph::first_pose);
        for (int j = 0; j < graph::states[v].size; ++j) {
            indices.push_back(start + j);
        }
    }
    return indices;
}

int main(int argc, char** argv) {
    using namespace graph;
    const Problem data;
    const MatrixXd G = structure();
    const Trace t = eliminate_graph(G, column_indices(data.A, false));
    const Tree tree = build_tree(t);
    verify_tree(complete(G, t), tree);

    const MatrixXd R = data.Lambda().llt().matrixU();
    const VectorXd d = R.transpose().triangularView<Eigen::Lower>().solve(data.eta());
    VectorXd delta = VectorXd::Zero(R.cols());
    // Each parent has already supplied the separator corrections.
    for (const auto& c : tree) {
        const auto F = coordinates(c.frontal);
        const auto S = coordinates(c.separator);
        MatrixXd Rff(F.size(), F.size());
        VectorXd rhs(F.size());
        for (int i = 0; i < int(F.size()); ++i) {
            rhs(i) = d(F[i]);
            for (int j : S) {
                rhs(i) -= R(F[i], j) * delta(j);
            }
            for (int j = 0; j < int(F.size()); ++j) {
                Rff(i, j) = R(F[i], F[j]);
            }
        }
        const VectorXd frontal = Rff.triangularView<Eigen::Upper>().solve(rhs);
        for (int i = 0; i < int(F.size()); ++i) {
            delta(F[i]) = frontal(i);
        }
    }
    check(delta.isApprox(data.solve()), "clique solve agrees with full QR");
    Output out(argc, argv);
    out.record("Landmarks first", G, t);
    show_tree(out, tree);
}
