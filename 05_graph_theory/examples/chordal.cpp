#include "graph.hpp"

// Maximum cardinality search numbers vertices from last to first.
// Prefer the vertex with the most already numbered neighbors.
std::vector<int> candidate_order(const MatrixXd& G) {
    std::vector<int> order(graph::N), score(graph::N, 0);
    for (int k = graph::N - 1; k >= 0; --k) {
        const int v = std::max_element(score.begin(), score.end()) - score.begin();
        order[k] = v;
        score[v] = -1;
        for (int j = 0; j < graph::N; ++j) {
            if (score[j] >= 0 && G(v, j)) {
                ++score[j];
            }
        }
    }
    return order;
}

int main(int argc, char** argv) {
    using namespace graph;
    Output out(argc, argv);
    const MatrixXd G = structure();
    const Trace original = eliminate_graph(G, candidate_order(G));
    check(original.fill.empty(), "perfect order on the original graph");
    out.record("Original", G, original);

    MatrixXd loop = G;
    loop(first_pose, last_pose) = loop(last_pose, first_pose) = 1;
    const Trace search = eliminate_graph(loop, candidate_order(loop));
    check(!search.fill.empty(), "loop graph fails the chordality test");
    out.record("Loop closure", loop, search);

    const Trace t = eliminate_minimum_degree(loop);
    const MatrixXd completed = complete(loop, t);
    check(eliminate_graph(completed, t.order).fill.empty(), "perfect order after completion");
    check(eliminate_graph(completed, candidate_order(completed)).fill.empty(),
          "chordal completion");
    out.record("Completion", loop, t);
}
