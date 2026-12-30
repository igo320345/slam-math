#include "graph.hpp"

int main(int argc, char** argv) {
    using namespace graph;
    const Problem data;
    Output out(argc, argv);
    const MatrixXd G = structure();
    const Trace landmarks = eliminate_graph(G, column_indices(data.A, false));
    const Trace greedy = eliminate_minimum_degree(G);
    const Trace colamd = eliminate_graph(G, column_indices(data.A, true));
    out.record("Landmarks first", G, landmarks);
    out.record("Minimum degree", G, greedy);
    out.record("Block COLAMD", G, colamd);
    // A triangle forces width at least two. A width-two order attains this bound.
    check(width(greedy) == 2 && greedy.fill.empty(), "optimal width on this graph");
    check(width(landmarks) == 3 && landmarks.fill.size() == 5, "one fill edge per landmark");
}
