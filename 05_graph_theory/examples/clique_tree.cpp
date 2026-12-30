#include "cliques.hpp"

int main(int argc, char** argv) {
    using namespace graph;
    const MatrixXd G = structure();
    const Trace t = eliminate_graph(G, column_indices(Problem().A, true));
    const Tree tree = build_tree(t);
    verify_tree(complete(G, t), tree);
    Output out(argc, argv);
    out.record("Block COLAMD", G, t);
    show_tree(out, tree);
}
