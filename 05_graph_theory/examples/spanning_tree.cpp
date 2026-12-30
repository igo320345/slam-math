#include "cliques.hpp"
#include <iterator>
#include <numeric>

using Cliques = std::vector<Nodes>;

Cliques maximal_cliques(const Trace& t) {
    Cliques candidates;
    for (int i = 0; i < graph::N; ++i) {
        Nodes clique = t.later[i];
        clique.insert(t.order[i]);
        candidates.push_back(clique);
    }

    Cliques result;
    for (const Nodes& C : candidates) {
        bool maximal = true;
        for (const Nodes& D : candidates) {
            if (D.size() > C.size() && std::includes(D.begin(), D.end(), C.begin(), C.end())) {
                maximal = false;
                break;
            }
        }
        // Each candidate has a distinct earliest vertex.
        if (maximal) {
            result.push_back(C);
        }
    }
    return result;
}

struct Edge {
    int a, b;
    Nodes shared;
    bool chosen = false;
};

std::vector<Edge> intersection_graph(const Cliques& cliques) {
    std::vector<Edge> edges;
    for (int i = 0; i < int(cliques.size()); ++i) {
        for (int j = i + 1; j < int(cliques.size()); ++j) {
            const auto& A = cliques[i];
            const auto& B = cliques[j];
            Nodes shared;
            std::set_intersection(A.begin(), A.end(), B.begin(), B.end(),
                                  std::inserter(shared, shared.end()));
            if (!shared.empty()) {
                edges.push_back({i, j, shared});
            }
        }
    }
    return edges;
}

// Kruskal's algorithm, heaviest edge first. Explicit component labels
// make the cycle test visible on this small graph.
void maximum_spanning_tree(int count, std::vector<Edge>& edges) {
    std::stable_sort(edges.begin(), edges.end(), [](const Edge& a, const Edge& b) {
        return a.shared.size() > b.shared.size();
    });
    std::vector<int> component(count);
    std::iota(component.begin(), component.end(), 0);
    int chosen = 0;
    for (auto& edge : edges) {
        const int a = component[edge.a], b = component[edge.b];
        if (a == b) {
            continue;
        }
        edge.chosen = true;
        std::replace(component.begin(), component.end(), b, a);
        ++chosen;
    }
    check(chosen == count - 1, "connected clique intersection graph");
}

void verify(const Cliques& cliques, const std::vector<Edge>& edges, const graph::Tree& reference) {
    std::set<Nodes> expected;
    for (const auto& c : reference) {
        expected.insert(c.variables());
    }
    check(std::set<Nodes>(cliques.begin(), cliques.end()) == expected, "same maximal cliques");

    // In a tree the cliques containing v induce a forest. It is connected
    // exactly when its edge count is one less than its vertex count.
    for (int v = 0; v < graph::N; ++v) {
        int vertices = 0, links = 0;
        for (const auto& C : cliques) {
            vertices += C.count(v);
        }
        for (const auto& edge : edges) {
            if (edge.chosen) {
                links += edge.shared.count(v);
            }
        }
        check(links == vertices - 1, "running intersection");
    }
}

int main(int argc, char** argv) {
    using namespace graph;
    Output out(argc, argv);
    MatrixXd G = structure();
    for (bool loop : {false, true}) {
        if (loop) {
            G(first_pose, last_pose) = G(last_pose, first_pose) = 1;
        }
        const Trace t = loop ? eliminate_minimum_degree(G)
                             : eliminate_graph(G, column_indices(Problem().A, true));
        const Cliques cliques = maximal_cliques(t);
        auto edges = intersection_graph(cliques);
        maximum_spanning_tree(cliques.size(), edges);
        const Tree reference = build_tree(t);
        verify_tree(complete(G, t), reference);
        verify(cliques, edges, reference);

        out.record(loop ? "Completion" : "Original", G, t);
        for (int i = 0; i < int(cliques.size()); ++i) {
            std::cout << "C" << i + 1;
            if (out.file.is_open()) {
                out.file << "bag";
            }
            for (int v : cliques[i]) {
                std::cout << " " << states[v].label;
                if (out.file.is_open()) {
                    out.file << '\t' << v;
                }
            }
            std::cout << '\n';
            if (out.file.is_open()) {
                out.file << '\n';
            }
        }
        for (const auto& e : edges) {
            std::cout << "C" << e.a + 1 << " - C" << e.b + 1 << " | weight " << e.shared.size()
                      << (e.chosen ? " | keep" : " | skip") << '\n';
            if (out.file.is_open()) {
                out.file << "overlap\t" << e.a << '\t' << e.b << '\t' << e.shared.size() << '\t'
                         << e.chosen << '\n';
            }
        }
    }
}
