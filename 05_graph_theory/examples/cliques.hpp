#pragma once
#include "graph.hpp"

namespace graph {
struct Clique {
    Nodes frontal;
    Nodes separator;
    int parent;
    Nodes variables() const {
        Nodes result = frontal;
        result.insert(separator.begin(), separator.end());
        return result;
    }
};
using Tree = std::vector<Clique>;

// Reverse elimination visits the root first. Every later neighbor already
// belongs to a frontal set, so its owning clique is known.
inline Tree build_tree(const Trace& t) {
    Tree tree;
    std::vector<int> owner(N, -1);
    for (int k = N - 1; k >= 0; --k) {
        const int v = t.order[k];
        const Nodes& S = t.later[k];
        int parent = -1;
        for (int j = k + 1; j < N; ++j) {
            if (S.count(t.order[j])) {
                parent = owner[t.order[j]];
                break;
            }
        }
        if (parent >= 0 && tree[parent].variables() == S) {
            tree[parent].frontal.insert(v);
            owner[v] = parent;
        } else {
            owner[v] = tree.size();
            tree.push_back({{v}, S, parent});
        }
    }
    return tree;
}

inline void verify_tree(const MatrixXd& completed, const Tree& tree) {
    Nodes seen;
    MatrixXd covered = MatrixXd::Zero(N, N);
    for (int i = 0; i < int(tree.size()); ++i) {
        const auto& c = tree[i];
        const Nodes C = c.variables();
        check(i == 0 ? c.parent == -1 : c.parent >= 0 && c.parent < i, "parent precedes child");
        for (int v : c.frontal) {
            check(seen.insert(v).second, "unique frontal owner");
        }
        for (int v : c.separator) {
            check(tree[c.parent].variables().count(v), "separator shared with parent");
        }
        for (int u : C) {
            for (int v : C) {
                covered(u, v) = 1;
            }
        }
        for (int v = 0; v < N; ++v) {
            if (C.count(v)) {
                continue;
            }
            bool extends = true;
            for (int u : C) {
                if (!completed(u, v)) {
                    extends = false;
                }
            }
            check(!extends, "maximal clique");
        }
    }
    check(seen.size() == N && covered.isApprox(completed),
          "cliques cover exactly the completed graph");
    // A connected subtree has one fewer internal edge than vertices.
    for (int v = 0; v < N; ++v) {
        int count = 0, edges = 0;
        for (const auto& c : tree) {
            if (!c.variables().count(v)) {
                continue;
            }
            ++count;
            if (c.parent >= 0 && tree[c.parent].variables().count(v)) {
                ++edges;
            }
        }
        check(edges == count - 1, "running intersection");
    }
}

inline void show_tree(Output& out, const Tree& tree, const Nodes& affected = {}) {
    for (int i = 0; i < int(tree.size()); ++i) {
        const auto& c = tree[i];
        std::cout << "C" << i + 1 << " (parent " << c.parent + 1 << ") ";
        for (int v : c.frontal) {
            std::cout << states[v].label << " ";
        }
        std::cout << "| ";
        for (int v : c.separator) {
            std::cout << states[v].label << " ";
        }
        std::cout << '\n';
        if (!out.file.is_open()) {
            continue;
        }
        out.file << "clique\t" << c.parent << '\t' << affected.count(i);
        for (int v : c.frontal) {
            out.file << '\t' << v;
        }
        out.file << "\t|";
        for (int v : c.separator) {
            out.file << '\t' << v;
        }
        out.file << '\n';
    }
}
} // namespace graph
