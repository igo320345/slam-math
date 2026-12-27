#pragma once
#include "panels.hpp"

using Parents = std::vector<int>;

// Process the upper triangle of the ordered information pattern.
inline Parents information_tree(const MatrixXd& input) {
    Parents parent(input.cols(), -1);
    for (int j = 0; j < input.cols(); ++j) {
        for (int i = 0; i < j; ++i) {
            if (!input(i, j)) {
                continue;
            }
            int root = i;
            while (parent[root] != -1) {
                root = parent[root];
            }
            if (root != j) {
                parent[root] = j;
            }
        }
    }
    return parent;
}
