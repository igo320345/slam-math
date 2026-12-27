#pragma once
#include "problem.hpp"
#include <set>
using Nodes = std::set<int>;

struct Trace {
    std::vector<int> order;
    std::vector<Nodes> later;
    std::vector<std::pair<int, int>> fill;
};

// Vertices retain their original labels throughout elimination.
inline Trace eliminate_minimum_degree(const MatrixXd& H) {
    std::vector<Nodes> adj(H.rows());
    Nodes alive;
    for (int i = 0; i < H.rows(); i++) {
        alive.insert(i);
        for (int j = 0; j < H.cols(); j++) {
            if (i != j && H(i, j) != 0) {
                adj[i].insert(j);
            }
        }
    }
    Trace t;
    while (!alive.empty()) {
        int k = *alive.begin();
        for (int i : alive) {
            if (adj[i].size() < adj[k].size()) {
                k = i;
            }
        }
        t.order.push_back(k);
        t.later.push_back(adj[k]);
        for (int i : adj[k]) {
            adj[i].erase(k);
            for (int j : adj[k]) {
                if (i < j && !adj[i].count(j)) {
                    adj[i].insert(j);
                    adj[j].insert(i);
                    t.fill.emplace_back(i, j);
                }
            }
        }
        alive.erase(k);
    }
    return t;
}
