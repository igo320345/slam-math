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
// An empty order selects the smallest current degree at each step.
inline Trace eliminate_graph(const MatrixXd& H, const std::vector<int>& order = {}) {
    check(order.empty() || int(order.size()) == H.rows(), "one pivot per variable");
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
        if (!order.empty()) {
            k = order[t.order.size()];
            check(alive.count(k), "pivot must be active");
        } else {
            for (int i : alive) {
                if (adj[i].size() < adj[k].size()) {
                    k = i;
                }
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

inline Trace eliminate_minimum_degree(const MatrixXd& H) {
    return eliminate_graph(H);
}
