#pragma once
#include "../../03_sparse_linear_algebra/examples/column_order.hpp"
#include "eliminate.hpp"
#include <algorithm>

namespace graph {
using figures::states;
constexpr int N = slam::landmark_count + slam::pose_count;
constexpr int first_pose = slam::landmark_count;
constexpr int last_pose = N - 1;

// Build the structural graph from factor scopes before evaluating AᵀA.
inline MatrixXd structure() {
    MatrixXd G = MatrixXd::Identity(N, N);
    for (int i = first_pose; i < last_pose; ++i) {
        G(i, i + 1) = G(i + 1, i) = 1;
    }
    for (const auto& obs : slam::bearings) {
        const int i = obs.landmark - 1, j = first_pose + obs.pose - 1;
        G(i, j) = G(j, i) = 1;
    }
    return G;
}

// The extra measurement in Chapter 6 has unit standard deviation.
inline VectorXd loop_row() {
    VectorXd a = VectorXd::Zero(slam::variables);
    a(slam::pose_offset(0)) = -1;
    a(slam::pose_offset(slam::pose_count - 1)) = 1;
    return a;
}

inline MatrixXd complete(MatrixXd G, const Trace& trace) {
    for (auto [i, j] : trace.fill) {
        G(i, j) = G(j, i) = 1;
    }
    return G;
}

inline int width(const Trace& trace) {
    int w = 0;
    for (const auto& S : trace.later) {
        w = std::max(w, int(S.size()));
    }
    return w;
}

// A plain text trace lets the diagrams use the same vertex IDs as the solver.
struct Output {
    std::ofstream file;
    Output(int argc, char** argv) {
        if (argc < 2) {
            return;
        }
        file.exceptions(std::ios::failbit | std::ios::badbit);
        file.open(argv[1]);
        for (const auto& v : states) {
            file << "node\t" << v.label << '\n';
        }
    }
    void record(const std::string& name, const MatrixXd& G, const Trace& t) {
        int work = 0;
        for (const auto& S : t.later) {
            const int c = 1 + S.size();
            work += c * c;
        }
        const int blocks = N + (G.sum() - N) / 2 + t.fill.size();
        std::cout << name << " | fill " << t.fill.size() << " | R blocks " << blocks << " | width "
                  << width(t) << " | block work score " << work << '\n';
        if (!file.is_open()) {
            return;
        }
        file << "case\t" << name << '\t' << blocks << '\t' << width(t) << '\t' << work << '\n';
        for (int i = 0; i < N; ++i) {
            for (int j = i + 1; j < N; ++j) {
                if (G(i, j)) {
                    file << "edge\t" << i << '\t' << j << '\n';
                }
            }
        }
        for (auto [i, j] : t.fill) {
            file << "fill\t" << i << '\t' << j << '\n';
        }
        for (int k = 0; k < N; ++k) {
            file << "step\t" << t.order[k];
            for (int v : t.later[k]) {
                file << '\t' << v;
            }
            file << '\n';
        }
    }
};
} // namespace graph
