#pragma once
#include <Eigen/Dense>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <vector>

using Eigen::MatrixXd;
using Eigen::VectorXd;

inline void check(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

// A unary prior has no source. Other rows measure state[to] - state[from].
struct Measurement { int from, to; double value; };
struct Problem {
    std::vector<Measurement> factors{
        {-1,0,0}, {0,1,1}, {1,2,1}, {2,3,1}, {3,4,1},
        {0,5,2}, {1,5,0.8}, {3,6,2}, {4,6,1.3}
    };
    MatrixXd A = MatrixXd::Zero(9,7);
    VectorXd b = VectorXd::Zero(9);
    Problem() {
        int i = 0;
        for (auto [from,to,value] : factors) {
            if (from >= 0) A(i,from) = -1;
            A(i,to) = 1;
            b(i++) = value;
        }
    }
    MatrixXd H() const { return A.transpose()*A; }
    VectorXd eta() const { return A.transpose()*b; }
    VectorXd solve() const { return A.householderQr().solve(b); }
};
