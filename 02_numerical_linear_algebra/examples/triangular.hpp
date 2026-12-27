#pragma once
#include "problem.hpp"

// R is upper triangular. Start at its last row, which has just one unknown.
inline VectorXd back_substitute(const MatrixXd& R, const VectorXd& d) {
    VectorXd q(d.size());
    for (int i = d.size() - 1; i >= 0; --i) {
        double remaining = d(i);
        for (int j = i + 1; j < d.size(); ++j) {
            remaining -= R(i, j) * q(j);
        }
        check(R(i, i) != 0, "zero diagonal in triangular solve");
        q(i) = remaining / R(i, i);
    }
    return q;
}
