#pragma once
#include "block_order.hpp"
#include <Eigen/OrderingMethods>
#include <numeric>

// COLAMD sees one column per variable and one row per measurement or prior.
inline std::vector<int> column_indices(const MatrixXd& A, bool use_colamd) {
    using namespace figures;
    std::vector<int> indices(states.size());
    std::iota(indices.begin(), indices.end(), 0);
    if (use_colamd) {
        const Eigen::SparseMatrix<double> incidence = pattern(A, factors, states).sparseView();
        Eigen::PermutationMatrix<Eigen::Dynamic> permutation;
        Eigen::COLAMDOrdering<int> colamd;
        colamd(incidence, permutation);
        // Eigen stores the new position of each original column.
        for (int j = 0; j < incidence.cols(); ++j) {
            indices[permutation.indices()[j]] = j;
        }
    }
    return indices;
}

inline BlockOrder column_order(const MatrixXd& A, bool use_colamd) {
    return BlockOrder(figures::states, column_indices(A, use_colamd));
}
