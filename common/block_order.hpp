#pragma once
#include "panels.hpp"

// Expand a variable order into a permutation that keeps each variable intact.
struct BlockOrder {
    figures::Blocks labels;
    MatrixXd P;
    BlockOrder(const figures::Blocks& blocks, const std::vector<int>& order) {
        const int n = figures::dimension(blocks);
        P = MatrixXd::Zero(n, n);
        int row = 0;
        for (int i : order) {
            labels.push_back(blocks.at(i));
            int col = 0;
            for (int j = 0; j < i; ++j) {
                col += blocks[j].size;
            }
            for (int j = 0; j < blocks[i].size; ++j) {
                P(row++, col + j) = 1;
            }
        }
        check((P * P.transpose()).isIdentity(), "block permutation");
    }
};
