#pragma once
#include "panels.hpp"
#include <sstream>

namespace history {
constexpr int past = slam::poses - 3;
constexpr int kept = slam::landmarks + 3;

// The original columns are [landmarks | previous poses | current pose].
inline MatrixXd keep_columns(const MatrixXd& matrix) {
    MatrixXd result(matrix.rows(), kept);
    result << matrix.leftCols(slam::landmarks), matrix.rightCols(3);
    return result;
}

inline MatrixXd keep_square(const MatrixXd& matrix) {
    return keep_columns(keep_columns(matrix).transpose()).transpose();
}

inline std::string density(const MatrixXd& matrix, const figures::Blocks& labels) {
    const int occupied = figures::pattern(matrix, labels, labels).sum();
    const int total = labels.size() * labels.size();
    std::ostringstream line;
    line << occupied << " / " << total << " blocks (" << std::fixed << std::setprecision(1)
         << 100.0 * occupied / total << "%)";
    std::cout << line.str() << '\n';
    return line.str();
}

inline figures::Blocks kept_labels() {
    using namespace figures;
    Blocks labels(states.begin(), states.begin() + slam::landmark_count);
    labels.push_back(states.back());
    return labels;
}

inline void compare(int argc, char** argv, const MatrixXd& joint, const MatrixXd& marginal) {
    using namespace figures;
    const auto remaining = kept_labels();
    std::cout << "Full trajectory and map: ";
    const auto full_label = density(joint, states);
    std::cout << "Current pose and map: ";
    const auto kept_label = density(marginal, remaining);
    if (argc < 2) {
        return;
    }

    MatrixXd retained = joint;
    retained.middleRows(slam::landmarks, past).setZero();
    retained.middleCols(slam::landmarks, past).setZero();
    Plot plot(argc, argv, 390);
    panel(plot, 38, "(a)   Full trajectory and map", joint, states, states, "", retained);
    panel(plot, 414, "(b)   Current pose and map", marginal, remaining, remaining, "",
          keep_square(joint), Highlight::NewBlocks, 45, 45);
    plot.text(212, 368, full_label);
    plot.text(588, 368, kept_label);
    plot.finish();
}
} // namespace history
