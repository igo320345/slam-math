#pragma once
#include "plot.hpp"

namespace figures {
struct Block {
    std::string label;
    int size;
};
using Blocks = std::vector<Block>;
inline std::string indexed(std::string name, int index) {
    static const char* digits[] = {"₀", "₁", "₂", "₃", "₄", "₅", "₆", "₇", "₈", "₉"};
    for (char digit : std::to_string(index)) {
        name += digits[digit - '0'];
    }
    return name;
}
inline const Blocks poses = [] {
    Blocks result;
    for (int t = 1; t <= slam::pose_count; ++t) {
        result.push_back({indexed("p", t), 3});
    }
    return result;
}();
inline const Blocks states = [] {
    Blocks result;
    for (int j = 1; j <= slam::landmark_count; ++j) {
        result.push_back({indexed("ℓ", j), 2});
    }
    result.insert(result.end(), poses.begin(), poses.end());
    return result;
}();
inline const Blocks factors = [] {
    Blocks result;
    for (int j = 1; j <= slam::landmark_count; ++j) {
        result.push_back({indexed("πℓ", j), 2});
    }
    result.push_back({"πₚ", 3});
    for (int t = 1; t < slam::pose_count; ++t) {
        result.push_back({indexed("o", t), 3});
    }
    result.push_back({"z₁", 3});
    for (int k = 0; k < slam::bearing_count; ++k) {
        result.push_back({indexed("z", k + 2), 1});
    }
    return result;
}();
inline const Blocks transformed = [] {
    Blocks result = states;
    result.push_back({"tail", slam::rows - slam::variables});
    return result;
}();

inline MatrixXd augment(const MatrixXd& M, const VectorXd& rhs) {
    MatrixXd result(M.rows(), M.cols() + 1);
    result << M, rhs;
    return result;
}

inline int dimension(const Blocks& blocks) {
    int n = 0;
    for (const auto& block : blocks) {
        n += block.size;
    }
    return n;
}

// A block counts as numerically nonzero if any entry exceeds 1e-10 in magnitude.
// Cancellation can leave a structurally occupied block below this threshold.
inline MatrixXd pattern(const MatrixXd& matrix, const Blocks& rows, const Blocks& cols) {
    check(dimension(rows) == matrix.rows() && dimension(cols) == matrix.cols(), "block dimensions");
    MatrixXd support(rows.size(), cols.size());
    int r = 0;
    for (int i = 0; i < support.rows(); ++i) {
        int c = 0;
        for (int j = 0; j < support.cols(); ++j) {
            const auto block = matrix.block(r, c, rows[i].size, cols[j].size);
            support(i, j) = block.cwiseAbs().maxCoeff() > 1e-10;
            c += cols[j].size;
        }
        r += rows[i].size;
    }
    return support;
}

enum class Highlight { Changed, NewBlocks };

inline void panel(Plot& plot, int left, std::string title, const MatrixXd& matrix,
                  const Blocks& rows, Blocks cols, std::string rhs = "",
                  const MatrixXd& compare = {}, Highlight mode = Highlight::Changed, int w = 19,
                  int h = 0, int top = 0) {
    if (!rhs.empty()) {
        cols.push_back({rhs, 1});
    }
    const MatrixXd support = pattern(matrix, rows, cols);
    const bool highlight = compare.size() != 0;
    MatrixXd changed;
    if (highlight) {
        if (mode == Highlight::NewBlocks) {
            changed = support - pattern(compare, rows, cols);
        } else {
            changed = pattern(matrix - compare, rows, cols);
        }
    }

    if (h == 0) {
        h = support.rows() > 20 ? 16 : 17;
    }
    const int x = left + 174 - w * int(support.cols()) / 2;
    const int y = top + 62;
    const int right = x + w * support.cols(), bottom = y + h * support.rows();
    plot.text(left + 166, top + 23, title, "middle", ink, 18);
    for (int i = 0; i <= support.rows(); ++i) {
        const int v = y + h * i;
        plot.line(x, v, right, v, "#444444", 0.6);
        if (i < support.rows()) {
            plot.text(x - 8, v + h / 2 + 4, rows[i].label, "end", ink, 14);
        }
    }
    for (int j = 0; j <= support.cols(); ++j) {
        const int u = x + w * j;
        plot.line(u, y, u, bottom, "#444444", 0.6);
        if (j == support.cols()) {
            break;
        }
        const bool vector = !rhs.empty() && j + 1 == support.cols();
        plot.text(u + w / 2.0, y - 8, cols[j].label, "middle", ink, 13);
        if (vector) {
            plot.line(u, y, u, bottom, ink, 1.2);
        }
        for (int i = 0; i < support.rows(); ++i) {
            if (!support(i, j)) {
                continue;
            }
            const auto color = highlight && changed(i, j) ? orange : vector ? teal : blue;
            plot.out << "<rect x='" << u + 1 << "' y='" << y + h * i + 1 << "' width='" << w - 2
                     << "' height='" << h - 2 << "' fill='" << color << "'/>";
        }
    }
    for (int side : {-1, 1}) {
        int edge = side < 0 ? x - 2 : right + 2;
        plot.line(edge, y, edge, bottom);
        for (int v : {y, bottom}) {
            plot.line(edge, v, edge - side * 4, v);
        }
    }
}
} // namespace figures
