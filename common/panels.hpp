#pragma once
#include "plot.hpp"

namespace figures {
struct Block {
    std::string label;
    int size;
};
using Blocks = std::vector<Block>;
inline const Blocks states = {{"p₁",3},{"p₂",3},{"p₃",3},{"ℓ₁",2},{"ℓ₂",2}};
inline const Blocks poses(states.begin(), states.begin()+3);
inline const Blocks factors = {
    {"prior p₁",3},{"o₁",3},{"o₂",3},{"prior ℓ₁",2},{"prior ℓ₂",2},
    {"z₁",3},{"z₂",1},{"z₃",1},{"z₄",1}
};
inline const Blocks transformed = {{"p₁",3},{"p₂",3},{"p₃",3},{"ℓ₁",2},{"ℓ₂",2},{"tail",6}};

inline MatrixXd augment(const MatrixXd& M, const VectorXd& rhs) {
    MatrixXd result(M.rows(), M.cols()+1);
    result << M, rhs;
    return result;
}

inline int dimension(const Blocks& blocks) {
    int n = 0;
    for (const auto& block : blocks) n += block.size;
    return n;
}

// The diagram records the support of entire blocks, not individual coordinates.
inline MatrixXd pattern(const MatrixXd& matrix, const Blocks& rows, const Blocks& cols) {
    check(dimension(rows)==matrix.rows() && dimension(cols)==matrix.cols(), "block dimensions");
    MatrixXd support(rows.size(),cols.size());
    int r = 0;
    for (int i = 0; i < rows.size(); ++i) {
        int c = 0;
        for (int j = 0; j < cols.size(); ++j) {
            const auto block = matrix.block(r,c,rows[i].size,cols[j].size);
            support(i,j) = block.cwiseAbs().maxCoeff() > 1e-10;
            c += cols[j].size;
        }
        r += rows[i].size;
    }
    return support;
}

inline void panel(Plot& plot, int left, std::string title, const MatrixXd& matrix,
                  const Blocks& rows, Blocks cols, std::string rhs = "",
                  const MatrixXd& compare = {}) {
    if (!rhs.empty()) cols.push_back({rhs,1});
    const MatrixXd support = pattern(matrix,rows,cols);
    const bool highlight = compare.size() != 0;
    MatrixXd changed;
    if (highlight) changed = pattern(matrix-compare,rows,cols);

    const int top = 70;
    const int width = cols.size() < 5 ? 63 : 49;
    const int height = rows.size() > 6 ? 34 : 43;
    const int origin = left + (336-width*int(cols.size()))/2 + 5;
    plot.text(left+157,26,title,"middle",ink,18);
    for (int j = 0; j < cols.size(); ++j) {
        const int x = origin + j*width;
        const bool vector = !rhs.empty() && j+1==cols.size();
        plot.text(x+width/2,58,cols[j].label,"middle",ink,17);
        if (vector) plot.line(x-2,top,x-2,top+height*rows.size()-4,ink);
        for (int i = 0; i < rows.size(); ++i) {
            const int y = top + i*height;
            if (j==0) plot.text(origin-10,y+height/2+3,rows[i].label,"end",ink,16);
            const auto color = !support(i,j) ? "#edf1f6" :
                highlight && changed(i,j) ? orange : vector ? teal : blue;
            plot.out << "<rect x='" << x << "' y='" << y << "' width='" << width-4
                     << "' height='" << height-4 << "' rx='2' fill='" << color << "'/>\n";
        }
    }
}
}
