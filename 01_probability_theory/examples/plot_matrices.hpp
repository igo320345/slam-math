#pragma once
#include "plot.hpp"
#include <sstream>

inline void plot_matrices(int argc, char** argv, const MatrixXd& Sigma, const MatrixXd& A) {
    Plot plot(argc, argv, 396);
    const char* labels[] = {"x₀", "x₁", "x₂", "x₃", "x₄", "l₁", "l₂"};
    const int cell = 44;
    const int top = 65;

    auto panel = [&](int left, const MatrixXd& matrix, std::string title, int decimals) {
        plot.text(left + 154, 24, title, "middle", ink, 18);
        for (int i = 0; i < 7; ++i) {
            plot.text(left + cell*i + 22, top - 10, labels[i], "middle", ink, 17);
            plot.text(left - 17, top + cell*i + 27, labels[i], "middle", ink, 17);
        }

        for (int i = 0; i < 7; ++i) {
            for (int j = 0; j < 7; ++j) {
                const double value = matrix(i, j);
                const double strength = std::abs(value) / matrix.maxCoeff();
                const int x = left + cell*j;
                const int y = top + cell*i;
                plot.out << "<rect x='" << x << "' y='" << y << "' width='43' height='43'"
                         << " fill='" << (value < 0 ? orange : blue)
                         << "' fill-opacity='" << strength << "'/>";
                std::ostringstream label;
                label << std::fixed << std::setprecision(decimals) << value;
                const auto color = strength > 0.68 ? "white" : value == 0 ? "#8893a1" : ink;
                plot.text(x + 22, y + 5 + 22, label.str(), "middle", color, 16);
            }
        }
        // Separate the trajectory and landmark blocks.
        plot.line(left, top + 5*cell, left + 7*cell, top + 5*cell);
        plot.line(left + 5*cell, top, left + 5*cell, top + 7*cell);
    };
    panel(46, Sigma, "(a)   Covariance  Σ  (m²)", 2);
    panel(425, A, "(b)   Information  A  (m⁻²)", 0);
    plot.finish();
}
