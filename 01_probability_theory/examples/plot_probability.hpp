#pragma once
#include <sstream>
#include "plot.hpp"

inline void plot_trajectory(int argc, char** argv, const Problem& data) {
    Plot plot(argc, argv, 214);
    const int col[] = {70, 225, 380, 535, 690, 147, 612};
    const int row[] = {155, 155, 155, 155, 155, 51, 51};
    const char* names[] = {"x₀", "x₁", "x₂", "x₃", "x₄", "l₁", "l₂"};
    const char* readings[] = {"", "u₁", "u₂", "u₃", "u₄", "z₀₁", "z₁₁", "z₃₂", "z₄₂"};
    for (int k = 1; k <= 8; ++k) {
        const auto [i, j, value] = data.factors[k];
        const bool observation = j >= 5;
        const auto color = observation ? orange : blue;
        plot.line(col[i], row[i], col[j], row[j], color, 2, observation ? "6 4" : "none");
        std::ostringstream label;
        label << readings[k] << " = " << value;
        const int offset = observation ? (col[i] < col[j] ? -47 : 47) : 0;
        plot.text((col[i]+col[j])/2 + offset, observation ? 104 : 143, label.str(), "middle", color);
    }
    for (int i = 0; i < 7; ++i) {
        plot.dot(col[i], row[i], 6, ink);
        plot.text(col[i], row[i] + (i < 5 ? 27 : -15), names[i], "middle", ink, 18);
    }
    plot.finish();
}
