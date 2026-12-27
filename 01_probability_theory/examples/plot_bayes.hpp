#pragma once
#include "plot.hpp"

template <class Prior, class Likelihood, class Posterior>
void plot_bayes(int argc, char** argv, Prior prior, Likelihood likelihood, Posterior posterior) {
    Plot p(argc, argv, 355);
    p.text(64, 25, "Density (m⁻¹)", "start");
    for (int i = 0; i <= 6; ++i) {
        int row = 290 - 40 * i;
        p.line(64, row, 724, row, i ? "#222222" : ink);
        p.text(52, row + 5, "0." + std::to_string(i), "end");
    }
    for (int i = -6; i <= 6; i += 2) {
        int col = 394 + 55 * i;
        p.line(col, 290, col, 295);
        p.text(col, 314, std::to_string(i));
    }
    p.text(394, 341, "Position s (m)");
    auto curve = [&](auto pdf, std::string color, std::string dash, int row, std::string name) {
        p.path([](double t) { return 64 + 660 * t; },
               [&](double t) { return 290 - 400 * pdf(12 * t - 6); }, color, dash);
        p.line(86, row, 126, row, color, 2.4, dash);
        p.text(136, row + 5, name, "start", color);
    };
    curve(prior, blue, "7 4", 68, "Prior  p(s)");
    curve(likelihood, orange, "2 3", 96, "Likelihood  p(y | s)");
    curve(posterior, teal, "none", 124, "Posterior  p(s | y)");
    p.finish();
}
