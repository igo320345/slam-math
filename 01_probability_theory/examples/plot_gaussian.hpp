#pragma once
#include "density.hpp"
#include "plot.hpp"

inline void plot_gaussian(int argc, char** argv, const Eigen::Matrix2d& Sigma,
                          const Eigen::Vector2d& mu, double y, double mean, double variance) {
    Plot p(argc, argv, 375);
    p.text(58, 24, "(a)   Joint PDF   p(s, y)", "start");
    p.text(437, 24, "(b)   Marginal and conditional PDFs", "start");
    for (int tick = -6; tick <= 6; tick += 3) {
        double row = 180 - 20 * tick;
        p.line(58, row, 338, row, "#222222");
        p.line(198 + 20 * tick, 40, 198 + 20 * tick, 320, "#222222");
        p.text(47, row + 5, std::to_string(tick), "end");
        p.text(198 + 20 * tick, 341, std::to_string(tick));
        p.text(577 + 20 * tick, 341, std::to_string(tick));
    }
    p.text(16, 185, "y");
    for (int x : {198, 577}) {
        p.text(x, 364, "s (m)");
    }
    p.line(58, 320, 338, 320);
    // Transform unit circles into contours of constant Mahalanobis distance.
    Eigen::Matrix2d L = Sigma.llt().matrixL();
    for (int r : {3, 2, 1}) {
        auto coord = [&](double t, int i) {
            double a = 2 * std::acos(-1.) * t;
            return mu(i) + r * L.row(i).dot(Eigen::Vector2d(std::cos(a), std::sin(a)));
        };
        p.path([&](double t) { return 198 + 20 * coord(t, 0); },
               [&](double t) { return 180 - 20 * coord(t, 1); }, blue, "none",
               r == 3   ? "#0D1D21"
               : r == 2 ? "#1E444D"
                        : "#306B79");
    }
    p.line(58, 180 - 20 * y, 338, 180 - 20 * y, orange, 2, "6 3");
    p.text(68, 144, "observed y", "start", orange);
    p.dot(198 + 20 * mean, 180 - 20 * y, 4.5, teal);
    for (int i = 0; i <= 6; i++) {
        int row = 320 - 45 * i;
        p.line(437, row, 717, row, i ? "#222222" : ink);
        p.text(426, row + 5, "0." + std::to_string(i), "end");
    }
    auto axis = [](double t) { return 437 + 280 * t; };
    p.path(
        axis, [&](double t) { return 320 - 450 * normal(14 * t - 7, mu(0), Sigma(0, 0)); }, blue,
        "7 4");
    p.path(axis, [&](double t) { return 320 - 450 * normal(14 * t - 7, mean, variance); }, teal);
    p.text(445, 82, "p(s | y)", "start", teal);
    p.text(454, 176, "p(s)", "start", blue);
    p.dot(577 + 20 * mean, 320 - 450 * normal(mean, mean, variance), 4.5, teal);
    p.finish();
}
