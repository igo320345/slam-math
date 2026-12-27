#include "panels.hpp"

// The principal information submatrix gives the conditional precision of
// the first landmark and poses p1–p3 given all other corrections.
int main(int argc, char** argv) {
    using namespace figures;
    const Problem data;
    const MatrixXd Lambda = data.Lambda();
    constexpr int p = slam::landmark_count;
    const Blocks local = {states[0], states[p], states[p + 1], states[p + 2]};
    const int first = slam::pose_offset(0);
    MatrixXd sub(11, 11);
    sub << Lambda.topLeftCorner(2, 2), Lambda.block(0, first, 2, 9), Lambda.block(first, 0, 9, 2),
        Lambda.block(first, first, 9, 9);
    const MatrixXd support = pattern(sub, local, local);
    check(support.isApprox(support.transpose()), "undirected pattern");
    check(!support(1, 3) && support(0, 1) && support(0, 3), "shared landmark");
    if (argc < 2) {
        return 0;
    }
    Plot plot(argc, argv, 285);
    panel(plot, 38, "(a)   Information submatrix", sub, local, local, "", {}, Highlight::Changed,
          50, 48);
    plot.text(565, 23, "(b)   Undirected graph", "middle", ink, 18);
    const int x[] = {565, 440, 565, 690}, y[] = {78, 220, 220, 220};
    for (int i = 0; i < 4; ++i) {
        for (int j = i + 1; j < 4; ++j) {
            if (support(i, j)) {
                plot.line(x[i], y[i], x[j], y[j], blue, 2);
            }
        }
    }
    for (int i = 0; i < 4; ++i) {
        plot.dot(x[i], y[i], 20, blue);
        plot.dot(x[i], y[i], 18, "#000000");
        plot.text(x[i], y[i] + 5, local[i].label, "middle", ink, 19);
    }
    plot.finish();
}
