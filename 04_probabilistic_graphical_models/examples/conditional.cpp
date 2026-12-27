#include "panels.hpp"

// One complete block row of R describes the first landmark's conditional.
int main(int argc, char** argv) {
    using namespace figures;
    const Problem data;
    const MatrixXd R = data.Lambda().llt().matrixU();
    const VectorXd d = R.transpose().triangularView<Eigen::Lower>().solve(data.eta());
    const auto support = pattern(R, states, states);
    Blocks family = {states.front()};
    int coordinates = family.front().size;
    for (int j = 1; j < support.cols(); ++j) {
        if (!support(0, j)) {
            continue;
        }
        family.push_back(states[j]);
        coordinates += states[j].size;
    }
    check(family.size() == 4, "three observing poses");
    MatrixXd row(2, coordinates);
    int target = 0, source = 0;
    for (int j = 0; j < support.cols(); ++j) {
        const int width = states[j].size;
        if (support(0, j)) {
            row.middleCols(target, width) = R.block(0, source, 2, width);
            target += width;
        }
        source += width;
    }
    const VectorXd delta = data.solve();
    const auto parents = delta.segment(slam::pose_offset(0), 9);
    check((row.leftCols(2) * delta.head(2) + row.rightCols(9) * parents).isApprox(d.head(2)),
          "first conditional at the joint Gaussian MAP correction");
    if (argc < 2) {
        return 0;
    }
    Plot plot(argc, argv, 240);
    panel(plot, 38, "(a)   First block row of R", row, {family[0]}, family, "", {},
          Highlight::Changed, 59, 48);
    plot.text(565, 23, "(b)   Landmark conditional", "middle", ink, 18);
    const Vector2d child(565, 178);
    for (int k = 1; k <= 3; ++k) {
        const Vector2d parent(565 + 105 * (k - 2), 64);
        const Vector2d direction = (child - parent).normalized();
        const Vector2d normal(-direction.y(), direction.x());
        const Vector2d tip = child - 20 * direction;
        plot.line(parent.x(), parent.y(), tip.x(), tip.y(), blue, 2);
        for (int side : {-1, 1}) {
            const Vector2d wing = tip - 12 * direction + side * 5 * normal;
            plot.line(wing.x(), wing.y(), tip.x(), tip.y(), blue, 2);
        }
        plot.dot(parent.x(), parent.y(), 19, blue);
        plot.dot(parent.x(), parent.y(), 17, "#000000");
        plot.text(parent.x(), parent.y() + 5, family[k].label);
    }
    plot.dot(child.x(), child.y(), 19, blue);
    plot.dot(child.x(), child.y(), 17, "#000000");
    plot.text(child.x(), child.y() + 5, family[0].label);
    plot.finish();
}
