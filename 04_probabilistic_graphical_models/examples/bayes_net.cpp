#include "panels.hpp"
#include <filesystem>
#include <set>

using namespace figures;

// Eliminate the first landmark by Schur complement and compare with partial QR.
void check_first_marginal(const Problem& data, const MatrixXd& next, int width) {
    const MatrixXd precision = data.Lambda();
    const VectorXd eta = data.eta();
    const int n = data.A.cols();
    const int remaining = n - width;
    const auto D = precision.topLeftCorner(width, width).llt();
    const auto B = precision.topRightCorner(width, remaining);
    const MatrixXd S =
        precision.bottomRightCorner(remaining, remaining) - B.transpose() * D.solve(B);
    const VectorXd g = eta.tail(remaining) - B.transpose() * D.solve(eta.head(width));
    const auto A = next.middleCols(width, remaining);
    check((A.transpose() * A).isApprox(S), "first QR step and Schur complement agree");
    check((A.transpose() * next.col(n)).isApprox(g), "marginal information vector");
}

// Keep the active rows at full width so every column keeps its original label.
// Only columns in the current factor product enter the local QR.
MatrixXd eliminate_by_qr(const Problem& data) {
    const int n = data.A.cols();
    MatrixXd active = augment(data.A, data.b);
    MatrixXd saved = MatrixXd::Zero(n, n + 1);
    int first = 0;
    for (const auto& variable : states) {
        const int width = variable.size;
        std::vector<int> local, untouched;
        for (int i = 0; i < active.rows(); ++i) {
            const bool touches = active.block(i, first, 1, width).norm() > 1e-10;
            (touches ? local : untouched).push_back(i);
        }
        check(local.size() >= static_cast<std::size_t>(width), "enough rows for the conditional");
        std::vector<int> columns;
        for (int j = first; j < n; ++j) {
            for (int i : local) {
                if (std::abs(active(i, j)) > 1e-10) {
                    columns.push_back(j);
                    break;
                }
            }
        }
        columns.push_back(n); // right-hand side
        MatrixXd stack(local.size(), columns.size());
        for (int i = 0; i < stack.rows(); ++i) {
            for (int j = 0; j < stack.cols(); ++j) {
                stack(i, j) = active(local[i], columns[j]);
            }
        }

        const auto qr = stack.leftCols(width).householderQr();
        MatrixXd rotated = qr.householderQ().adjoint() * stack;
        for (int i = 0; i < width; ++i) {
            if (rotated(i, i) < 0) {
                rotated.row(i) *= -1;
            }
        }

        // The top rows encode the conditional. The bottom rows encode the separator
        // factor, which joins the untouched rows for the next elimination step.
        const int bottom = stack.rows() - width;
        MatrixXd next = MatrixXd::Zero(bottom + untouched.size(), n + 1);
        for (int j = 0; j < stack.cols(); ++j) {
            const int col = columns[j];
            saved.block(first, col, width, 1) = rotated.col(j).head(width);
            if (j >= width) {
                next.col(col).head(bottom) = rotated.col(j).tail(bottom);
            }
        }
        for (std::size_t i = 0; i < untouched.size(); ++i) {
            next.row(bottom + i) = active.row(untouched[i]);
        }
        std::cout << variable.label << " | gathered " << local.size() << " rows, saved " << width
                  << ", passed " << bottom << '\n';
        if (first == 0) {
            check_first_marginal(data, next, width);
        }
        active.swap(next);
        first += width;
    }
    return saved;
}

// Each occupied block to the right of the diagonal names a solved parent.
VectorXd back_substitute(const MatrixXd& R, const VectorXd& d, const MatrixXd& support) {
    const int n = R.cols();
    std::vector<int> offset = {0};
    for (const auto& variable : states) {
        offset.push_back(offset.back() + variable.size);
    }
    check(support.row(0).sum() == 4, "first landmark and three separator poses");
    VectorXd delta = VectorXd::Zero(n);
    for (int j = int(states.size()) - 1; j >= 0; --j) {
        const int row = offset[j];
        const int width = states[j].size;
        VectorXd rhs = d.segment(row, width);
        std::cout << "Solve " << states[j].label << " | parents";
        for (int k = j + 1; k < int(states.size()); ++k) {
            if (!support(j, k)) {
                continue;
            }
            const int size = states[k].size;
            rhs -= R.block(row, offset[k], width, size) * delta.segment(offset[k], size);
            std::cout << " " << states[k].label;
        }
        const auto diagonal = R.block(row, row, width, width);
        delta.segment(row, width) = diagonal.triangularView<Eigen::Upper>().solve(rhs);
        std::cout << " | correction " << delta.segment(row, width).transpose() << '\n';
    }
    return delta;
}

void check_pose_coupling(const MatrixXd& R, const MatrixXd& precision) {
    // The pose marginal and the saved landmark conditional contribute
    // opposite cross terms to the original information block.
    const int p1 = slam::pose_offset(0), p3 = slam::pose_offset(2);
    const MatrixXd landmark_term = R.block(0, p1, 2, 3).transpose() * R.block(0, p3, 2, 3);
    const MatrixXd pose_term = R.block(p1, p1, 3, 3).transpose() * R.block(p1, p3, 3, 3);
    check(!pose_term.isZero(1e-10), "the pose marginal couples p1 and p3");
    check(landmark_term.isApprox(-pose_term), "the conditional cancels the coupling");
    check(precision.block(p1, p3, 3, 3).isZero(), "conditional independence given the rest");
    const MatrixXd covariance = precision.inverse();
    check(!covariance.block(p1, p3, 3, 3).isZero(1e-10), "marginal pose correlation");
}

void export_trace(const char* path, const Problem& data, const MatrixXd& support) {
    // Export factor scopes and verify each separator against the saved QR row.
    std::ofstream trace(std::filesystem::path(path).replace_extension(".tsv"));
    trace.exceptions(std::ios::failbit | std::ios::badbit);
    const auto incidence = pattern(data.A, factors, states);
    std::vector<std::set<int>> scopes(factors.size());
    for (const auto& state : states) {
        trace << "node\t" << state.label << '\n';
    }
    for (int i = 0; i < incidence.rows(); ++i) {
        trace << "factor\t" << factors[i].label;
        for (int j = 0; j < incidence.cols(); ++j) {
            if (!incidence(i, j)) {
                continue;
            }
            scopes[i].insert(j);
            trace << '\t' << j;
        }
        trace << '\n';
    }
    for (int j = 0; j < support.rows(); ++j) {
        std::set<int> separator;
        for (auto& scope : scopes) {
            if (!scope.erase(j)) {
                continue;
            }
            separator.insert(scope.begin(), scope.end());
            scope.clear();
        }
        trace << "step\t" << j;
        for (int k = j + 1; k < support.cols(); ++k) {
            check(separator.count(k) == support(j, k), "separator matches conditional");
            if (support(j, k)) {
                trace << '\t' << k;
            }
        }
        trace << '\n';
        scopes.push_back(separator);
    }
}

void draw_bayes_net(Plot& plot, const MatrixXd& R, const MatrixXd& precision,
                    const MatrixXd& support) {
    const MatrixXd original = pattern(precision, states, states);
    panel(plot, 206, "Square root information matrix R", R, states, states, "", precision,
          Highlight::NewBlocks);
    std::vector<Vector2d> position;
    for (int j = 0; j < slam::landmark_count; ++j) {
        position.emplace_back(124 + 128 * j, 520);
    }
    for (int i = 0; i < slam::pose_count; ++i) {
        position.emplace_back(60 + 64 * i, 420);
    }
    for (int i = 0; i < support.rows(); ++i) {
        for (int j = i + 1; j < support.cols(); ++j) {
            if (!support(i, j)) {
                continue;
            }
            const auto color = original(i, j) ? blue : orange;
            Vector2d start = position[j];
            if (!original(i, j)) {
                const Vector2d bend = (start + position[i]) / 2 + Vector2d(0, -50);
                plot.line(start.x(), start.y(), bend.x(), bend.y(), color, 1.8);
                start = bend;
            }
            const Vector2d dir = (position[i] - start).normalized();
            const Vector2d tip = position[i] - 16 * dir;
            plot.line(start.x(), start.y(), tip.x(), tip.y(), color, 1.8);
            for (int side : {-1, 1}) {
                const Vector2d wing = tip - 9 * dir + side * 4 * Vector2d(-dir.y(), dir.x());
                plot.line(wing.x(), wing.y(), tip.x(), tip.y(), color, 1.8);
            }
        }
    }
    for (std::size_t i = 0; i < position.size(); ++i) {
        const auto& p = position[i];
        plot.dot(p.x(), p.y(), 16, blue);
        plot.dot(p.x(), p.y(), 14, "#000000");
        plot.text(p.x(), p.y() + 5, states[i].label);
    }
}

int main(int argc, char** argv) {
    const Problem data;
    const MatrixXd precision = data.Lambda();

    // Forward pass. Each block row of [R | d] represents one saved conditional.
    const MatrixXd saved = eliminate_by_qr(data);
    const MatrixXd R = saved.leftCols(data.A.cols());
    const VectorXd d = saved.col(data.A.cols());
    const MatrixXd reference = precision.llt().matrixU();
    check(R.isApprox(reference), "local QR and joint Cholesky agree");
    check((R.transpose() * d).isApprox(data.eta()), "joint information vector");
    check_pose_coupling(R, precision);

    // Reverse pass. Solve for the MAP correction at the current linearization point.
    const MatrixXd support = pattern(R, states, states);
    const VectorXd delta = back_substitute(R, d, support);
    check((R * delta).isApprox(d), "all conditional residuals vanish");
    check(delta.isApprox(data.solve()), "Bayes net and full QR give the same correction");

    if (argc > 1) {
        export_trace(argv[1], data, support);
        Plot plot(argc, argv, 565);
        draw_bayes_net(plot, R, precision, support);
        plot.finish();
    }
}
