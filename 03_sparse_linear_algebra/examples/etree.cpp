#include "column_order.hpp"
#include "column_tree.hpp"
#include <filesystem>

// Column j starts with only its diagonal marked. Each path stops at the first
// marked row, which can belong to a path already visited in this column.
MatrixXd elimination_reach(const MatrixXd& input, const Parents& parent, std::ofstream& trace) {
    const int block_count = input.cols();
    MatrixXd predicted = MatrixXd::Identity(block_count, block_count);
    for (int j = 0; j < block_count; ++j) {
        for (int seed = 0; seed < j; ++seed) {
            if (!input(seed, j)) {
                continue;
            }
            if (trace.is_open()) {
                trace << "seed\t" << j << '\t' << seed << '\n';
            }
            int row = seed;
            while (!predicted(row, j)) {
                predicted(row, j) = 1;
                if (trace.is_open()) {
                    trace << "visit\t" << j << '\t' << row << '\n';
                }
                row = parent[row];
                check(row >= 0 && row <= j, "parent path must reach the target column");
            }
            if (trace.is_open()) {
                trace << "stop\t" << j << '\t' << row << '\n';
            }
        }
    }
    return predicted;
}

// Parent indices increase in factorization order, so visit parents first.
void draw_tree(Plot& plot, int center, const Parents& parent, const figures::Blocks& labels) {
    const int block_count = parent.size();
    std::vector<int> depth(block_count), count(block_count), slot(block_count), x(block_count),
        y(block_count);
    for (int i = block_count - 1; i >= 0; --i) {
        if (parent[i] >= 0) {
            depth[i] = depth[parent[i]] + 1;
        }
        ++count[depth[i]];
    }
    for (int i = 0; i < block_count; ++i) {
        const int level = depth[i];
        x[i] = center + 42 * (2 * slot[level]++ - count[level] + 1);
        y[i] = 396 + 31 * level;
    }
    for (int i = 0; i < block_count; ++i) {
        const int p = parent[i];
        if (p >= 0) {
            plot.line(x[i], y[i], x[p], y[p], ink, 1.5);
        }
    }
    for (int i = 0; i < block_count; ++i) {
        const auto color = blue;
        plot.dot(x[i], y[i], 12, color);
        plot.dot(x[i], y[i], 10.8, "#000000");
        plot.text(x[i], y[i] + 4, labels[i].label, "middle", color, 15);
    }
}

void write_tree(std::ofstream& trace, bool colamd, const figures::Blocks& labels,
                const MatrixXd& input, const Parents& parent) {
    if (trace.is_open()) {
        trace << "order\t" << (colamd ? "Block COLAMD" : "Landmarks first") << '\n';
        for (int i = 0; i < input.rows(); ++i) {
            trace << "node\t" << labels[i].label << '\t' << parent[i] << '\n';
            for (int j = 0; j < input.cols(); ++j) {
                if (input(i, j)) {
                    trace << "input\t" << i << '\t' << j << '\n';
                }
            }
        }
    }
}

void check_parents(const MatrixXd& actual, const Parents& parent, const figures::Blocks& labels) {
    for (int i = 0; i < actual.rows(); ++i) {
        int first = -1;
        for (int j = i + 1; j < actual.cols(); ++j) {
            if (actual(i, j)) {
                first = j;
                break;
            }
        }
        check(first == parent[i], "parent is first structural block after diagonal");
        std::cout << labels[i].label << " -> " << (first == -1 ? "root" : labels[first].label)
                  << '\n';
    }
}

void draw_prediction(Plot& plot, int left, const std::string& name, figures::Blocks labels,
                     const MatrixXd& input, const Parents& parent, const MatrixXd& predicted) {
    using namespace figures;
    // Input and prediction already contain one entry per variable block.
    for (auto& block : labels) {
        block.size = 1;
    }
    panel(plot, left, name + " Λ", input, labels, labels);
    plot.text(left + 166, 365, "Elimination tree", "middle", ink, 18);
    draw_tree(plot, left + 166, parent, labels);
    panel(plot, left, "Predicted R", predicted, labels, labels, "", input, Highlight::NewBlocks, 19,
          17, 890);
    const int fill = (predicted - input).cwiseMax(0).sum();
    plot.text(left + 166, 1244,
              std::to_string(int(predicted.sum())) + " blocks, " + std::to_string(fill) +
                  " fill blocks");
}

int main(int argc, char** argv) {
    using namespace figures;
    const Problem data;
    Plot plot(argc, argv, 1260);
    std::ofstream trace;
    if (argc > 1) {
        trace.exceptions(std::ios::failbit | std::ios::badbit);
        trace.open(std::filesystem::path(argv[1]).replace_extension(".tsv"));
    }
    for (bool colamd : {false, true}) {
        const BlockOrder order = column_order(data.A, colamd);
        const MatrixXd A = data.A * order.P.transpose();
        const MatrixXd information = A.transpose() * A;
        // Use the observed block pattern as the input graph for this example.
        // The tree and reach algorithm use only that graph to predict possible entries of R.
        const MatrixXd input = pattern(information, order.labels, order.labels);
        const Parents parent = information_tree(input);
        write_tree(trace, colamd, order.labels, input, parent);
        const MatrixXd predicted = elimination_reach(input, parent, trace);

        // Only now compute the numerical factor and compare its block pattern.
        const MatrixXd R = information.llt().matrixU();
        const MatrixXd actual = pattern(R, order.labels, order.labels);
        check(predicted.isApprox(actual), "symbolic and numerical patterns in this example");
        const std::string name = colamd ? "(b)   Block COLAMD" : "(a)   Landmarks first";
        std::cout << name << " | predicted R blocks: " << predicted.sum() << '\n';
        check_parents(actual, parent, order.labels);
        if (argc > 1) {
            draw_prediction(plot, colamd ? 414 : 38, name, order.labels, input, parent, predicted);
        }
    }
    plot.finish();
}
