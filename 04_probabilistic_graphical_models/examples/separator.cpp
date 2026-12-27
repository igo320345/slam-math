#include "panels.hpp"

// Show only the factors gathered at the first landmark and their replacement.
int main(int argc, char** argv) {
    using namespace figures;
    const Problem data;
    const MatrixXd incidence = pattern(data.A, factors, states);
    std::vector<int> gathered;
    std::vector<int> separator;
    for (int i = 0; i < incidence.rows(); ++i) {
        if (!incidence(i,0)) continue;
        gathered.push_back(i);
        for (int j = 1; j < incidence.cols(); ++j)
            if (incidence(i,j)) separator.push_back(j);
    }
    check(gathered.size() == 4 && separator.size() == 3, "prior and three bearings");
    if (argc < 2) return 0;

    Plot plot(argc, argv, 240);
    auto variable = [&](int x, int y, int j) {
        plot.dot(x,y,18,blue);
        plot.dot(x,y,16,"#000000");
        plot.text(x,y+5,states[j].label);
    };
    auto factor = [&](int x, int y, const std::string& label) {
        plot.out << "<rect x='" << x-6 << "' y='" << y-6
                 << "' width='12' height='12' fill='" << orange << "'/>";
        plot.text(x+13,y+4,label,"start",ink);
    };
    plot.text(195,23,"(a)   Gather adjacent factors","middle",ink,18);
    plot.text(565,23,"(b)   New separator factor","middle",ink,18);
    plot.line(195,47,195,91,blue,1.5);
    for (int k = 0; k < 3; ++k) {
        const int offset = (k-1)*122;
        plot.line(195,91,195+offset,197,blue,1.5);
        plot.line(565,91,565+offset,197,blue,1.5);
        factor(195+offset/2,144,factors[gathered[k+1]].label);
        variable(195+offset,197,separator[k]);
        variable(565+offset,197,separator[k]);
    }
    factor(195,47,factors[gathered.front()].label);
    variable(195,91,0);
    factor(565,91,"tau");
    plot.finish();
}
