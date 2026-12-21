#include "panels.hpp"
#include <vector>

// Eliminate one variable using only the measurement and prior rows that touch it.
// Full-width columns make the comparison with the global system explicit.
MatrixXd partial_qr(const Problem& data, int variable) {
    using namespace figures;
    const auto incidence = pattern(data.A, factors, states);
    int first = 0;
    for (int j=0; j<variable; ++j) first += states[j].size;
    const int width = states[variable].size;

    std::vector<int> active, untouched;
    int row = 0;
    std::cout << "Eliminate " << states[variable].label << " using";
    for (int i=0; i<factors.size(); ++i) {
        const bool touches = incidence(i,variable);
        if (touches) std::cout << " " << factors[i].label;
        for (int k=0; k<factors[i].size; ++k)
            (touches ? active : untouched).push_back(row++);
    }
    std::cout << '\n';

    // Collect the pivot columns F, all other columns E, and RHS c.
    MatrixXd F(active.size(),width), E(active.size(),data.A.cols()-width);
    VectorXd c(active.size());
    const MatrixXd pivot = data.A.middleCols(first,width);
    MatrixXd rest(data.A.rows(),E.cols());
    rest << data.A.leftCols(first), data.A.rightCols(E.cols()-first);
    for (int i=0; i<active.size(); ++i) {
        F.row(i) = pivot.row(active[i]);
        E.row(i) = rest.row(active[i]);
        c(i) = data.b(active[i]);
    }

    // Only the pivot is triangularized. Keep the top rows for back substitution.
    const auto qr = F.householderQr();
    const MatrixXd R = qr.matrixQR().topRows(width).triangularView<Eigen::Upper>();
    const MatrixXd transformed = qr.householderQ().adjoint()*E;
    const VectorXd rhs = qr.householderQ().adjoint()*c;
    const auto T = transformed.topRows(width);
    const auto d = rhs.head(width);
    std::cout << "Saved rows [R | d]\n" << augment(R,d)
              << "\nT\n" << T << '\n';

    // Stack the remaining local rows with all untouched rows.
    MatrixXd reduced(rest.rows()-width,rest.cols());
    VectorXd b(reduced.rows());
    const int bottom = F.rows()-width;
    reduced.topRows(bottom) = transformed.bottomRows(bottom);
    b.head(bottom) = rhs.tail(bottom);
    for (int i=0; i<untouched.size(); ++i) {
        reduced.row(bottom+i) = rest.row(untouched[i]);
        b(bottom+i) = data.b(untouched[i]);
    }

    // Compare both information parameters with direct block elimination.
    const MatrixXd D = F.transpose()*F;
    const MatrixXd B = F.transpose()*E;
    const MatrixXd S = rest.transpose()*rest - B.transpose()*D.llt().solve(B);
    const VectorXd g = rest.transpose()*data.b - B.transpose()*D.llt().solve(F.transpose()*c);
    check((reduced.transpose()*reduced).isApprox(S), "partial QR precision");
    check((reduced.transpose()*b).isApprox(g), "partial QR vector");
    const VectorXd u = reduced.householderQr().solve(b);
    const VectorXd x = R.triangularView<Eigen::Upper>().solve(d-T*u);
    VectorXd delta(data.A.cols());
    delta << u.head(first), x, u.tail(u.size()-first);
    check(delta.isApprox(data.solve()), "conditional recovery");
    return S;
}

int main(int argc, char** argv) {
    using namespace figures;
    const Problem data;
    const MatrixXd S = partial_qr(data,0);
    partial_qr(data,slam::landmark_count);
    if (argc>1) {
        const MatrixXd Lambda = data.Lambda();
        MatrixXd retained = Lambda;
        retained.topRows(2).setZero();
        retained.leftCols(2).setZero();
        const Blocks rest(states.begin()+1,states.end());
        Plot plot(argc,argv,355);
        panel(plot,38,"(a)   Before elimination",Lambda,states,states,"",retained);
        panel(plot,414,"(b)   After eliminating first landmark",S,rest,rest,"",
              retained.bottomRightCorner(S.rows(),S.cols()),Highlight::NewBlocks);
        plot.finish();
    }
}
