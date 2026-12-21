#include "panels.hpp"
#include "eliminate.hpp"
#include <sstream>

// Count one update for each block in the upper triangle of a pivot's
// remaining neighborhood, including its diagonal. Block sizes may differ.
std::size_t block_updates(const Trace& trace) {
    std::size_t total = 0;
    for (const auto& neighbors : trace.later) {
        const auto k = neighbors.size();
        total += k*(k+1)/2;
    }
    return total;
}

// §2.6. Each landmark occupies the next two leading coordinates.
int main(int argc, char** argv) {
    using namespace figures;
    const int n = slam::variables, np = slam::poses;
    const Problem problem;
    MatrixXd Lambda = problem.Lambda();
    VectorXd eta = problem.eta();

    const MatrixXd R = Lambda.llt().matrixU();
    const VectorXd d = R.transpose().triangularView<Eigen::Lower>().solve(eta);
    const auto qr = problem.A.householderQr();
    MatrixXd U = qr.matrixQR().topRows(n).triangularView<Eigen::Upper>();
    VectorXd rhs = (qr.householderQ().adjoint()*problem.b).head(n);
    for (int i=0; i<n; ++i) {
        if (U(i,i)<0) {
            U.row(i) *= -1;
            rhs(i) *= -1;
        }
    }
    check(U.isApprox(R) && rhs.isApprox(d), "joint QR and Cholesky");

    const auto joint = pattern(Lambda, states, states);
    const auto initial_poses = joint.bottomRightCorner(slam::pose_count,slam::pose_count);
    const auto mixed = eliminate(joint,true);
    const auto natural = eliminate(joint,false);
    std::size_t landmark_updates = 0;
    std::cout << "Joint dimension: " << n << '\n';
    for (int j=0; j<slam::landmark_count; ++j) {
        const auto k = natural.later[j].size();
        landmark_updates += k*(k+1)/2;
        const int remaining = Lambda.rows()-2;
        const MatrixXd D = Lambda.topLeftCorner(2,2);
        const MatrixXd B = Lambda.topRightCorner(2,remaining);
        const auto pivot = D.llt();
        const VectorXd h = pivot.solve(eta.head(2));
        const MatrixXd K = pivot.solve(B);
        const MatrixXd S = Lambda.bottomRightCorner(remaining,remaining) - B.transpose()*K;
        const VectorXd g = eta.tail(remaining) - B.transpose()*h;

        // The current rows encode the conditional. The trailing rows encode the marginal.
        const int first = slam::landmark_offset(j);
        const auto T = R.block(first,first,2,2).triangularView<Eigen::Upper>();
        check(T.solve(d.segment(first,2)).isApprox(h), "conditional offset");
        check(T.solve(R.block(first,first+2,2,remaining)).isApprox(K), "conditional slope");
        const auto tail = R.bottomRightCorner(remaining,remaining);
        check((tail.transpose()*tail).isApprox(S), "marginal information matrix");
        check((tail.transpose()*d.tail(remaining)).isApprox(g), "marginal information vector");
        std::cout << "After landmark " << j+1 << ": " << remaining
                  << " coordinates, information error " << (tail.transpose()*tail-S).norm() << '\n';
        Lambda = S;
        eta = g;
    }

    const auto pose_graph = pattern(Lambda, figures::poses, figures::poses);
    const auto pose_updates = block_updates(eliminate(pose_graph,true));
    const auto new_links = (pose_graph-initial_poses).cwiseMax(0).sum()/2;
    std::cout << "New pose pairs after marginalization: " << new_links
              << "\nBlock updates with landmarks eliminated first: " << landmark_updates
              << " + " << pose_updates << " = " << landmark_updates+pose_updates
              << "\nBlock updates with joint minimum degree: " << block_updates(mixed) << '\n';

    const MatrixXd R_p = R.bottomRightCorner(np,np);
    const MatrixXd pose_factor = Lambda.llt().matrixU();
    check(R_p.isApprox(pose_factor), "pose Cholesky factor");
    const VectorXd delta_p = R_p.triangularView<Eigen::Upper>().solve(d.tail(np));
    check(delta_p.isApprox(problem.solve().tail(np)), "pose solution");
    check(pattern(R_p,poses,poses).isApprox(MatrixXd(pose_graph.triangularView<Eigen::Upper>())),
          "pose factor adds no further fill");

    auto density = [](const MatrixXd& matrix, const Blocks& labels) {
        const auto count = (matrix.array().abs()>1e-10).count();
        const auto occupied = pattern(matrix,labels,labels).sum();
        const auto blocks = labels.size()*labels.size();
        std::ostringstream line;
        line << std::fixed << std::setprecision(2) << count << " / " << matrix.size()
             << " entries (" << 100.0*count/matrix.size() << "%)";
        std::cout << line.str() << ", upper triangle: "
                  << 200.0*count/(matrix.rows()*(matrix.rows()+1)) << "%"
                  << ", occupied blocks: " << occupied << "/" << blocks
                  << " (" << 100.0*occupied/blocks << "%)\n";
        return line.str();
    };
    std::cout << "Joint: ";
    const auto joint_label = density(R,states);
    std::cout << "Pose marginal: ";
    const auto pose_label = density(R_p,poses);

    if (argc > 1) {
        MatrixXd pose_only = R;
        pose_only.topRows(slam::landmarks).setZero();
        Plot plot(argc,argv,390);
        panel(plot,38,"(a)   Joint",R,states,states,"",pose_only);
        panel(plot,414,"(b)   Pose marginal",R_p,poses,poses,"",
              problem.Lambda().bottomRightCorner(np,np),Highlight::NewBlocks,28,25);
        plot.text(212,368,joint_label);
        plot.text(588,368,pose_label);
        plot.finish();
    }
}
