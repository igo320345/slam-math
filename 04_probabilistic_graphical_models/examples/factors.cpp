#include "scene.hpp"

int main(int argc, char** argv) {
    constexpr int np = slam::poses, n = slam::variables, nl = slam::landmarks;
    const Problem data;
    const MatrixXd Lambda = data.H();
    const VectorXd eta = data.eta();

    // p(delta_l | delta_p) has mean h - K delta_p.
    const MatrixXd B = Lambda.topRightCorner(np,nl);
    const auto D = Lambda.bottomRightCorner(nl,nl).llt();
    const MatrixXd K = D.solve(B.transpose());
    const VectorXd h = D.solve(eta.tail(nl));
    const MatrixXd S = Lambda.topLeftCorner(np,np) - B*K;
    const VectorXd g = eta.head(np) - B*h;
    const VectorXd poses = S.llt().solve(g);
    VectorXd delta(n);
    delta << poses, h-K*poses;
    check(delta.isApprox(data.solve()), "joint recovery");
    check(S.inverse().isApprox(Lambda.inverse().topLeftCorner(np,np)), "marginal");
    std::cout << "Conditional offset " << h.transpose() << "\nK\n" << K
              << "\nPose precision\n" << S << "\nCorrection " << delta.transpose() << '\n';

    if (argc>1) scene(argc,argv,slam::initial_state(),true);
}
