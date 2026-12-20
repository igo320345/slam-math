#include "plot.hpp"

int main(int argc, char** argv) {
    const Problem data;
    const MatrixXd Lambda = data.H();
    const VectorXd eta = data.eta();

    // p(delta_l | delta_p) has mean h - K delta_p.
    const MatrixXd B = Lambda.topRightCorner(9,4);
    const auto D = Lambda.bottomRightCorner(4,4).llt();
    const MatrixXd K = D.solve(B.transpose());
    const VectorXd h = D.solve(eta.tail(4));
    const MatrixXd S = Lambda.topLeftCorner(9,9) - B*K;
    const VectorXd g = eta.head(9) - B*h;
    const VectorXd poses = S.llt().solve(g);
    VectorXd delta(13);
    delta << poses, h-K*poses;
    check(delta.isApprox(data.solve()), "joint recovery");
    check(S.inverse().isApprox(Lambda.inverse().topLeftCorner(9,9)), "marginal");
    std::cout << "Conditional offset " << h.transpose() << "\nK\n" << K
              << "\nPose precision\n" << S << "\nCorrection " << delta.transpose() << '\n';

    if (argc < 2) return 0;
    Plot plot(argc,argv,325);
    const int x[] = {115,355,595,235,665};
    const int y[] = {214,214,214,86,86};
    const char* names[] = {"p₁","p₂","p₃","ℓ₁","ℓ₂"};
    auto factor = [&](int i,int j,int fx,int fy,const char* name) {
        plot.line(x[i],y[i],fx,fy,blue,1.8);
        if (j>=0) plot.line(x[j],y[j],fx,fy,blue,1.8);
        plot.out << "<rect x='" << fx-6 << "' y='" << fy-6 << "' width='12' height='12' fill='" << orange << "'/>";
        plot.text(fx+13,fy-8,name,"start");
    };
    factor(0,-1,42,214,"prior");
    factor(0,1,235,214,"o₁");
    factor(1,2,475,214,"o₂");
    factor(3,-1,235,30,"prior");
    factor(4,-1,665,30,"prior");
    factor(0,-1,115,290,"z₁");
    factor(0,3,175,150,"z₂");
    factor(1,3,295,150,"z₃");
    factor(2,4,630,150,"z₄");
    for (int i=0;i<5;i++) {
        plot.dot(x[i],y[i],20,blue);
        plot.text(x[i],y[i]+5,names[i],"middle","white",17);
    }
    plot.finish();
}
