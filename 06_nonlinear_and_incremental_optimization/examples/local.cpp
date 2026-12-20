#include "block_order.hpp"
#include "eliminate.hpp"
int main(int argc,char** argv) {
    constexpr int np = slam::poses, n = slam::variables, nl = slam::landmarks, m = slam::rows;
    Problem p;
    // Landmark-first elimination leaves cached landmark conditionals.
    MatrixXd H=p.H(), B=H.topRightCorner(np,nl);
    MatrixXd D=H.bottomRightCorner(nl,nl);
    MatrixXd K=D.ldlt().solve(B.transpose());
    VectorXd c=D.ldlt().solve(p.eta().tail(nl));
    MatrixXd S=H.topLeftCorner(np,np)-B*K;
    VectorXd h=p.eta().head(np)-B*c;
    S = (0.5*(S + S.transpose())).eval();
    // Remove roundoff left by exact cancellations before symbolic ordering.
    S = S.unaryExpr([](double v){return std::abs(v)<1e-12 ? 0.0 : v;});
    const MatrixXd before = S;
    // A pose-only measurement changes the pose subtree and preserves all landmark conditionals.
    VectorXd a(np);
    a.setZero(); a(0)=-1; a(np-3)=1;
    S+=a*a.transpose();
    h+=0.2*a;
    // Factor the updated pose marginal in minimum-degree order.
    const auto graph = figures::pattern(S,figures::poses,figures::poses);
    const BlockOrder order(figures::poses,eliminate(graph,true).order);
    const MatrixXd& P = order.P;
    MatrixXd T=P*S*P.transpose();
    VectorXd poses=P.transpose()*T.llt().solve(P*h);
    VectorXd x(n);
    x<<poses,c-K*poses;
    MatrixXd A(m+1,n);
    A.topRows(m)=p.A;
    A.row(m)<<a.transpose(),Eigen::RowVectorXd::Zero(nl);
    VectorXd b(m+1);
    b<<p.b,0.2;
    check(x.isApprox(A.householderQr().solve(b)),"cached conditional mismatch");
    std::cout<<"updated correction "<<x.transpose()<<'\n';
    if (argc > 1) {
        Plot plot(argc, argv, 374);
        figures::panel(plot,38,"(a)   Original pose information",before,figures::poses,figures::poses);
        figures::panel(plot,414,"(b)   Updated pose information",S,figures::poses,figures::poses,"",before);
        plot.finish();
    }
}
