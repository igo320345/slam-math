#include "block_order.hpp"
#include "eliminate.hpp"
int main(int argc,char** argv) {
    Problem p;
    // Landmark-first elimination leaves two cached leaf conditionals.
    MatrixXd H=p.H(), B=H.topRightCorner(9,4);
    MatrixXd D=H.bottomRightCorner(4,4);
    MatrixXd K=D.ldlt().solve(B.transpose());
    VectorXd c=D.ldlt().solve(p.eta().tail(4));
    MatrixXd S=H.topLeftCorner(9,9)-B*K;
    VectorXd h=p.eta().head(9)-B*c;
    S = (0.5*(S + S.transpose())).eval();
    // Remove roundoff left by exact cancellations before symbolic ordering.
    S = S.unaryExpr([](double v){return std::abs(v)<1e-12 ? 0.0 : v;});
    const MatrixXd before = S;
    // A pose-only measurement changes the pose subtree but neither leaf.
    VectorXd a(9);
    a.setZero(); a(0)=-1; a(6)=1;
    S+=a*a.transpose();
    h+=0.2*a;
    // After closing the triangle all poses tie. Eliminate the newest pose first.
    const auto graph = figures::pattern(S,figures::poses,figures::poses);
    check(graph.isOnes(), "pose triangle");
    const BlockOrder order(figures::poses,{2,1,0});
    const MatrixXd& P = order.P;
    MatrixXd T=P*S*P.transpose();
    VectorXd poses=P.transpose()*T.llt().solve(P*h);
    VectorXd x(13);
    x<<poses,c-K*poses;
    MatrixXd A(20,13);
    A.topRows(19)=p.A;
    A.row(19)<<a.transpose(),0,0,0,0;
    VectorXd b(20);
    b<<p.b,0.2;
    check(x.isApprox(A.householderQr().solve(b)),"cached conditional mismatch");
    std::cout<<"updated correction "<<x.transpose()<<'\n';
    if (argc > 1) {
        Plot plot(argc,argv,225);
        figures::panel(plot,38,"(a)   Original pose information",before,figures::poses,figures::poses);
        figures::panel(plot,414,"(b)   Updated pose information",S,figures::poses,figures::poses,"",before);
        plot.finish();
    }
}
