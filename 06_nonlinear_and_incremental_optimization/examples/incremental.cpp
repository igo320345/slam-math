#include "block_order.hpp"
#include "eliminate.hpp"
int main(int argc,char** argv) {
    constexpr int n = slam::variables, m = slam::rows;
    Problem p;
    MatrixXd A(m+1,n);
    A.topRows(m)=p.A;
    A.row(m).setZero();
    A(m,slam::pose_offset(0))=-1; A(m,slam::pose_offset(slam::pose_count-1))=1;
    VectorXd b(m+1);
    b<<p.b,0.2;
    MatrixXd R=MatrixXd::Zero(n,n+1);
    MatrixXd before;
    for(int i=0;i<m+1;i++) {
        Eigen::RowVectorXd row(n+1);
        row<<A.row(i),b(i);
        int rotations=0;
        for(int k=0;k<n;k++) {
            double a=R(k,k), d=row(k);
            if(d==0) continue;
            double norm=std::hypot(a,d);
            Eigen::RowVectorXd old=R.row(k);
            R.row(k)=(a*old+d*row)/norm;
            row=(a*row-d*old)/norm;
            rotations++;
        }
        std::cout<<"row "<<i<<" rotations "<<rotations<<'\n';
        if(i<m-1) continue;
        VectorXd x=R.leftCols(n).triangularView<Eigen::Upper>().solve(R.col(n));
        check(x.isApprox(A.topRows(i+1).householderQr().solve(b.head(i+1))),"batch QR");
        std::cout<<"correction "<<x.transpose()<<'\n';
        if (i==m-1) before = R.leftCols(n);
    }
    using namespace figures;
    const MatrixXd Lambda = A.transpose()*A;
    const Trace trace = eliminate_minimum_degree(pattern(Lambda,states,states));
    const BlockOrder order(states,trace.order);
    const MatrixXd permuted = order.P * Lambda * order.P.transpose();
    const MatrixXd U = permuted.llt().matrixU();
    check((U.transpose()*U).isApprox(permuted), "reordered factor");
    std::cout << "Reordered square root\n" << U << '\n';

    if (argc > 1) {
        Plot plot(argc, argv, 374);
        panel(plot,38,"(a)   Before loop closure",before,states,states);
        panel(plot,414,"(b)   After loop closure",R.leftCols(n),states,states,"",before);
        plot.finish();
    }
}
