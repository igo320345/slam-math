#include "block_order.hpp"
#include "eliminate.hpp"
int main(int argc,char** argv) {
    Problem p;
    MatrixXd A(20,13);
    A.topRows(19)=p.A;
    A.row(19).setZero();
    A(19,0)=-1; A(19,6)=1;
    VectorXd b(20);
    b<<p.b,0.2;
    MatrixXd R=MatrixXd::Zero(13,14);
    MatrixXd before;
    for(int i=0;i<20;i++) {
        Eigen::RowVectorXd row(14);
        row<<A.row(i),b(i);
        int rotations=0;
        for(int k=0;k<13;k++) {
            double a=R(k,k), d=row(k);
            if(d==0) continue;
            double norm=std::hypot(a,d);
            Eigen::RowVectorXd old=R.row(k);
            R.row(k)=(a*old+d*row)/norm;
            row=(a*row-d*old)/norm;
            rotations++;
        }
        std::cout<<"row "<<i<<" rotations "<<rotations<<'\n';
        if(i<18) continue;
        VectorXd x=R.leftCols(13).triangularView<Eigen::Upper>().solve(R.col(13));
        check(x.isApprox(A.topRows(i+1).householderQr().solve(b.head(i+1))),"batch QR");
        std::cout<<"correction "<<x.transpose()<<'\n';
        if (i==18) before = R.leftCols(13);
    }
    using namespace figures;
    const MatrixXd H = A.transpose()*A;
    const Trace trace = eliminate(pattern(H,states,states),true);
    const BlockOrder order(states,trace.order);
    const MatrixXd permuted = order.P * H * order.P.transpose();
    const MatrixXd U = permuted.llt().matrixU();
    check((U.transpose()*U).isApprox(permuted), "reordered factor");
    std::cout << "Reordered square root\n" << U << '\n';

    if (argc > 1) {
        Plot plot(argc,argv,300);
        panel(plot,38,"(a)   Before loop closure",before,states,states);
        panel(plot,414,"(b)   After loop closure",R.leftCols(13),states,states,"",before);
        plot.finish();
    }
}
