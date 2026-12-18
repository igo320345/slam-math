#include "figure.hpp"
#include "eliminate.hpp"
int main(int argc,char** argv) {
    Problem p;
    MatrixXd A(10,7);
    A.topRows(9)=p.A;
    A.row(9)<<-1,0,0,0,1,0,0;
    VectorXd b(10);
    b<<p.b,4.2;
    MatrixXd R=MatrixXd::Zero(7,8);
    Figure f(argc,argv,570,225);
    for(int i=0;i<10;i++) {
        Eigen::RowVectorXd row(8);
        row<<A.row(i),b(i);
        int rotations=0;
        for(int k=0;k<7;k++) {
            double a=R(k,k), d=row(k);
            if(d==0) continue;
            double norm=std::hypot(a,d);
            Eigen::RowVectorXd old=R.row(k);
            R.row(k)=(a*old+d*row)/norm;
            row=(a*row-d*old)/norm;
            rotations++;
        }
        std::cout<<"row "<<i<<" rotations "<<rotations<<'\n';
        if(i<8) continue;
        VectorXd x=R.leftCols(7).triangularView<Eigen::Upper>().solve(R.col(7));
        check(x.isApprox(A.topRows(i+1).householderQr().solve(b.head(i+1))),"batch QR");
        std::cout<<"estimate "<<x.transpose()<<'\n';
        f.matrix(i==8?14:200,i==8?"Before":"After loop",R.leftCols(7));
    }
    MatrixXd H=A.transpose()*A;
    Trace t=eliminate(H,true);
    MatrixXd P=MatrixXd::Zero(7,7);
    for(int k=0;k<7;k++) P(k,t.order[k])=1;
    MatrixXd permuted=P*H*P.transpose();
    MatrixXd U=permuted.llt().matrixU();
    f.matrix(388,"Reordered",U);
    f.finish();
}
