#include "figure.hpp"
int main(int argc,char** argv) {
    Problem p;
    MatrixXd H=p.H(), U=H, L=MatrixXd::Zero(7,7);
    VectorXd g=p.eta();
    for(int k=0;k<7;k++) {
        check(U(k,k)>0,"positive pivot");
        L.col(k).tail(7-k)=U.col(k).tail(7-k)/std::sqrt(U(k,k));
        for(int i=k+1;i<7;i++) {
            double a=U(i,k)/U(k,k);
            U.row(i)-=a*U.row(k);
            g(i)-=a*g(k);
        }
    }
    VectorXd x=g;
    for(int i=6;i>=0;i--)
        x(i)=(g(i)-U.row(i).tail(6-i).dot(x.tail(6-i)))/U(i,i);
    check((L*L.transpose()).isApprox(H) && x.isApprox(p.solve()),"elimination");
    MatrixXd B(9,8);
    B<<p.A,p.b;
    MatrixXd G=B;
    for(int k=0;k<7;k++) {
        VectorXd v=B.col(k).tail(9-k);
        v(0)+=std::copysign(v.norm(),v(0));
        v.normalize();
        auto block=B.bottomRows(9-k);
        block-=(2*v*(v.transpose()*block)).eval();
        for(int i=k+1;i<9;i++) {
            double a=G(k,k), b=G(i,k), r=std::hypot(a,b);
            if(!r) continue;
            Eigen::RowVectorXd top=G.row(k);
            G.row(k)=(a*top+b*G.row(i))/r;
            G.row(i)=(a*G.row(i)-b*top)/r;
        }
    }
    for(const auto& M:{B,G}) {
        MatrixXd R=M.topLeftCorner(7,7);
        check((R.transpose()*R).isApprox(H) &&
              R.triangularView<Eigen::Upper>().solve(M.col(7).head(7)).isApprox(x),"QR");
    }
    std::cout<<"L\n"<<L<<"\nHouseholder [R | d]\n"<<B<<"\nGivens\n"<<G<<"\nx "<<x.transpose()<<'\n';
    Figure f(argc,argv,590,255);
    f.matrix(16,"Jacobian",p.A);
    f.matrix(210,"Cholesky L",L);
    f.matrix(400,"QR factor R",B.leftCols(7));
    f.finish();
}
