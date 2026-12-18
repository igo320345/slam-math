#include "figure.hpp"
#include "eliminate.hpp"
int main(int argc,char** argv) {
    Problem p;
    // Landmark-first elimination leaves two cached leaf conditionals.
    MatrixXd H=p.H(), B=H.topRightCorner(5,2);
    MatrixXd D=H.bottomRightCorner(2,2);
    MatrixXd K=D.ldlt().solve(B.transpose());
    VectorXd c=D.ldlt().solve(p.eta().tail(2));
    MatrixXd S=H.topLeftCorner(5,5)-B*K;
    VectorXd h=p.eta().head(5)-B*c;
    Trace before=eliminate(S,true);
    // A pose-only measurement changes the pose subtree but neither leaf.
    VectorXd a(5);
    a<<-1,0,0,1,0;
    S+=a*a.transpose();
    h+=3.4*a;
    Trace after=eliminate(S,true);
    check(before.order!=after.order,"expected a new ordering");
    MatrixXd P=MatrixXd::Zero(5,5);
    for(int k=0;k<5;k++) P(k,after.order[k])=1;
    MatrixXd T=P*S*P.transpose();
    VectorXd poses=P.transpose()*T.llt().solve(P*h);
    VectorXd x(7);
    x<<poses,c-K*poses;
    MatrixXd A(10,7);
    A.topRows(9)=p.A;
    A.row(9)<<a.transpose(),0,0;
    VectorXd b(10);
    b<<p.b,3.4;
    check(x.isApprox(A.householderQr().solve(b)),"cached conditional mismatch");
    std::cout<<"updated MAP "<<x.transpose()<<'\n';
    Figure f(argc,argv,495,180);
    auto title=[](const Trace& t){
        std::string s="Order ";
        for(int i:t.order) s+=std::to_string(i)+" ";
        return s;
    };
    f.matrix(12,"Old pose block",S-a*a.transpose());
    f.matrix(173,title(before),S);
    f.matrix(334,title(after),T);
    f.finish();
}
