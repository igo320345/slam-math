#include "figure.hpp"
int main(int argc,char** argv) {
    Problem p;
    MatrixXd H=p.H();
    VectorXd g=p.eta();
    // Eliminate both landmarks. Save their normalized conditional parameters.
    MatrixXd D=H.bottomRightCorner(2,2);
    MatrixXd B=H.topRightCorner(5,2);
    MatrixXd K=D.ldlt().solve(B.transpose());
    VectorXd c=D.ldlt().solve(g.tail(2));
    MatrixXd S=H.topLeftCorner(5,5)-B*K;
    VectorXd h=g.head(5)-B*c;
    VectorXd x=S.ldlt().solve(h);
    VectorXd joint(7);
    joint<<x,c-K*x;
    std::cout<<"landmark conditional c - Kx\n"<<c<<"\nK\n"<<K
             <<"\npose precision\n"<<S<<"\njoint MAP "<<joint.transpose()<<'\n';
    check(joint.isApprox(p.solve()),"conditional recovery");
    check(S.inverse().isApprox(H.inverse().topLeftCorner(5,5)),"marginal covariance");
    Figure f(argc,argv,640,205);
    double u[]={65,150,235,320,405,108,363}, v[]={122,122,122,122,122,52,52};
    f.label(15,22,"Factors (orange) and variables");
    for(auto [a,b,z]:p.factors) {
        double i=a<0?5:u[a], j=a<0?122:v[a];
        f.line((i+u[b])/2,(j+v[b])/2,u[b],v[b]);
        if(a>=0) f.line(i,j,u[b],v[b]);
        f.out<<"<rect x='"<<(i+u[b])/2-5<<"' y='"<<(j+v[b])/2-5
             <<"' width='10' height='10' fill='#e57829'/>";
    }
    for(int k=0;k<7;k++) {
        f.out<<"<circle cx='"<<u[k]<<"' cy='"<<v[k]<<"' r='6' fill='#183352'/>";
        f.label(u[k]-8,v[k]+(k<5?23:-10),k<5?"x"+std::to_string(k):"l"+std::to_string(k-4));
    }
    f.matrix(470,"Pose precision",S);
    f.finish();
}
