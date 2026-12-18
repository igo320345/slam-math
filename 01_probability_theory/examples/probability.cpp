#include "figure.hpp"
int main(int argc,char** argv) {
    Problem p;
    MatrixXd H=p.H(), S=H.inverse();
    VectorXd mu=S*p.eta();
    std::cout<<"Information\n"<<H<<"\nCovariance\n"<<S<<"\nMAP "<<mu.transpose()<<'\n';
    check(mu.isApprox(p.solve()),"MAP mismatch");
    double cross=S(0,2)-S(0,1)*S(1,2)/S(1,1);
    check(std::abs(cross)<1e-12 && S(0,2)>0.1,"conditional independence");
    double observed=mu(1)+1;
    double mean=mu(2)+S(2,1)/S(1,1)*(observed-mu(1));
    double var=S(2,2)-S(2,1)*S(1,2)/S(1,1);
    std::cout<<"x2 marginal "<<mu(2)<<" variance "<<S(2,2)
             <<"\nx2 given x1 = "<<observed<<" mean "<<mean<<" variance "<<var<<'\n';
    check(std::abs(var-1)<1e-10,"conditional variance");
    Figure f(argc,argv,380,215);
    f.matrix(16,"Covariance",S);
    f.matrix(206,"Information",H);
    f.finish();
}
