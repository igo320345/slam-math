#include "eliminate.hpp"
#include "figure.hpp"
#include <Eigen/Sparse>
int main(int argc,char** argv) {
    Problem p;
    using Sparse=Eigen::SparseMatrix<double>;
    Eigen::SparseQR<Sparse,Eigen::COLAMDOrdering<int>> qr;
    Sparse A=p.A.sparseView();
    qr.compute(A);
    check(qr.info()==Eigen::Success && qr.solve(p.b).isApprox(p.solve()),"sparse QR");
    Figure f(argc,argv,750,220);
    for(bool greedy:{false,true}) {
        Trace t=eliminate(p.H(),greedy);
        MatrixXd P=MatrixXd::Zero(7,7);
        for(int k=0;k<7;k++) P(k,t.order[k])=1;
        MatrixXd H=P*p.H()*P.transpose();
        Sparse S=H.sparseView();
        Eigen::SimplicialLLT<Sparse,Eigen::Lower,Eigen::NaturalOrdering<int>> solver;
        solver.analyzePattern(S);
        solver.factorize(S);
        check(solver.info()==Eigen::Success,"sparse LLT");
        Sparse L=solver.matrixL();
        int predicted=7;
        std::cout<<"fill edges "<<t.fill.size()<<"\nvertex -> parent\n";
        for(int k=0;k<7;k++) {
            predicted+=t.later[k].size();
            int parent=-1;
            for(int j=k+1;j<7;j++) if(t.later[k].count(t.order[j])) {
                if(parent==-1) parent=t.order[j];
                check(L.coeff(j,k)!=0,"missing edge");
            }
            std::cout<<t.order[k]<<" -> "<<parent<<'\n';
        }
        check(predicted==L.nonZeros() &&
              (P.transpose()*solver.solve(P*p.eta())).isApprox(p.solve()),"symbolic vs numeric");
        std::cout<<"nnz(L) "<<predicted<<'\n';
        int left=greedy?390:16;
        f.matrix(left,greedy?"Min-degree H":"Natural H",H);
        f.matrix(left+180,"L, nnz = "+std::to_string(predicted),MatrixXd(L),H);
    }
    f.finish();
}
