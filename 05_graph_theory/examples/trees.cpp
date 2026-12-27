#include "plot.hpp"
#include "eliminate.hpp"
const char* labels[] = {"ℓ₁","ℓ₂","p₁","p₂","p₃"};
struct Clique { Nodes frontal, separator; int parent; };
std::string names(const Nodes& s) {
    std::string result;
    for(int i:s) result+=std::string(labels[i])+" ";
    return result;
}
int main(int argc,char** argv) {
    // Focus on the first two odometry links and three selected observations.
    MatrixXd H=MatrixXd::Identity(5,5);
    H(2,3)=H(3,2)=H(3,4)=H(4,3)=1;
    for (int k : {0,1,3}) {
        const auto& obs=slam::bearings[k];
        int i=2+obs.pose-1, j=obs.landmark-1;
        H(i,j)=H(j,i)=1;
    }
    check(eliminate_minimum_degree(H).fill.empty(),"original perfect order");
    H(2,1)=H(1,2)=1; // Additional bearing from p1 to landmark 2.
    Trace t=eliminate_minimum_degree(H);
    std::cout<<"Order ";
    for(int v:t.order) std::cout<<v<<" ";
    std::cout<<"\n";
    for(auto [i,j]:t.fill) std::cout<<"Fill "<<i<<" "<<j<<"\n";
    check(t.fill.size()==1,"four-cycle triangulation");
    Plot f(argc,argv,300);
    double x[]={190,90,90,290,290}, y[]={75,253,146,146,253};
    f.text(190,29,"(a)   Graph after elimination","middle",ink,18);
    for(int i=0;i<5;i++) for(int j=0;j<i;j++)
        if(H(i,j)!=0) f.line(x[i],y[i],x[j],y[j],blue,2);
    for(auto [i,j]:t.fill) {
        f.line(x[i],y[i],x[j],y[j],orange,2,"6 4");
        H(i,j)=H(j,i)=1;
    }
    for(int i=0;i<5;i++) {
        f.dot(x[i],y[i],18,blue);
        f.dot(x[i],y[i],16,"#000000");
        f.text(x[i],y[i]+5,labels[i],"middle",ink,17);
    }
    // Reverse elimination. Merge when the separator equals a whole parent clique.
    std::vector<Clique> tree;
    int owner[5]={};
    for(int k=4;k>=0;k--) {
        int v=t.order[k], parent=-1;
        Nodes s=t.later[k];
        for(int i:s) for(int j:s) check(H(i,j)!=0,"not a perfect order");
        for(int j=k+1;j<5;j++) if(s.count(t.order[j])) {
            parent=owner[t.order[j]];
            break;
        }
        if(parent>=0) {
            Nodes full=tree[parent].frontal;
            full.insert(tree[parent].separator.begin(),tree[parent].separator.end());
            check(std::includes(full.begin(),full.end(),s.begin(),s.end()),"separator");
            if(full==s) {
                tree[parent].frontal.insert(v);
                owner[v]=parent;
                continue;
            }
        }
        owner[v]=int(tree.size());
        tree.push_back({{v},s,parent});
    }
    check(tree.size()==3,"maximal cliques");
    f.text(565,29,"(b)   Bayes tree","middle",ink,18);
    // This graph has a root and two leaf cliques.
    const int cx[] = {565,475,655}, cy[] = {88,214,214};
    for (int i=1;i<3;++i) {
        check(tree[i].parent==0,"leaf separator");
        f.line(cx[0],cy[0]+28,cx[i],cy[i]-28,blue,2);
    }
    for (int i=0;i<3;++i) {
        const auto& clique=tree[i];
        const auto front=names(clique.frontal), sep=names(clique.separator);
        f.out<<"<rect x='"<<cx[i]-76<<"' y='"<<cy[i]-28
             <<"' width='152' height='56' fill='#222222'/>";
        f.text(cx[i],cy[i]+5,front+(sep.empty() ? "" : " | "+sep),"middle",ink,18);
        std::cout<<front<<" | "<<sep<<" parent "<<clique.parent<<'\n';
    }
    f.finish();
}
