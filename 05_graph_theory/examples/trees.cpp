#include "figure.hpp"
#include "eliminate.hpp"
struct Clique { Nodes frontal, separator; int parent; };
std::string names(const Nodes& s) {
    std::string result;
    for(int i:s) result+=std::to_string(i)+" ";
    return result;
}
int main(int argc,char** argv) {
    Problem p;
    MatrixXd H=p.H();
    check(eliminate(H,true).fill.empty(),"original perfect order");
    VectorXd a(7);
    a<<-1,0,0,0,1,0,0;
    H+=a*a.transpose();
    Trace t=eliminate(H,true);
    std::cout<<"Order ";
    for(int v:t.order) std::cout<<v<<" ";
    std::cout<<"\n";
    for(auto [i,j]:t.fill) std::cout<<"Fill "<<i<<" "<<j<<"\n";
    check(t.fill.size()==2,"five-cycle triangulation");
    Figure f(argc,argv,700,315);
    double x[]={45,145,250,280,130,95,300}, y[]={130,65,125,235,255,60,290};
    f.label(14,22,"Loop closure and fill (orange)");
    for(int i=0;i<7;i++) for(int j=0;j<i;j++)
        if(H(i,j)!=0) f.line(x[i],y[i],x[j],y[j]);
    for(auto [i,j]:t.fill) {
        f.line(x[i],y[i],x[j],y[j],"#e57829");
        H(i,j)=H(j,i)=1;
    }
    for(int i=0;i<7;i++) {
        f.out<<"<circle cx='"<<x[i]<<"' cy='"<<y[i]<<"' r='11' fill='#dfe7ef'/>";
        f.label(x[i]-4,y[i]+5,std::to_string(i));
    }
    // Reverse elimination. Merge when the separator equals a whole parent clique.
    std::vector<Clique> tree;
    int owner[7]={};
    for(int k=6;k>=0;k--) {
        int v=t.order[k], parent=-1;
        Nodes s=t.later[k];
        for(int i:s) for(int j:s) check(H(i,j)!=0,"not a perfect order");
        for(int j=k+1;j<7;j++) if(s.count(t.order[j])) {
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
    check(tree.size()==5,"maximal cliques");
    f.label(370,22,"Bayes tree     frontal | separator");
    for(int i=0;i<int(tree.size());i++) {
        auto [front,s,parent]=tree[i];
        int row=60+i*54;
        if(parent>=0) {
            int left=350-8*i;
            f.line(left,row,385,row);
            f.line(left,row,left,60+54*parent);
            f.line(left,60+54*parent,385,60+54*parent);
        }
        std::string text=names(front)+" | "+names(s);
        f.label(395,row+5,text);
        std::cout<<i<<" : "<<text<<" parent "<<parent<<'\n';
    }
    f.finish();
}
