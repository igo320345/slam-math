#include "plot.hpp"
#include <array>
using Pose=Eigen::Vector3d;
using Path=std::array<Pose,5>;
struct Edge { int i,j; Pose z; };
const double pi=std::acos(-1.);
const std::vector<Edge> edges{
    {0,1,{1.1,0,1.50}}, {1,2,{1,0,1.48}}, {2,3,{1,0,1.51}},
    {3,4,{1,0,1.55}}, {0,4,{0,0,0}}
};
Eigen::Matrix2d rotation(double a) {
    return Eigen::Rotation2Dd(a).toRotationMatrix();
}
// Right multiplication by Exp(d), with translation in the body frame.
Pose update(Pose x,Pose d) {
    double a=d.z();
    double s=std::abs(a)<1e-7 ? 1-a*a/6 : std::sin(a)/a;
    double c=std::abs(a)<1e-7 ? a/2 : (1-std::cos(a))/a;
    Eigen::Matrix2d V;
    V<<s,-c,c,s;
    x.head<2>()+=rotation(x.z())*V*d.head<2>();
    x.z()+=a;
    return x;
}
Pose residual(const Path& x,const Edge& e) {
    Pose r;
    r.head<2>()=rotation(-x[e.i].z())*(x[e.j]-x[e.i]).head<2>();
    r.z()=x[e.j].z()-x[e.i].z();
    r-=e.z;
    r.z()=std::remainder(r.z(),2*pi);
    return r;
}
double cost(const Path& x) {
    double total=0;
    for(auto& e:edges) total+=residual(x,e).squaredNorm();
    return total/2;
}
Path retract(Path x,const VectorXd& d) {
    for(int i=1;i<5;i++) x[i]=update(x[i],d.segment<3>(3*i-3));
    return x;
}
Path optimize(Path base,double lambda,double threshold) {
    VectorXd delta=VectorXd::Zero(12), r(15);
    MatrixXd J=MatrixXd::Zero(15,12);
    std::array<bool,5> dirty{true,true,true,true,true};
    for(int step=0;step<40;step++) {
        int count=0;
        for(int k=0;k<5;k++) {
            auto& e=edges[k];
            if(!dirty[e.i] && !dirty[e.j]) continue;
            count++;
            r.segment<3>(3*k)=residual(base,e);
            for(int i:{e.i,e.j}) if(i) for(int j=0;j<3;j++) {
                Path plus=base,minus=base;
                Pose h=1e-6*Pose::Unit(j);
                plus[i]=update(base[i],h);
                minus[i]=update(base[i],-h);
                J.block<3,1>(3*k,3*i-3+j)=(residual(plus,e)-residual(minus,e))/2e-6;
            }
        }
        dirty.fill(false);
        MatrixXd H=J.transpose()*J;
        H.diagonal().array()+=lambda;
        VectorXd d=H.ldlt().solve(-J.transpose()*(r+J*delta));
        Path trial=retract(base,delta+d);
        double old=cost(retract(base,delta));
        std::cout<<"cost "<<old<<" refreshed factors "<<count<<'\n';
        if(d.norm()<1e-9) break;
        if(lambda>0 && cost(trial)>=old) { lambda*=10; continue; }
        lambda*=0.3;
        delta+=d;
        for(int i=1;i<5;i++) {
            auto part=delta.segment<3>(3*i-3);
            if(part.norm()>threshold) {
                base[i]=trial[i];
                part.setZero();
                dirty[i]=true;
            }
        }
    }
    return retract(base,delta);
}
int main(int argc,char** argv) {
    Path initial;
    initial[0].setZero();
    for(int i=0;i<4;i++) {
        initial[i+1]=initial[i];
        initial[i+1].head<2>()+=rotation(initial[i].z())*edges[i].z.head<2>();
        initial[i+1].z()+=edges[i].z.z();
    }
    std::cout<<"Gauss-Newton\n";
    Path gn=optimize(initial,0,0);
    std::cout<<"Levenberg-Marquardt\n";
    Path lm=optimize(initial,0.1,0);
    std::cout<<"Selective relinearization\n";
    Path selective=optimize(initial,0,0.01);
    check(cost(gn)<cost(initial) && std::abs(cost(gn)-cost(lm))<1e-8,"GN vs LM");
    check(cost(selective)<cost(initial),"selective update");
    Plot f(argc,argv,346);
    auto draw=[&](const Path& path,int x,const char* title,const char* color) {
        f.text(x+110,29,title,"middle",color,19);
        auto px=[&](int i){return x+190*path[i].x();};
        auto py=[&](int i){return 290-190*path[i].y();};
        for(int i=1;i<5;i++) f.line(px(i-1),py(i-1),px(i),py(i),color,2.4);
        f.line(px(4),py(4),px(0),py(0),teal,2,"3 3");
        for(int i=0;i<5;i++) f.dot(px(i),py(i),4,color);
        f.dot(px(0),py(0),3,teal);
    };
    draw(initial,78,"(a)   Odometry",orange);
    draw(lm,458,"(b)   Optimized trajectory",blue);
    f.finish();
}
