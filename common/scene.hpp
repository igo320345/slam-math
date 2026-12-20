#pragma once
#include "panels.hpp"

// Keep the same layout for the physical trajectory and its factor graph.
inline void scene(int argc, char** argv, const VectorXd& x, bool graph) {
    Plot plot(argc,argv,328);
    auto px = [&](int i) { return 50+33*x(i); };
    auto py = [&](int i) { return 164-33*x(i+1); };
    auto square = [&](double u,double v,std::string color) {
        plot.out << "<rect x='" << u-4 << "' y='" << v-4
                 << "' width='8' height='8' fill='" << color << "'/>";
    };
    auto unary = [&](int i,double u,double v,std::string label) {
        plot.line(px(i),py(i),u,v,ink,1.3);
        square(u,v,ink);
        plot.text(u+9,v+4,label,"start",ink,14);
    };
    for (int t=1; t<slam::pose_count; ++t) {
        const int i=3*t;
        plot.line(px(i-3),py(i-3),px(i),py(i),blue,2);
        const double mid=(px(i-3)+px(i))/2;
        if (graph) square(mid,py(i),blue);
        plot.text(mid,py(i)+(t%4==1 || t%4==2 ? 19 : -10),figures::indexed("o",t),"middle",blue);
    }
    int k=2;
    // Draw the observation association, independent of the bearing residual.
    for (const auto& observation : slam::bearings) {
        const int i=3*(observation.pose-1);
        const int l=slam::poses+2*(observation.landmark-1);
        const double u=px(l), v=py(l);
        plot.line(px(i),py(i),u,v,orange,1.4);
        const double mx=(px(i)+u)/2, my=(py(i)+v)/2;
        if (graph) square(mx,my,orange);
        const int side = px(i)<px(l) ? -1 : 1;
        const int offset = px(i)==px(l) ? 5 : 11;
        // Move the central label toward the pose where the rays are farther apart.
        const double label_y = px(i)==px(l) ? 0.7*my+0.3*py(i) : my;
        plot.text(mx+side*offset,label_y+4,figures::indexed("z",k++),side<0?"end":"start",orange,14);
    }
    if (graph) {
        unary(0,16,164,"");
        plot.text(16,147,"πₚ");
        unary(0,50,216,"z₁");
    } else {
        // The absolute observation is a unary factor on the first pose.
        plot.line(px(0),py(0),px(0),py(0)+52,teal,1.5);
        plot.dot(px(0),py(0)+52,4,teal);
        plot.text(px(0)+10,py(0)+57,"z₁","start",teal);
    }
    int i=0;
    for (const auto& variable : figures::states) {
        const bool pose=i<slam::poses;
        if (graph && !pose) unary(i,px(i),py(i)<164 ? 22 : 306,"πℓ");
        if (graph) {
            plot.dot(px(i),py(i),14,ink);
            plot.dot(px(i),py(i),12.5,"#0C101B");
            plot.text(px(i),py(i)+5,variable.label);
        } else {
            if (pose) plot.dot(px(i),py(i),5,ink);
            else square(px(i),py(i),ink);
            double dy=pose ? ((i/3)%4==3 ? -15 : 25) : (py(i)<164 ? -22 : 31);
            if (pose && i%6==0 && i!=0 && i!=slam::poses-3) dy=-18;
            const int dx = pose && i%6==0 && i!=0 && i!=slam::poses-3
                         ? ((i/6)%2 ? 10 : -10) : 0;
            plot.text(px(i)+(i==0 ? -15 : dx),py(i)+dy,variable.label,"middle",ink,16);
        }
        i+=variable.size;
    }
    plot.finish();
}
