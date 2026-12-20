#pragma once
#include "plot.hpp"

inline void plot_trajectory(int argc, char** argv, const VectorXd& x) {
    Plot plot(argc, argv, 302);
    auto px = [&](int i) { return 65 + 122*x(i); };
    auto py = [&](int i) { return 218 - 122*x(i+1); };
    for (int t = 0; t < 2; ++t) {
        const int i = 3*t;
        plot.line(px(i),py(i),px(i+3),py(i+3),blue,2);
        plot.text(px(i)+122,242,t ? "o₂" : "o₁","middle",blue,18);
    }
    const char* labels[] = {"z₂","z₃","z₄"};
    for (int k = 0; k < 3; ++k) {
        const auto [t,j,z] = slam::bearings[k];
        const int i = 3*(t-1), l = 9+2*(j-1);
        plot.line(px(i),py(i),px(l),py(l),"#97a5b4",1.5,"4 4");
        plot.line(px(i),py(i),px(i)+190*std::cos(z),py(i)-190*std::sin(z),orange,2.4);
        plot.text(px(i)+135*std::cos(z)+(k==1 ? 17 : -17),
                  py(i)-135*std::sin(z)-7,labels[k],"middle",orange,18);
    }
    const char* names[] = {"p₁","p₂","p₃","ℓ₁","ℓ₂"};
    const int offsets[] = {0,3,6,9,11};
    for (int k = 0; k < 5; ++k) {
        const int i = offsets[k];
        plot.dot(px(i),py(i),6,ink);
        plot.text(px(i),py(i)+(k<3 ? 26 : -38),names[k],"middle",ink,18);
    }
    plot.dot(65+122*slam::z1.x(),218,5,teal);
    plot.text(187,203,"z₁","middle",teal,18);
    plot.text(380,282,"Odometry in blue     ·     Bearing observations in orange     ·     Absolute observation in green");
    plot.finish();
}
