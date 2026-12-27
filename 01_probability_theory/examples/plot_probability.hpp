#pragma once
#include "scene.hpp"

inline void plot_trajectory(int argc, char** argv, const VectorXd& x) {
    scene(argc, argv, x, false);
}
