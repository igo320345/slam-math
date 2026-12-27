#pragma once
#include "problem.hpp"

// Scalar Gaussian PDF N(x; mu, variance). The third argument is sigma squared.
inline double normal(double x, double mu, double variance) {
    const double pi = std::acos(-1.0);
    const double scale = 1.0 / std::sqrt(2.0 * pi * variance);
    const double error = x - mu;
    return scale * std::exp(-error * error / (2.0 * variance));
}

// Midpoint approximation of the integral of a scalar function.
template <class Function> double integrate(Function f, double lower, double upper, int bins) {
    const double dx = (upper - lower) / bins;
    double area = 0.0;
    for (int i = 0; i < bins; ++i) {
        const double x = lower + (i + 0.5) * dx;
        area += f(x) * dx;
    }
    return area;
}
