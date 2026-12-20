#pragma once
#include <Eigen/Dense>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <vector>

using Eigen::MatrixXd;
using Eigen::VectorXd;
using Eigen::Vector2d;
using Eigen::Vector3d;

inline void check(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

// SLAM Handbook, Chapter 1, Figs. 1.1–1.3. Numerical values are illustrative.
// The planar pose chart is (px, py, theta). Bearings are in the world frame.
namespace slam {
constexpr int poses = 9, variables = 13, rows = 19;
inline const double pi = std::acos(-1.0);
inline double wrap(double angle) { return std::remainder(angle, 2*pi); }

inline VectorXd initial_state() {
    VectorXd x(variables);
    x << 0,0,0,  2,0,0,  4,0,0,  1,1,  5,1;
    return x;
}

inline const Vector3d pose_prior(0,0,0), z1(1,0,0);
inline const Vector3d pose_sigma(1,1,0.2), odometry_sigma(0.5,0.5,0.1);
inline const Vector3d odometry[] = {{2,0,0}, {2,0,0}};
inline const Vector2d landmark_prior[] = {{1,1}, {5,1}};
constexpr double landmark_sigma = 1.0, bearing_sigma = 0.1;

struct Bearing { int pose, landmark; double z; };
inline const Bearing bearings[] = {
    {1,1,pi/4 + 0.10}, {2,1,3*pi/4 - 0.10}, {3,2,pi/4 + 0.05}
};

inline double bearing(const Vector2d& displacement) {
    check(displacement.squaredNorm() > 0, "bearing undefined at zero range");
    return std::atan2(displacement.y(), displacement.x());
}

inline Vector2d bearing_gradient(const Vector2d& displacement) {
    const double r2 = displacement.squaredNorm();
    check(r2 > 0, "bearing derivative undefined at zero range");
    return Vector2d(-displacement.y(), displacement.x()) / r2;
}

struct LinearSystem { MatrixXd A; VectorXd b; };

// One row per scalar component. Whiten both the Jacobian and innovation.
inline LinearSystem linearize(const VectorXd& x) {
    MatrixXd A = MatrixXd::Zero(rows, variables);
    VectorXd b(rows);

    // Prior on p1 and the independent absolute pose measurement z1.
    for (int j = 0; j < 3; ++j) {
        A(j,j) = A(13+j,j) = 1 / pose_sigma(j);
        b(j) = (pose_prior(j) - x(j)) / pose_sigma(j);
        b(13+j) = (z1(j) - x(j)) / pose_sigma(j);
    }

    // Eq. (1.16): measured odometry o_t has prediction p_(t+1) - p_t.
    for (int t = 0; t < 2; ++t) {
        for (int j = 0; j < 3; ++j) {
            const int col = 3*t+j, row = 3+col;
            const double prediction = x(col+3) - x(col);
            A(row,col) = -1 / odometry_sigma(j);
            A(row,col+3) = 1 / odometry_sigma(j);
            b(row) = (odometry[t](j) - prediction) / odometry_sigma(j);
        }
    }

    // Two independent landmark priors. The second landmark has only one ray.
    for (int k = 0; k < 2; ++k) {
        const int col = poses + 2*k;
        A.block<2,2>(col,col) = Eigen::Matrix2d::Identity() / landmark_sigma;
        b.segment<2>(col) = (landmark_prior[k] - x.segment<2>(col)) / landmark_sigma;
    }

    // Eq. (1.13): the heading column stays zero for a world-frame bearing.
    for (int k = 0; k < 3; ++k) {
        const auto [t,j,z] = bearings[k];
        const int p = 3*(t-1), l = poses + 2*(j-1), row = 16+k;
        const Vector2d displacement = x.segment<2>(l) - x.segment<2>(p);
        const Vector2d gradient = bearing_gradient(displacement);
        A.block<1,2>(row,p) = -gradient.transpose() / bearing_sigma;
        A.block<1,2>(row,l) =  gradient.transpose() / bearing_sigma;
        b(row) = wrap(z - bearing(displacement)) / bearing_sigma;
    }
    return {A,b};
}
}

// All linear algebra experiments start at the same linearization point.
struct Problem {
    MatrixXd A;
    VectorXd b;
    Problem() {
        auto system = slam::linearize(slam::initial_state());
        A = std::move(system.A);
        b = std::move(system.b);
    }
    MatrixXd H() const { return A.transpose()*A; }
    VectorXd eta() const { return A.transpose()*b; }
    VectorXd solve() const { return A.householderQr().solve(b); }
};
