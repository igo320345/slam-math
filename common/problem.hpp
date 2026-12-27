#pragma once
#include <Eigen/Dense>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <vector>

using Eigen::MatrixXd;
using Eigen::Vector2d;
using Eigen::Vector3d;
using Eigen::VectorXd;

inline void check(bool ok, const char* message) {
    if (!ok) {
        throw std::runtime_error(message);
    }
}

// The graph extends Figures 1.1–1.3 of the SLAM Handbook with illustrative measurements.
// Poses use (px, py, theta) and bearings are measured in the world frame.
namespace slam {
constexpr int pose_count = 11, landmark_count = 5;
constexpr int poses = 3 * pose_count, landmarks = 2 * landmark_count;
constexpr int variables = poses + landmarks;
// Zero-based block offsets in x = (landmarks, poses).
constexpr int landmark_offset(int j) {
    return 2 * j;
}
constexpr int pose_offset(int t) {
    return landmarks + 3 * t;
}
constexpr int bearing_count = 3 * landmark_count;
constexpr int rows = variables + 3 + bearing_count;
inline const double pi = std::acos(-1.0);
inline double wrap(double angle) {
    return std::remainder(angle, 2 * pi);
}

inline const Vector3d pose_prior(0, 0, 0), z1(1, 0, 0);
inline const Vector3d pose_sigma(1, 1, 0.2), odometry_sigma(0.5, 0.5, 0.1);
inline const std::vector<Vector3d> odometry(pose_count - 1, Vector3d(2, 0, 0));
inline const Vector2d landmark_prior[landmark_count] = {
    {2, 2.5}, {6, -3}, {10, 3}, {14, -2.5}, {18, 2.5}};
constexpr double landmark_sigma = 1.0, bearing_sigma = 0.1;

inline VectorXd initial_state() {
    VectorXd x(variables);
    x.segment<3>(pose_offset(0)) = pose_prior;
    for (int t = 1; t < pose_count; ++t) {
        x.segment<3>(pose_offset(t)) = x.segment<3>(pose_offset(t - 1)) + odometry[t - 1];
    }
    for (int j = 0; j < landmark_count; ++j) {
        x.segment<2>(landmark_offset(j)) = landmark_prior[j];
    }
    return x;
}

// Pose and landmark indices follow the one-based labels in the figures.
struct Bearing {
    int pose, landmark;
    double z; // world-frame bearing in radians
};
inline const Bearing bearings[bearing_count] = {
    {1, 1, 0.96},  {2, 1, 1.52},  {3, 1, 2.29},  // landmark 1
    {3, 2, -1.03}, {4, 2, -1.49}, {5, 2, -2.12}, // landmark 2
    {5, 3, 1.04},  {6, 3, 1.53},  {7, 3, 2.21},  // landmark 3
    {7, 4, -0.94}, {8, 4, -1.51}, {9, 4, -2.29}, // landmark 4
    {9, 5, 0.93},  {10, 5, 1.49}, {11, 5, 2.20}, // landmark 5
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

struct LinearSystem {
    MatrixXd A;
    VectorXd b;
};

// Each scalar residual contributes one row to A and b. For diagonal covariances,
// whitening divides the prediction Jacobian and the prediction error by the same sigma.
inline LinearSystem linearize(const VectorXd& x) {
    MatrixXd A = MatrixXd::Zero(rows, variables);
    VectorXd b(rows);

    // The prior on p1 and the likelihood of z1 contribute separate rows.
    // Both use pose_sigma here because we chose equal standard deviations.
    for (int j = 0; j < 3; ++j) {
        const int col = pose_offset(0) + j;
        A(col, col) = A(variables + j, col) = 1 / pose_sigma(j);
        b(col) = (pose_prior(j) - x(col)) / pose_sigma(j);
        b(variables + j) = (z1(j) - x(col)) / pose_sigma(j);
    }

    // Eq. (1.16): measured odometry o_t has prediction p_(t+1) - p_t.
    for (int t = 0; t < pose_count - 1; ++t) {
        for (int j = 0; j < 3; ++j) {
            const int col = pose_offset(t) + j, row = 3 + col;
            const double prediction = x(col + 3) - x(col);
            A(row, col) = -1 / odometry_sigma(j);
            A(row, col + 3) = 1 / odometry_sigma(j);
            b(row) = (odometry[t](j) - prediction) / odometry_sigma(j);
        }
    }

    // Independent landmark priors.
    for (int k = 0; k < landmark_count; ++k) {
        const int col = landmark_offset(k);
        A.block<2, 2>(col, col) = Eigen::Matrix2d::Identity() / landmark_sigma;
        b.segment<2>(col) = (landmark_prior[k] - x.segment<2>(col)) / landmark_sigma;
    }

    // Eq. (1.13): the heading column stays zero for a world-frame bearing.
    for (int k = 0; k < bearing_count; ++k) {
        const auto [t, j, z] = bearings[k];
        const int p = pose_offset(t - 1), l = landmark_offset(j - 1), row = variables + 3 + k;
        const Vector2d displacement = x.segment<2>(l) - x.segment<2>(p);
        const Vector2d gradient = bearing_gradient(displacement);
        A.block<1, 2>(row, p) = -gradient.transpose() / bearing_sigma;
        A.block<1, 2>(row, l) = gradient.transpose() / bearing_sigma;
        b(row) = wrap(z - bearing(displacement)) / bearing_sigma;
    }
    return {A, b};
}
} // namespace slam

// All linear algebra experiments start at the same linearization point.
struct Problem {
    MatrixXd A;
    VectorXd b;
    Problem() {
        auto system = slam::linearize(slam::initial_state());
        A = std::move(system.A);
        b = std::move(system.b);
    }
    MatrixXd Lambda() const { return A.transpose() * A; }
    VectorXd eta() const { return A.transpose() * b; }
    VectorXd solve() const { return A.householderQr().solve(b); }
};
