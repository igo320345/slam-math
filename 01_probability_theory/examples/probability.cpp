#include "plot_probability.hpp"

int main(int argc, char** argv) {
    const VectorXd x = slam::initial_state();
    double cost = 0;
    // At the prior means, both pose and landmark prior residuals are zero.
    const Vector3d absolute =
        (slam::z1 - x.segment<3>(slam::pose_offset(0))).cwiseQuotient(slam::pose_sigma);
    cost += absolute.squaredNorm() / 2;

    for (int t = 0; t < slam::pose_count - 1; ++t) {
        const Vector3d prediction =
            x.segment<3>(slam::pose_offset(t + 1)) - x.segment<3>(slam::pose_offset(t));
        const Vector3d error = slam::odometry[t] - prediction;
        std::cout << "o" << t + 1 << " prediction error: " << error.transpose() << '\n';
        cost += error.cwiseQuotient(slam::odometry_sigma).squaredNorm() / 2;
    }

    for (int k = 0; k < slam::bearing_count; ++k) {
        const auto [t, j, z] = slam::bearings[k];
        const Vector2d p = x.segment<2>(slam::pose_offset(t - 1));
        const Vector2d landmark = x.segment<2>(slam::landmark_offset(j - 1));
        const double h = slam::bearing(landmark - p);
        const double error = slam::wrap(z - h);
        std::cout << "z" << k + 2 << ": prediction " << h << ", prediction error " << error << '\n';
        cost += 0.5 * std::pow(error / slam::bearing_sigma, 2);
    }
    std::cout << "Negative log minus constant: " << cost << '\n';
    check(std::abs(cost - slam::linearize(x).b.squaredNorm() / 2) < 1e-12, "whitening");
    if (argc > 1) {
        plot_trajectory(argc, argv, x);
    }
}
