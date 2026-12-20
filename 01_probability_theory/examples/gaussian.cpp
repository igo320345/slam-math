#include "first_step.hpp"
#include "density.hpp"
#include "plot_gaussian.hpp"

int main(int argc, char** argv) {
    using namespace first_step;
    // §1.3. In the general formula x = d and y = delta_z.
    const double mu_x = u1;
    const double mu_y = u1;
    const double y = delta_z;
    Eigen::Matrix2d Sigma;
    Sigma << motion_variance, motion_variance,
             motion_variance, motion_variance + difference_variance;

    // Conditioning in covariance form: the Schur complement gives Var(x | y).
    const double K = Sigma(0, 1) / Sigma(1, 1);
    const double conditional_mean = mu_x + K * (y - mu_y);
    const double conditional_variance = Sigma(0, 0) - K * Sigma(1, 0);
    std::cout << "Joint covariance\n" << Sigma << "\nGain K = " << K
              << "\np(d | delta_z = 1.2) = N(" << conditional_mean
              << ", " << conditional_variance << ")\n";

    // §1.4. Store the same joint PDF in information form.
    const Eigen::Vector2d mu(mu_x, mu_y);
    const Eigen::Matrix2d A = Sigma.inverse();
    const Eigen::Vector2d b = A * mu;
    std::cout << "Information matrix\n" << A
              << "\nInformation vector\n" << b << '\n';

    // Integrate out x. Both the precision and the information vector change.
    const double A_xx = A(0, 0);
    const double A_xy = A(0, 1);
    const double A_yx = A(1, 0);
    const double A_yy = A(1, 1);
    const double precision_y = A_yy - A_yx / A_xx * A_xy;
    const double information_y = b(1) - A_yx / A_xx * b(0);
    const double variance_y = 1.0 / precision_y;
    const double mean_y = information_y / precision_y;
    std::cout << "After eliminating d: precision = " << precision_y
              << ", information = " << information_y
              << "\np(delta_z | u1) = N(" << mean_y << ", " << variance_y << ")\n";

    check(std::abs(mean_y - mu(1)) < 1e-12, "marginal mean");
    check(std::abs(variance_y - Sigma(1, 1)) < 1e-12, "marginal variance");
    check(std::abs(conditional_variance - 1.0 / A_xx) < 1e-12, "conditional variance");
    check(std::abs(conditional_mean - 16.0 / 15.0) < 1e-12, "conditional mean");

    if (argc > 1) plot_gaussian(argc, argv, Sigma, mu, y, conditional_mean, conditional_variance);
}
