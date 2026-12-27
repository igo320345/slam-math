#include "first_step.hpp"
#include "density.hpp"
#include "plot_gaussian.hpp"

int main(int argc, char** argv) {
    using namespace first_step;
    // In §1.3 the generic variable x is s, the horizontal coordinate of p1.
    const double mu_x = prior_mean;
    const double mu_y = prior_mean;
    const double y = observation;
    Eigen::Matrix2d Sigma;
    Sigma << prior_variance, prior_variance, prior_variance, prior_variance + measurement_variance;

    // The Schur complement of Sigma_yy gives Var(s | y).
    const double K = Sigma(0, 1) / Sigma(1, 1);
    const double conditional_mean = mu_x + K * (y - mu_y);
    const double conditional_variance = Sigma(0, 0) - K * Sigma(1, 0);
    std::cout << "Joint covariance\n"
              << Sigma << "\nGain K = " << K << "\np(s | observation = 1) = N(" << conditional_mean
              << ", " << conditional_variance << ")\n";

    // §1.4. Store the same joint PDF in information form.
    const Eigen::Vector2d mu(mu_x, mu_y);
    const Eigen::Matrix2d Lambda = Sigma.inverse();
    const Eigen::Vector2d eta = Lambda * mu;
    std::cout << "Information matrix\n" << Lambda << "\nInformation vector\n" << eta << '\n';

    // Integrate out s to obtain p(y). The marginal precision differs from Lambda_yy.
    // The joint means are zero here, so the information vector stays zero.
    const double Lambda_xx = Lambda(0, 0);
    const double Lambda_xy = Lambda(0, 1);
    const double Lambda_yx = Lambda(1, 0);
    const double Lambda_yy = Lambda(1, 1);
    const double precision_y = Lambda_yy - Lambda_yx / Lambda_xx * Lambda_xy;
    const double information_y = eta(1) - Lambda_yx / Lambda_xx * eta(0);
    const double variance_y = 1.0 / precision_y;
    const double mean_y = information_y / precision_y;
    std::cout << "After eliminating s: precision = " << precision_y
              << ", information = " << information_y << "\np(observation) = N(" << mean_y << ", "
              << variance_y << ")\n";

    check(std::abs(mean_y - mu(1)) < 1e-12, "marginal mean");
    check(std::abs(variance_y - Sigma(1, 1)) < 1e-12, "marginal variance");
    check(std::abs(conditional_variance - 1.0 / Lambda_xx) < 1e-12, "conditional variance");
    check(std::abs(conditional_mean - 0.5) < 1e-12, "conditional mean");

    if (argc > 1) {
        plot_gaussian(argc, argv, Sigma, mu, y, conditional_mean, conditional_variance);
    }
}
