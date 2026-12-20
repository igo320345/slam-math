#include "first_step.hpp"
#include "density.hpp"
#include "plot_probability.hpp"

int main(int argc, char** argv) {
    using namespace first_step;
    auto odometry = [=](double d) {
        return normal(d, u1, motion_variance);
    };
    auto observations = [=](double d) {
        return normal(delta_z, d, difference_variance);
    };

    // p(d | u1, delta_z) is proportional to the product of the two curves.
    auto product = [&](double d) {
        return odometry(d) * observations(d);
    };
    const double evidence = integrate(product, -20, 20, 4000);
    auto posterior = [&](double d) {
        return product(d) / evidence;
    };

    // The same calculation in information form: add precisions and
    // information vectors, then convert back to mean and variance.
    const double A = 1.0 / motion_variance + 1.0 / difference_variance;
    const double b = u1 / motion_variance + delta_z / difference_variance;
    const double mean = b / A;
    const double variance = 1.0 / A;
    std::cout << "Odometry displacement: " << u1 << " m\n"
              << "Observation difference: " << delta_z << " m\n"
              << "Posterior: N(" << mean << ", " << variance << ")\n";

    // Verify that eliminating r = l1 - x0 gives the difference likelihood.
    for (double d : {-1.0, 0.0, 1.0, 1.2, 3.0}) {
        auto joint_likelihood = [&](double r) {
            const double first = normal(z01, r, sensor_variance);
            const double second = normal(z11, r - d, sensor_variance);
            return first * second;
        };
        const double marginal = integrate(joint_likelihood, -20, 20, 4000);
        check(std::abs(marginal - observations(d)) < 1e-10, "landmark marginal");
        check(std::abs(posterior(d) - normal(d, mean, variance)) < 1e-10, "posterior");
    }

    if (argc > 1) plot_trajectory(argc, argv, Problem());
}
