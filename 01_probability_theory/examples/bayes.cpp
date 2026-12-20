#include "first_step.hpp"
#include "density.hpp"
#include "plot_bayes.hpp"

int main(int argc, char** argv) {
    using namespace first_step;
    // d is the unknown first displacement. Odometry gives its prior.
    auto prior = [=](double d) {
        return normal(d, u1, motion_variance);
    };
    auto likelihood = [=](double d) {
        return normal(delta_z, d, difference_variance);
    };

    // p(d, delta_z | u1) = p(delta_z | d) p(d | u1). Hold delta_z fixed while integrating over d.
    auto joint_slice = [&](double d) {
        return likelihood(d) * prior(d);
    };
    const double evidence = integrate(joint_slice, -16.0, 16.0, 32000);

    // Divide by p(delta_z | u1) so that the area under the posterior equals one.
    auto posterior = [&](double d) {
        return joint_slice(d) / evidence;
    };

    std::cout << "p(delta_z = 1.2) = " << evidence
              << "\n  d\tprior\tlikelihood\tjoint\tposterior\n";
    for (double d : {-2.0, 0.0, 1.0, 1.2, 4.0}) {
        std::cout << d << '\t' << prior(d) << '\t' << likelihood(d)
                  << '\t' << joint_slice(d) << '\t' << posterior(d) << '\n';
    }

    // Independent check: delta_z = d + noise, so its variance is the sum.
    const double predicted = normal(delta_z, u1, motion_variance + difference_variance);
    check(std::abs(evidence - predicted) < 1e-10, "marginal density");
    check(std::abs(integrate(posterior, -16, 16, 32000) - 1) < 1e-10, "normalization");

    if (argc > 1) plot_bayes(argc, argv, prior, likelihood, posterior);
}
