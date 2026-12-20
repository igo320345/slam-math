#include "first_step.hpp"
#include "density.hpp"
#include "plot_bayes.hpp"

int main(int argc, char** argv) {
    using namespace first_step;
    // s is the horizontal coordinate of p1. Observe y = z1x.
    auto prior = [=](double s) {
        return normal(s, prior_mean, prior_variance);
    };
    auto likelihood = [=](double s) {
        return normal(observation, s, measurement_variance);
    };

    // p(s, observation) = p(observation | s) p(s). Hold observation fixed while integrating over s.
    auto joint_slice = [&](double s) {
        return likelihood(s) * prior(s);
    };
    const double evidence = integrate(joint_slice, -16.0, 16.0, 32000);

    // Divide by p(observation) so that the area under the posterior equals one.
    auto posterior = [&](double s) {
        return joint_slice(s) / evidence;
    };

    std::cout << "p(observation = 1) = " << evidence
              << "\n  s\tprior\tlikelihood\tjoint\tposterior\n";
    for (double s : {-2.0, 0.0, 0.5, 1.0, 4.0}) {
        std::cout << s << '\t' << prior(s) << '\t' << likelihood(s)
                  << '\t' << joint_slice(s) << '\t' << posterior(s) << '\n';
    }

    // Independent check: observation = s + noise, so its variance is the sum.
    const double predicted = normal(observation, prior_mean, prior_variance + measurement_variance);
    check(std::abs(evidence - predicted) < 1e-10, "marginal density");
    check(std::abs(integrate(posterior, -16, 16, 32000) - 1) < 1e-10, "normalization");

    if (argc > 1) plot_bayes(argc, argv, prior, likelihood, posterior);
}
