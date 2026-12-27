#pragma once
#include "problem.hpp"

// Horizontal component of the absolute measurement z1, before other factors.
namespace first_step {
inline const double prior_mean = slam::pose_prior.x();
inline const double prior_variance = std::pow(slam::pose_sigma.x(), 2);
inline const double observation = slam::z1.x();
inline const double measurement_variance = std::pow(slam::pose_sigma.x(), 2);
} // namespace first_step
