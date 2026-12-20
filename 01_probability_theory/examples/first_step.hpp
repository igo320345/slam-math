#pragma once

// First motion and first two observations of the five-pose SLAM problem.
namespace first_step {
constexpr double u1 = 1.0;
constexpr double z01 = 2.0;
constexpr double z11 = 0.8;
constexpr double motion_variance = 1.0;
constexpr double sensor_variance = 1.0;
constexpr double delta_z = z01 - z11;
constexpr double difference_variance = sensor_variance + sensor_variance;
}
