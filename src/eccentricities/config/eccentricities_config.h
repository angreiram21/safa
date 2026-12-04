/** @file eccentricities_config.h @brief Initial entropy and eccentricity settings. */
#ifndef ECCENTRICITIES_CONFIG_ECCENTRICITIES_CONFIG_H
#define ECCENTRICITIES_CONFIG_ECCENTRICITIES_CONFIG_H
namespace eccentricities {
struct EccentricitiesConfig {
    double eta_abs_max;
    double entropy_s_min;
    double entropy_s_max;
    double entropy_bin_width;
};
} // namespace eccentricities
#endif
