/**
 * @file flow_config.h
 * @brief Particle acceptance settings approved for anisotropic Flow.
 */
#ifndef FLOW_CONFIG_FLOW_CONFIG_H
#define FLOW_CONFIG_FLOW_CONFIG_H

namespace flow {
enum class ChargeSelection { Charged, Neutral, All };
enum class LongitudinalVariable { Rapidity, Pseudorapidity };
struct FlowConfig {
    ChargeSelection charge;
    LongitudinalVariable longitudinal_variable;
    double longitudinal_abs_max;
    double pt_min_gev;
    double pt_max_gev;
    // Harmonics n = 1, 2, 3, 4 are fixed, not a YAML option.
    // Photons (PDG=22) are always excluded by the future selector.
};
} // namespace flow
#endif
