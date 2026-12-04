/**
 * @file particle_selector.h
 * @brief Standalone single-particle selection for the SAFA Flow module.
 *
 * This selector never reads an HBT setting or calls an HBT component.
 * AcceptedParticle contains the transverse momentum and normalized transverse
 * components, so the subsequent Q-vector accumulator can reuse the results.
 */
#ifndef SAFA_FLOW_SELECTION_PARTICLE_SELECTOR_H
#define SAFA_FLOW_SELECTION_PARTICLE_SELECTOR_H

#include "flow/config/flow_config.h"
#include "input/afterburner_reader.h"

#include <optional>

namespace flow {

enum class FlowParticleStatus {
    Accepted,
    PhotonExcluded,
    ChargeExcluded,
    OutsideCuts,
    InvalidKinematics
};

/** @brief Kinematics calculated only for an accepted particle. */
struct AcceptedParticle {
    double pt_gev;
    double longitudinal_value;
    double unit_px;
    double unit_py;
};

struct FlowParticleDecision {
    FlowParticleStatus status;
    std::optional<AcceptedParticle> accepted;
};

/**
 * @brief Evaluate a single raw SMASH particle using ONLY Flow settings.
 *
 * Photons (PDG 22) are always excluded, even with charge=all. Charge filtering
 * precedes all kinematic calculations. pT is evaluated once and reused when
 * normalizing the transverse direction. Particles with pT=0 are invalid for
 * the selected Fourier observable (their azimuth is undefined).
 *
 * Flow kinematic cuts have strict boundaries: pt_min < pT < pt_max and
 * |longitudinal_variable| < longitudinal_abs_max. Particles on the boundaries
 * are rejected normally with OutsideCuts (no error). This does not change
 * the separate entropy-bin edge convention used by Eccentricities.
 *
 * @return Decision and accepted kinematics, if any. No pair construction.
 */
[[nodiscard]] FlowParticleDecision select_flow_particle(
    const input::AfterburnerParticleRecord& particle,
    const FlowConfig& config
) noexcept;

}  // namespace flow

#endif  // SAFA_FLOW_SELECTION_PARTICLE_SELECTOR_H
