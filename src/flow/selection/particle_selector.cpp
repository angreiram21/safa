/** @file particle_selector.cpp @brief Implementation of Flow-only selection. */
#include "flow/selection/particle_selector.h"

#include "common/kinematics.h"
#include "common/kinematics_validation.h"

#include <cmath>

namespace flow {
namespace {

FlowParticleDecision reject(FlowParticleStatus status) noexcept {
    return {status, std::nullopt};
}

bool charge_allowed(int charge, ChargeSelection choice) noexcept {
    switch (choice) {
        case ChargeSelection::Charged: return charge != 0;
        case ChargeSelection::Neutral: return charge == 0;
        case ChargeSelection::All: return true;
    }
    return false;
}

}  // namespace

FlowParticleDecision select_flow_particle(
    const input::AfterburnerParticleRecord& particle,
    const FlowConfig& config
) noexcept {
    // These two checks require no floating-point kinematics.
    if (particle.pdg == 22) {
        return reject(FlowParticleStatus::PhotonExcluded);
    }
    if (!charge_allowed(particle.charge, config.charge)) {
        return reject(FlowParticleStatus::ChargeExcluded);
    }

    const common::FourVector& p = particle.momentum;
    if (!common::is_finite_four_momentum(p) || p.x0 <= 0.0) {
        return reject(FlowParticleStatus::InvalidKinematics);
    }

    // Exactly one pT evaluation per eligible particle.
    const double pt = common::transverse_momentum(p);
    if (!std::isfinite(pt) || pt == 0.0) {
        return reject(FlowParticleStatus::InvalidKinematics);
    }
    // Both pT bounds are strict. A particle on either edge is rejected.
    if (pt <= config.pt_min_gev || pt >= config.pt_max_gev) {
        return reject(FlowParticleStatus::OutsideCuts);
    }

    double longitudinal_value = 0.0;
    switch (config.longitudinal_variable) {
        case LongitudinalVariable::Rapidity:
            if (!common::is_valid_rapidity_input(p)) {
                return reject(FlowParticleStatus::InvalidKinematics);
            }
            longitudinal_value = common::rapidity(p);
            break;
        case LongitudinalVariable::Pseudorapidity:
            // pt > 0 was already checked above.
            longitudinal_value = common::pseudorapidity(p);
            break;
        default:
            return reject(FlowParticleStatus::InvalidKinematics);
    }
    if (!std::isfinite(longitudinal_value)) {
        return reject(FlowParticleStatus::InvalidKinematics);
    }
    const double magnitude = std::abs(longitudinal_value);
    // The absolute longitudinal bound is also strict.
    if (magnitude >= config.longitudinal_abs_max) {
        return reject(FlowParticleStatus::OutsideCuts);
    }

    // Reuse pT. No atan2, sin, or cos is needed to build Q_n later.
    const double unit_px = p.x1 / pt;
    const double unit_py = p.x2 / pt;
    if (!std::isfinite(unit_px) || !std::isfinite(unit_py)) {
        return reject(FlowParticleStatus::InvalidKinematics);
    }
    return {FlowParticleStatus::Accepted,
            AcceptedParticle{pt, longitudinal_value, unit_px, unit_py}};
}

}  // namespace flow
