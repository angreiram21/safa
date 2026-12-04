/**
 * @file pair_kinematics.cpp
 * @brief Reusable pair kinematics and Lorentz-invariant k* gate.
 */

#include "hbt/pair/pair_kinematics.h"

#include <cmath>

namespace hbt {

common::FourVector total_pair_four_momentum(
    const Particle& a,
    const Particle& b
) noexcept {
    return {
        a.momentum.x0 + b.momentum.x0,
        a.momentum.x1 + b.momentum.x1,
        a.momentum.x2 + b.momentum.x2,
        a.momentum.x3 + b.momentum.x3
    };
}

KstarCutDecision evaluate_kstar_upper_cut(
    const Particle& a,
    const Particle& b,
    const common::FourVector& p,
    double maximum_gev
) noexcept {
    // Minkowski metric (+,-,-,-); k*^2 = lambda(s,m_a^2,m_b^2)/(4s).
    const double s = std::fma(
        p.x0, p.x0,
        -p.x1 * p.x1 - p.x2 * p.x2 - p.x3 * p.x3
    );
    const double mass_sum = a.invariant_mass_gev + b.invariant_mass_gev;
    const double mass_diff = a.invariant_mass_gev - b.invariant_mass_gev;
    const double a_factor = s - mass_sum * mass_sum;
    const double b_factor = s - mass_diff * mass_diff;

    if (!std::isfinite(s) || !(s > 0.0) ||
        !std::isfinite(a_factor) || !std::isfinite(b_factor) ||
        a_factor < 0.0 || b_factor < 0.0) {
        return KstarCutDecision::InvalidInvariant;
    }

    // Compare k*^2 to the configured square. This avoids boosts and sqrt.
    const double kstar_squared = (a_factor / (4.0 * s)) * b_factor;
    if (!std::isfinite(kstar_squared) || kstar_squared < 0.0) {
        return KstarCutDecision::InvalidInvariant;
    }
    return kstar_squared < maximum_gev * maximum_gev
        ? KstarCutDecision::Accept
        : KstarCutDecision::RejectAboveMaximum;
}

PairKinematics calculate_pair_kinematics(
    const Particle& a,
    const Particle& b,
    const common::FourVector& pair_four_momentum
) noexcept {
    const double kx_gev = 0.5 * pair_four_momentum.x1;
    const double ky_gev = 0.5 * pair_four_momentum.x2;
    const double kt_gev = std::hypot(kx_gev, ky_gev);
    const double average_mass_gev = 0.5 * (
        a.invariant_mass_gev + b.invariant_mass_gev
    );
    const double mt_gev = std::hypot(average_mass_gev, kt_gev);
    return {pair_four_momentum, kx_gev, ky_gev, kt_gev, mt_gev};
}

PairKinematics calculate_pair_kinematics(
    const Particle& a,
    const Particle& b
) noexcept {
    return calculate_pair_kinematics(a, b, total_pair_four_momentum(a, b));
}

}  // namespace hbt
