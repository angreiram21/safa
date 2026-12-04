#include "flow/selection/particle_selector.h"
#include "common/kinematics.h"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>

namespace {

bool almost_equal(double a, double b) {
    return std::abs(a - b) < 1.0e-12;
}

input::AfterburnerParticleRecord particle(
    int pdg, int charge, double energy, double px, double py, double pz
) {
    input::AfterburnerParticleRecord out{};
    out.pdg = pdg;
    out.charge = charge;
    out.momentum = {energy, px, py, pz};
    return out;
}

bool status_is(const flow::FlowParticleDecision& result,
               flow::FlowParticleStatus expected) {
    return result.status == expected &&
           result.accepted.has_value() == (expected == flow::FlowParticleStatus::Accepted);
}

}  // namespace

int main() {
    bool ok = true;
    const flow::FlowConfig charged{
        flow::ChargeSelection::Charged,
        flow::LongitudinalVariable::Pseudorapidity,
        0.8, 0.2, 3.0
    };
    const flow::FlowConfig neutral{
        flow::ChargeSelection::Neutral,
        flow::LongitudinalVariable::Pseudorapidity,
        0.8, 0.2, 3.0
    };
    const flow::FlowConfig all{
        flow::ChargeSelection::All,
        flow::LongitudinalVariable::Pseudorapidity,
        0.8, 0.2, 3.0
    };

    const auto pion = particle(211, +1, 1.0, 0.3, 0.4, 0.0);
    const auto neutron = particle(2112, 0, 1.1, 0.3, 0.4, 0.0);
    const auto photon = particle(22, 0, 1.0, 0.3, 0.4, 0.0);
    const auto accepted = flow::select_flow_particle(pion, charged);
    ok &= status_is(accepted, flow::FlowParticleStatus::Accepted);
    if (accepted.accepted) {
        ok &= almost_equal(accepted.accepted->pt_gev, 0.5);
        ok &= almost_equal(accepted.accepted->longitudinal_value, 0.0);
        ok &= almost_equal(accepted.accepted->unit_px, 0.6);
        ok &= almost_equal(accepted.accepted->unit_py, 0.8);
    }
    ok &= status_is(flow::select_flow_particle(pion, neutral),
                    flow::FlowParticleStatus::ChargeExcluded);
    ok &= status_is(flow::select_flow_particle(neutron, charged),
                    flow::FlowParticleStatus::ChargeExcluded);
    ok &= status_is(flow::select_flow_particle(neutron, neutral),
                    flow::FlowParticleStatus::Accepted);
    ok &= status_is(flow::select_flow_particle(neutron, all),
                    flow::FlowParticleStatus::Accepted);
    for (const auto& cfg : {charged, neutral, all}) {
        ok &= status_is(flow::select_flow_particle(photon, cfg),
                        flow::FlowParticleStatus::PhotonExcluded);
    }

    // Photons are rejected without attempting to use invalid momentum data.
    auto broken_photon = photon;
    broken_photon.momentum.x1 = std::numeric_limits<double>::quiet_NaN();
    ok &= status_is(flow::select_flow_particle(broken_photon, all),
                    flow::FlowParticleStatus::PhotonExcluded);

    ok &= status_is(flow::select_flow_particle(particle(211, 1, 2.0, 0.1, 0.0, 0.0), charged),
                    flow::FlowParticleStatus::OutsideCuts);
    ok &= status_is(flow::select_flow_particle(particle(211, 1, 4.0, 3.1, 0.0, 0.0), charged),
                    flow::FlowParticleStatus::OutsideCuts);
    ok &= status_is(flow::select_flow_particle(particle(211, 1, 2.0, 0.0, 0.0, 0.0), all),
                    flow::FlowParticleStatus::InvalidKinematics);
    ok &= status_is(flow::select_flow_particle(particle(211, 1, 1.0, 0.3, 0.4, 1.0), all),
                    flow::FlowParticleStatus::OutsideCuts);

    auto nan_momentum = pion;
    nan_momentum.momentum.x3 = std::numeric_limits<double>::infinity();
    ok &= status_is(flow::select_flow_particle(nan_momentum, all),
                    flow::FlowParticleStatus::InvalidKinematics);
    ok &= status_is(flow::select_flow_particle(particle(211, 1, -1.0, 0.3, 0.4, 0.0), all),
                    flow::FlowParticleStatus::InvalidKinematics);

    auto rapidity = charged;
    rapidity.longitudinal_variable = flow::LongitudinalVariable::Rapidity;
    ok &= status_is(flow::select_flow_particle(particle(211, 1, 2.0, 0.3, 0.4, 0.4), rapidity),
                    flow::FlowParticleStatus::Accepted);
    ok &= status_is(flow::select_flow_particle(particle(211, 1, 1.0, 0.3, 0.4, 1.0), rapidity),
                    flow::FlowParticleStatus::InvalidKinematics);
    ok &= status_is(flow::select_flow_particle(particle(211, 1, 0.0, 0.3, 0.4, 0.0), rapidity),
                    flow::FlowParticleStatus::InvalidKinematics);

    // Exact pT boundaries are rejected normally, never accepted.
    ok &= status_is(flow::select_flow_particle(particle(211, 1, 2.0, 0.2, 0.0, 0.0), all),
                    flow::FlowParticleStatus::OutsideCuts);
    ok &= status_is(flow::select_flow_particle(particle(211, 1, 4.0, 3.0, 0.0, 0.0), all),
                    flow::FlowParticleStatus::OutsideCuts);

    // Positive and negative rapidity cut edges are both excluded.
    const auto longitudinal_edge_particle =
        particle(211, 1, 2.0, 0.3, 0.4, 0.4);
    rapidity.longitudinal_abs_max =
        common::rapidity(longitudinal_edge_particle.momentum);
    ok &= status_is(flow::select_flow_particle(longitudinal_edge_particle, rapidity),
                    flow::FlowParticleStatus::OutsideCuts);
    auto negative_rapidity_edge_particle = longitudinal_edge_particle;
    negative_rapidity_edge_particle.momentum.x3 *= -1.0;
    ok &= status_is(flow::select_flow_particle(negative_rapidity_edge_particle, rapidity),
                    flow::FlowParticleStatus::OutsideCuts);

    // Pseudorapidity uses the same strict boundary rule, in both directions.
    auto pseudorapidity = charged;
    pseudorapidity.longitudinal_abs_max =
        common::pseudorapidity(longitudinal_edge_particle.momentum);
    ok &= status_is(flow::select_flow_particle(longitudinal_edge_particle, pseudorapidity),
                    flow::FlowParticleStatus::OutsideCuts);
    ok &= status_is(flow::select_flow_particle(negative_rapidity_edge_particle, pseudorapidity),
                    flow::FlowParticleStatus::OutsideCuts);

    // Values strictly inside the same bounds remain accepted.
    auto just_below_rapidity_edge = longitudinal_edge_particle;
    just_below_rapidity_edge.momentum.x3 *= 0.5;
    ok &= status_is(flow::select_flow_particle(just_below_rapidity_edge, rapidity),
                    flow::FlowParticleStatus::Accepted);

    if (!ok) std::cerr << "flow_particle_selector_test FAILED\n";
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
