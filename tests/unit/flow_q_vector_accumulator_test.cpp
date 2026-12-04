#include "flow/observables/q_vector_accumulator.h"
#include "flow/selection/particle_selector.h"

#include <array>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <optional>

namespace {

bool approximately(double actual, double expected, double tolerance = 1e-12) {
    return std::isfinite(actual) && std::abs(actual - expected) <= tolerance;
}

flow::AcceptedParticle unit_direction(double x, double y) {
    return {1.0, 0.0, x, y};
}

input::AfterburnerParticleRecord record(int pdg, int charge, double px, double py) {
    input::AfterburnerParticleRecord p{};
    p.pdg = pdg;
    p.charge = charge;
    p.momentum = {2.0, px, py, 0.0};
    return p;
}

}  // namespace

int main() {
    bool ok = true;
    flow::QVectorAccumulator accumulator;

    // Empty subevents keep M=0 and do not invent v_n=0.
    const auto empty = accumulator.result();
    ok &= empty.multiplicity == 0 && !empty.vn.has_value();
    for (const auto& q : empty.q_vectors) {
        ok &= approximately(q.real(), 0.0) && approximately(q.imag(), 0.0);
    }

    // Single particle at phi=pi/2: Q_n=i^n, and all |Q_n|/M=1.
    accumulator.add(unit_direction(0.0, 1.0));
    auto single = accumulator.result();
    ok &= single.multiplicity == 1 && single.vn.has_value();
    if (single.vn) {
        for (double v : *single.vn) ok &= approximately(v, 1.0);
    }
    const std::array<double, 4> re{{0.0, -1.0, 0.0, 1.0}};
    const std::array<double, 4> im{{1.0, 0.0, -1.0, 0.0}};
    for (std::size_t i = 0; i < re.size(); ++i) {
        ok &= approximately(single.q_vectors[i].real(), re[i]);
        ok &= approximately(single.q_vectors[i].imag(), im[i]);
    }

    // Two orthogonal particles: v1=v3=sqrt(2)/2, v2=0, v4=1.
    accumulator.reset();
    accumulator.add(unit_direction(1.0, 0.0));
    accumulator.add(unit_direction(0.0, 1.0));
    auto pair_of_individual_particles = accumulator.result();
    ok &= pair_of_individual_particles.multiplicity == 2;
    ok &= pair_of_individual_particles.vn.has_value();
    if (pair_of_individual_particles.vn) {
        const auto& vn = *pair_of_individual_particles.vn;
        ok &= approximately(vn[0], std::sqrt(2.0)/2.0);
        ok &= approximately(vn[1], 0.0);
        ok &= approximately(vn[2], std::sqrt(2.0)/2.0);
        ok &= approximately(vn[3], 1.0);
    }

    // Four cardinal directions: Q1=Q2=Q3=0, Q4=4.
    accumulator.reset();
    for (const auto& xy : std::array<std::array<double, 2>, 4>{
             {{{1.0, 0.0}}, {{0.0, 1.0}}, {{-1.0, 0.0}}, {{0.0, -1.0}}}}) {
        accumulator.add(unit_direction(xy[0], xy[1]));
    }
    auto cardinal = accumulator.result();
    ok &= cardinal.multiplicity == 4 && cardinal.vn.has_value();
    if (cardinal.vn) {
        for (std::size_t i = 0; i < 3; ++i) ok &= approximately((*cardinal.vn)[i], 0.0);
        ok &= approximately((*cardinal.vn)[3], 1.0);
    }

    // Select real Flow records: a photon and a neutral particle under charged
    // selection do not contribute. Only the accepted pion increments M.
    accumulator.reset();
    const flow::FlowConfig config{flow::ChargeSelection::Charged,
                                  flow::LongitudinalVariable::Pseudorapidity,
                                  0.8, 0.2, 3.0};
    const std::array<input::AfterburnerParticleRecord, 3> records{
        {record(22, 0, 0.3, 0.4), record(2112, 0, 0.3, 0.4),
         record(211, 1, 0.3, 0.4)}};
    for (const auto& particle : records) {
        const auto decision = flow::select_flow_particle(particle, config);
        if (decision.accepted) accumulator.add(*decision.accepted);
    }
    auto selected = accumulator.result();
    ok &= selected.multiplicity == 1 && selected.vn.has_value();
    if (selected.vn) {
        for (double v : *selected.vn) ok &= approximately(v, 1.0);
    }

    // Results remain stable when queried multiple times, and next subevent
    // starts empty after reset().
    const auto again = accumulator.result();
    ok &= again.multiplicity == selected.multiplicity;
    accumulator.reset();
    ok &= accumulator.result().multiplicity == 0;
    ok &= !accumulator.result().vn.has_value();

    if (!ok) std::cerr << "flow_q_vector_accumulator_test FAILED\n";
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
