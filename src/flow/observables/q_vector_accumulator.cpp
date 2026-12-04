/** @file q_vector_accumulator.cpp @brief Flow Q-vector implementation. */
#include "flow/observables/q_vector_accumulator.h"

#include <cmath>

namespace flow {

void QVectorAccumulator::add(const AcceptedParticle& particle) noexcept {
    const std::complex<double> z1{particle.unit_px, particle.unit_py};
    // Exactly three complex multiplications, with no unused fifth harmonic.
    // No atan2(), sin(), cos(), or repeated pT calculation is needed.
    const std::complex<double> z2 = z1 * z1;
    const std::complex<double> z3 = z2 * z1;
    const std::complex<double> z4 = z3 * z1;
    q_vectors_[0] += z1;
    q_vectors_[1] += z2;
    q_vectors_[2] += z3;
    q_vectors_[3] += z4;
    ++multiplicity_;
}

void QVectorAccumulator::reset() noexcept {
    q_vectors_.fill({0.0, 0.0});
    multiplicity_ = 0;
}

SubeventFlowResult QVectorAccumulator::result() const noexcept {
    SubeventFlowResult output{};
    output.multiplicity = multiplicity_;
    output.q_vectors = q_vectors_;
    if (multiplicity_ == 0) {
        return output;
    }

    FlowHarmonics vn{};
    const double denominator = static_cast<double>(multiplicity_);
    for (std::size_t index = 0; index < flow_harmonic_count; ++index) {
        vn[index] = std::abs(q_vectors_[index]) / denominator;
    }
    output.vn = vn;
    return output;
}

}  // namespace flow
