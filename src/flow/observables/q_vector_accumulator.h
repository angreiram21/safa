/**
 * @file q_vector_accumulator.h
 * @brief Per-subevent single-particle Q-vectors for Flow harmonics 1..4.
 *
 * A Q-vector is accumulated exclusively from particles accepted by Flow's own
 * selector. No pair formation, event-plane reconstruction, or HBT dependency.
 */
#ifndef SAFA_FLOW_OBSERVABLES_Q_VECTOR_ACCUMULATOR_H
#define SAFA_FLOW_OBSERVABLES_Q_VECTOR_ACCUMULATOR_H

#include "flow/selection/particle_selector.h"

#include <array>
#include <complex>
#include <cstddef>
#include <optional>

namespace flow {

constexpr std::size_t flow_harmonic_count = 4;
using FlowQVectors = std::array<std::complex<double>, flow_harmonic_count>;
using FlowHarmonics = std::array<double, flow_harmonic_count>;

struct SubeventFlowResult {
    std::size_t multiplicity = 0;
    // Index 0 corresponds to n=1, index 3 to n=4.
    FlowQVectors q_vectors{};
    // No v_n is defined for M=0. The CSV writer will represent this case
    // according to the separately approved output convention.
    std::optional<FlowHarmonics> vn;
};

/**
 * @brief Accumulates Q_1..Q_4 for exactly one SMASH subevent.
 *
 * The caller passes only Flow-accepted particles and must call reset()
 * before processing another subevent. No particle list is retained.
 */
class QVectorAccumulator final {
public:
    /**
     * @brief Add one Flow-accepted particle to all four harmonics.
     *
     * Precondition: particle.unit_px and particle.unit_py are finite and were
     * computed as px/pT and py/pT by select_flow_particle(); pT > 0.
     * Reuses these values without recalculating pT or computing phi.
     */
    void add(const AcceptedParticle& particle) noexcept;

    /** @brief Begin a new, independent SMASH subevent. */
    void reset() noexcept;

    /** @brief Return Q_n and v_n=|Q_n|/M for n=1..4 if M>0. */
    [[nodiscard]] SubeventFlowResult result() const noexcept;

private:
    FlowQVectors q_vectors_{};
    std::size_t multiplicity_ = 0;
};

}  // namespace flow

#endif  // SAFA_FLOW_OBSERVABLES_Q_VECTOR_ACCUMULATOR_H
