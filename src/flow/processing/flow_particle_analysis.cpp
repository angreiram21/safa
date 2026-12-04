/** @file flow_particle_analysis.cpp @brief Flow particle acceptance routing. */
#include "flow/processing/flow_particle_analysis.h"
#include "flow/selection/particle_selector.h"
namespace flow {
void accumulate_particle(
    QVectorAccumulator& accumulator,
    const input::AfterburnerParticleRecord& particle,
    const FlowConfig& config) {
    const FlowParticleDecision selected = select_flow_particle(particle, config);
    if (selected.accepted) accumulator.add(*selected.accepted);
}
}  // namespace flow
