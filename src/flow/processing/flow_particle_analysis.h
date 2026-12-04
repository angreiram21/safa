/** @file flow_particle_analysis.h @brief Standalone Flow processing of one SMASH particle. */
#ifndef SAFA_FLOW_PROCESSING_FLOW_PARTICLE_ANALYSIS_H
#define SAFA_FLOW_PROCESSING_FLOW_PARTICLE_ANALYSIS_H
#include "flow/config/flow_config.h"
#include "flow/observables/q_vector_accumulator.h"
#include "input/afterburner_reader.h"

namespace flow {
/** Adds an accepted particle, or silently skips it according to Flow-only
 *  settings. Exact kinematic-cut edges are rejected like other out-of-cut
 *  particles, without interrupting the subevent.
 */
void accumulate_particle(
    QVectorAccumulator& accumulator,
    const input::AfterburnerParticleRecord& particle,
    const FlowConfig& config);
}
#endif
