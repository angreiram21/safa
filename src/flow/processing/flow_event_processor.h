/** @file flow_event_processor.h @brief Stream one independent SMASH outer event. */
#ifndef SAFA_FLOW_PROCESSING_FLOW_EVENT_PROCESSOR_H
#define SAFA_FLOW_PROCESSING_FLOW_EVENT_PROCESSOR_H

#include "flow/config/flow_config.h"
#include "flow/processing/flow_results.h"

#include <cstddef>
#include <filesystem>
#include <functional>
#include <optional>
#include <vector>

namespace flow {
/**
 * @brief Analyze Flow subevents from one OSCAR particle_lists.oscar file.
 *
 * No Sampler, HBT selector, or pair construction. Throws on an invalid input
 * before returning any subevent records. The optional callback is invoked
 * after each completely parsed subevent, for progress reporting only.
 */
std::vector<FlowSubeventRecord> process_flow_event(
    const std::filesystem::path& oscar_file,
    std::size_t outer_event_id,
    std::size_t number_of_subevents,
    std::optional<std::size_t> entropy_bin,
    const FlowConfig& flow_config,
    const std::function<void(std::size_t, std::size_t)>& completed);
}

#endif
