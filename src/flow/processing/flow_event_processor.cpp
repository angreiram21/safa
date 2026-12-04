/** @file flow_event_processor.cpp @brief Streaming-only Flow event engine. */
#include "flow/processing/flow_event_processor.h"
#include "flow/processing/flow_particle_analysis.h"
#include "input/afterburner_reader.h"

#include <stdexcept>
#include <string>

namespace flow {
std::vector<FlowSubeventRecord> process_flow_event(
    const std::filesystem::path& oscar_file,
    std::size_t outer_event_id,
    std::size_t number_of_subevents,
    std::optional<std::size_t> entropy_bin,
    const FlowConfig& flow_config,
    const std::function<void(std::size_t, std::size_t)>& completed) {
    input::AfterburnerReader reader(oscar_file);
    std::vector<FlowSubeventRecord> records;
    records.reserve(number_of_subevents);
    for (std::size_t s = 0; s < number_of_subevents; ++s) {
        const auto header = reader.begin_next_subevent();
        if (!header) throw std::runtime_error(
            "Flow: Afterburner contains fewer subevents than configured for event " +
            std::to_string(outer_event_id));
        QVectorAccumulator accumulator;
        for (std::size_t j = 0; j < header->particle_count; ++j) {
            accumulate_particle(accumulator, reader.read_particle(), flow_config);
        }
        reader.finish_subevent();
        const auto result = accumulator.result();
        records.push_back({outer_event_id, header->subevent_id,
                           entropy_bin, result.multiplicity, result.vn});
        if (completed) completed(outer_event_id, s + 1);
    }
    if (reader.begin_next_subevent()) {
        throw std::runtime_error(
            "Flow: Afterburner contains more subevents than configured for event " +
            std::to_string(outer_event_id));
    }
    return records;
}
}  // namespace flow
