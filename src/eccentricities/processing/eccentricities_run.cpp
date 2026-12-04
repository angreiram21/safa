/** @file eccentricities_run.cpp @brief Event-level integration and bin reduction. */
#include "eccentricities/processing/eccentricities_run.h"

#include "eccentricities/entropy_bins.h"

#include <string>
#include <utility>

namespace eccentricities {
EccentricitiesRunResults analyze_eccentricities_run(
    const std::filesystem::path& events_path,
    std::size_t number_of_events,
    const EccentricitiesConfig& config,
    const std::function<void(std::size_t, std::size_t)>& on_event_completed) {
    EccentricityBinStatistics statistics(make_entropy_bins(
        config.entropy_s_min, config.entropy_s_max, config.entropy_bin_width));
    EccentricitiesRunResults result;
    result.events.reserve(number_of_events);
    for (std::size_t index = 0; index < number_of_events; ++index) {
        EccentricityEventRecord record;
        record.event_id = index + 1;
        record.initial = analyze_hydrodynamic_event(
            events_path / std::to_string(record.event_id), config.eta_abs_max);
        if (record.initial.valid) {
            record.entropy_bin = statistics.add_event(record.initial);
        } else {
            result.has_unresolved_invalid_events = true;
        }
        result.events.push_back(std::move(record));
        if (on_event_completed) {
            on_event_completed(index + 1U, index + 1U);
        }
    }
    result.bins = statistics.summaries();
    return result;
}
}  // namespace eccentricities
