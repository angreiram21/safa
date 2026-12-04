/**
 * @file eccentricities_run.h
 * @brief One initial-state analysis per hydrodynamic (outer) event.
 *
 * Input errors are recorded rather than assigned a run-level skip/abort policy.
 * The caller must resolve invalid events before publishing results.
 */
#ifndef ECCENTRICITIES_PROCESSING_ECCENTRICITIES_RUN_H
#define ECCENTRICITIES_PROCESSING_ECCENTRICITIES_RUN_H

#include "eccentricities/calculation/initial_eccentricities.h"
#include "eccentricities/config/eccentricities_config.h"
#include "eccentricities/statistics/eccentricity_bin_statistics.h"

#include <cstddef>
#include <filesystem>
#include <functional>
#include <optional>
#include <vector>

namespace eccentricities {

struct EccentricityEventRecord {
    std::size_t event_id{0};  ///< One-based directory number in SAFA.
    InitialEccentricities initial{};
    std::optional<std::size_t> entropy_bin{};  ///< Zero-based bin, if in range.
};

struct EccentricitiesRunResults {
    std::vector<EccentricityEventRecord> events{};
    std::vector<EccentricityBinSummary> bins{};
    bool has_unresolved_invalid_events{false};
};

/**
 * @brief Evaluate out3D.dat once per outer event; never touch SMASH subevents.
 *
 * Invalid inputs are marked for the caller, not skipped silently. In-range
 * valid events each contribute once to the absolute-entropy bin statistics.
 * Out-of-range events retain their individual result but add no statistics.
 */
EccentricitiesRunResults analyze_eccentricities_run(
    const std::filesystem::path& events_path,
    std::size_t number_of_events,
    const EccentricitiesConfig& config,
    const std::function<void(std::size_t, std::size_t)>& on_event_completed = {});

}  // namespace eccentricities
#endif
