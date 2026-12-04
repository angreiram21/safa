/** @file flow_results.h @brief Approved individual and entropy-binned Flow data. */
#ifndef SAFA_FLOW_PROCESSING_FLOW_RESULTS_H
#define SAFA_FLOW_PROCESSING_FLOW_RESULTS_H

#include "eccentricities/processing/eccentricities_run.h"
#include "flow/observables/q_vector_accumulator.h"

#include <cstddef>
#include <optional>
#include <vector>

namespace flow {

struct FlowSubeventRecord {
    std::size_t event_id = 0;  ///< One-based outer-event directory number.
    int subevent_id = 0;      ///< Identifier from the SMASH OSCAR header.
    std::optional<std::size_t> entropy_bin;
    std::size_t multiplicity = 0;
    std::optional<FlowHarmonics> vn;  ///< Undefined for M=0.
};

struct FlowBinSummary {
    eccentricities::EntropyBin interval{};
    std::size_t subevent_count = 0;  ///< Valid M>0 subevents, each with weight one.
    FlowHarmonics vn_mean{};
    FlowHarmonics vn_mean_se{};
};

struct FlowRunResults {
    std::vector<FlowSubeventRecord> subevents;  ///< Event-major ordering.
    std::vector<FlowBinSummary> bins;
};

/**
 * @brief Construct the approved per-entropy-bin arithmetic means and SEs.
 *
 * Individual results with M=0 or out-of-range entropy are retained in the
 * input but contribute neither to averages nor to valid-subevent counts.
 * The sample SE treats subevents as independent, as approved; it does not
 * compute or publish an additional <v_n^2> scientific observable.
 */
FlowRunResults finalize_flow_results(
    std::vector<FlowSubeventRecord> subevents,
    const eccentricities::EccentricitiesRunResults& eccentricities_results);

}  // namespace flow
#endif  // SAFA_FLOW_PROCESSING_FLOW_RESULTS_H
