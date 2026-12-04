/** @file flow_results.cpp @brief Weight-one Flow means and sample SEs. */
#include "flow/processing/flow_results.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace flow {
namespace {
struct BinAccumulator {
    std::size_t count = 0;
    FlowHarmonics mean{};
    FlowHarmonics m2{};

    void add(const FlowHarmonics& vn) {
        ++count;
        const double count_double = static_cast<double>(count);
        for (std::size_t n = 0; n < flow_harmonic_count; ++n) {
            if (!std::isfinite(vn[n])) {
                throw std::runtime_error("Flow: non-finite individual v_n");
            }
            const double delta = vn[n] - mean[n];
            mean[n] += delta / count_double;
            m2[n] += delta * (vn[n] - mean[n]);
        }
    }
};
}  // namespace

FlowRunResults finalize_flow_results(
    std::vector<FlowSubeventRecord> subevents,
    const eccentricities::EccentricitiesRunResults& eccentricities_results) {
    std::vector<BinAccumulator> accumulators(eccentricities_results.bins.size());
    for (const FlowSubeventRecord& row : subevents) {
        if (row.event_id == 0 || row.event_id > eccentricities_results.events.size()) {
            throw std::logic_error("Flow: subevent has invalid outer-event id");
        }
        const auto& hydro = eccentricities_results.events[row.event_id - 1];
        if (hydro.event_id != row.event_id || row.entropy_bin != hydro.entropy_bin) {
            throw std::logic_error("Flow: incorrect inherited entropy bin");
        }
        if (row.multiplicity == 0) {
            if (row.vn.has_value()) {
                throw std::logic_error("Flow: M=0 cannot have v_n");
            }
            continue;
        }
        if (!row.vn.has_value()) {
            throw std::logic_error("Flow: M>0 requires v_n");
        }
        if (row.entropy_bin) {
            if (*row.entropy_bin >= accumulators.size()) {
                throw std::logic_error("Flow: entropy-bin index out of range");
            }
            accumulators[*row.entropy_bin].add(*row.vn);
        }
    }

    FlowRunResults result;
    result.subevents = std::move(subevents);
    result.bins.reserve(accumulators.size());
    const double nan = std::numeric_limits<double>::quiet_NaN();
    for (std::size_t i = 0; i < accumulators.size(); ++i) {
        const BinAccumulator& acc = accumulators[i];
        FlowBinSummary bin;
        bin.interval = eccentricities_results.bins[i].interval;
        bin.subevent_count = acc.count;
        for (std::size_t n = 0; n < flow_harmonic_count; ++n) {
            bin.vn_mean[n] = acc.count ? acc.mean[n] : nan;
            bin.vn_mean_se[n] = acc.count > 1
                ? std::sqrt(std::max(0.0, acc.m2[n]) /
                    (static_cast<double>(acc.count) *
                     static_cast<double>(acc.count - 1)))
                : nan;
        }
        result.bins.push_back(bin);
    }
    return result;
}

}  // namespace flow
