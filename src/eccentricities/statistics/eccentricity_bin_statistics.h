/** @file eccentricity_bin_statistics.h @brief Event-level eccentricity moments by S_lf bin. */
#ifndef ECCENTRICITIES_STATISTICS_ECCENTRICITY_BIN_STATISTICS_H
#define ECCENTRICITIES_STATISTICS_ECCENTRICITY_BIN_STATISTICS_H

#include "eccentricities/calculation/initial_eccentricities.h"
#include "eccentricities/entropy_bins.h"

#include <array>
#include <cstddef>
#include <optional>
#include <vector>

namespace eccentricities {

struct EccentricityBinSummary {
    EntropyBin interval{};
    std::size_t event_count{0};
    std::array<double, 4> epsilon_mean{};
    std::array<double, 4> epsilon_mean_se{};
    std::array<double, 4> epsilon_squared_mean{};
    std::array<double, 4> epsilon_squared_mean_se{};
    std::array<double, 4> epsilon_mean_squared{};
};

/**
 * @brief One event contributes at most once, and only to its S_lf interval.
 *
 * Matches the arithmetic averages and standard errors computed by
 * vhlle-fluidization-analysis/src/centrality_entropy.cpp (absolute_s mode).
 * The caller is responsible for supplying each hydrodynamic event once.
 */
class EccentricityBinStatistics {
public:
    explicit EccentricityBinStatistics(std::vector<EntropyBin> bins);

    // Returns the assigned bin, or nullopt if the result is invalid/out of range.
    std::optional<std::size_t> add_event(const InitialEccentricities& value);
    std::vector<EccentricityBinSummary> summaries() const;

private:
    struct Accumulator {
        std::size_t count{0};
        std::array<double, 4> sum{};
        std::array<double, 4> sum2{};
        std::array<double, 4> sum4{};
    };
    std::vector<EntropyBin> bins_;
    std::vector<Accumulator> data_;
};
} // namespace eccentricities
#endif
