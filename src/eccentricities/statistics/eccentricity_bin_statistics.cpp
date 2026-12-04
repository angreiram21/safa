/** @file eccentricity_bin_statistics.cpp @brief Source-compatible entropy bin moments. */
#include "eccentricities/statistics/eccentricity_bin_statistics.h"

#include <algorithm>
#include <cmath>
#include <utility>

namespace eccentricities {
EccentricityBinStatistics::EccentricityBinStatistics(std::vector<EntropyBin> bins)
    : bins_(std::move(bins)), data_(bins_.size()) {}

std::optional<std::size_t> EccentricityBinStatistics::add_event(
    const InitialEccentricities& value) {
    if (!value.valid) return std::nullopt;
    const auto bin = classify_entropy(value.s_lf, bins_);
    if (!bin) return std::nullopt;
    auto& a = data_[*bin];
    ++a.count;
    for (std::size_t n=0; n<4; ++n) {
        const double e = value.epsilon[n];
        const double e2 = e*e;
        a.sum[n] += e;
        a.sum2[n] += e2;
        a.sum4[n] += e2*e2;
    }
    return bin;
}

std::vector<EccentricityBinSummary> EccentricityBinStatistics::summaries() const {
    std::vector<EccentricityBinSummary> output(bins_.size());
    for (std::size_t i=0; i<bins_.size(); ++i) {
        const auto& a = data_[i];
        auto& s = output[i];
        s.interval = bins_[i];
        s.event_count = a.count;
        if (a.count == 0) continue;
        const double count = static_cast<double>(a.count);
        for (std::size_t n=0; n<4; ++n) {
            s.epsilon_mean[n] = a.sum[n]/count;
            s.epsilon_squared_mean[n] = a.sum2[n]/count;
            s.epsilon_mean_squared[n] = s.epsilon_mean[n]*s.epsilon_mean[n];
            if (a.count > 1) {
                // Both expressions reproduce centrality_entropy.cpp exactly.
                const double variance = std::max(0.0,
                    (a.sum2[n] - count*s.epsilon_mean_squared[n])/(count-1.0));
                s.epsilon_mean_se[n] = std::sqrt(variance/count);
                s.epsilon_squared_mean_se[n] = std::sqrt(std::max(0.0,
                    (a.sum4[n]/count - s.epsilon_squared_mean[n]*
                     s.epsilon_squared_mean[n])/(count-1.0)));
            }
            // The original source leaves standard errors zero when N<2.
        }
    }
    return output;
}
} // namespace eccentricities
