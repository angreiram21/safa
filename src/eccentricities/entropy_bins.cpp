/** @file entropy_bins.cpp @brief Reproduces vhlle-fluidization-analysis comparisons. */
#include "eccentricities/entropy_bins.h"
#include <cmath>
#include <stdexcept>
namespace eccentricities {
std::vector<EntropyBin> make_entropy_bins(double minimum, double maximum, double width) {
    if (!std::isfinite(minimum) || !std::isfinite(maximum) ||
        !std::isfinite(width) || !(maximum > minimum) || !(width > 0.0))
        throw std::invalid_argument("invalid absolute entropy bin configuration");
    std::vector<EntropyBin> bins;
    double low = minimum;
    // Same bin construction as vhlle-fluidization-analysis/src/main.cpp.
    while (low < maximum) {
        const double high = low + width;
        if (!std::isfinite(high) || !(high > low))
            throw std::invalid_argument("entropy bin width does not advance interval");
        bins.push_back({low, high});
        low += width;
    }
    return bins;
}
std::optional<std::size_t> classify_entropy(
    const double entropy_value, const std::vector<EntropyBin>& bins) noexcept {
    for (std::size_t i = 0; i < bins.size(); ++i) {
        const auto& bin = bins[i];
        // Same comparisons as centrality_entropy.cpp in vhlle-fluidization.
        const bool in_bin = (entropy_value >= bin.low) &&
            ((entropy_value < bin.high) ||
             (i + 1 == bins.size() && entropy_value <= bin.high));
        if (in_bin) return i;
    }
    return std::nullopt;
}
bool included_in_eta_window(double eta_s, double eta_abs_max) noexcept {
    return std::fabs(eta_s) <= eta_abs_max;
}
}
