/** @file entropy_bins.h @brief Absolute entropy intervals matching vHLLE analysis. */
#ifndef ECCENTRICITIES_ENTROPY_BINS_H
#define ECCENTRICITIES_ENTROPY_BINS_H
#include <cstddef>
#include <optional>
#include <vector>
namespace eccentricities {
struct EntropyBin { double low; double high; };
std::vector<EntropyBin> make_entropy_bins(double minimum, double maximum, double width);
std::optional<std::size_t> classify_entropy(double value,
    const std::vector<EntropyBin>& bins) noexcept;
bool included_in_eta_window(double eta_s, double eta_abs_max) noexcept;
}
#endif
