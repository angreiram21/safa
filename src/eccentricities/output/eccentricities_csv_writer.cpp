/** @file eccentricities_csv_writer.cpp @brief CSV serialization only. */
#include "eccentricities/output/eccentricities_csv_writer.h"

#include <fstream>
#include <iomanip>
#include <locale>
#include <stdexcept>
#include <string>

namespace eccentricities {
namespace {
std::ofstream open_csv(const std::filesystem::path& path) {
    std::ofstream stream(path, std::ios::out | std::ios::trunc);
    if (!stream) throw std::runtime_error("cannot open Eccentricities CSV: " + path.string());
    stream.imbue(std::locale::classic());
    stream << std::setprecision(17);
    return stream;
}
void ensure_good(const std::ofstream& stream, const std::filesystem::path& path) {
    if (!stream) throw std::runtime_error("failed writing Eccentricities CSV: " + path.string());
}
}
void write_eccentricities_csv(const EccentricitiesRunResults& results,
                              const std::filesystem::path& output_root) {
    // No policy has been approved for corrupt/missing Hydro input. An incomplete
    // event collection must never be mistaken for a valid set of averages.
    if (results.has_unresolved_invalid_events) {
        throw std::runtime_error(
            "Eccentricities CSV not written: invalid Hydro event input; "
            "run-level error policy has not been agreed");
    }
    for (const auto& event : results.events) {
        if (!event.initial.valid) {
            throw std::logic_error("Eccentricities CSV: incomplete event result");
        }
    }
    if (output_root.empty()) {
        throw std::invalid_argument("Eccentricities output root is empty");
    }
    const std::filesystem::path directory = output_root / "eccentricities";
    std::filesystem::create_directories(directory);

    const auto events_path = directory / "events.csv";
    {
        auto stream = open_csv(events_path);
        stream << "event_id,S_lf,entropy_bin,epsilon1,epsilon2,epsilon3,epsilon4\n";
        for (const auto& record : results.events) {
            stream << record.event_id << ',' << record.initial.s_lf << ',';
            if (record.entropy_bin) stream << *record.entropy_bin;
            else stream << "out_of_range";
            for (double epsilon : record.initial.epsilon) stream << ',' << epsilon;
            stream << '\n';
        }
        stream.flush();
        ensure_good(stream, events_path);
    }

    const auto bins_path = directory / "entropy_bins.csv";
    {
        auto stream = open_csv(bins_path);
        stream << "entropy_bin,S_lf_min,S_lf_max,hydro_event_count";
        for (int n = 1; n <= 4; ++n) {
            const std::string id = std::to_string(n);
            stream << ",epsilon" << id << "_mean"
                   << ",epsilon" << id << "_mean_se"
                   << ",epsilon" << id << "_squared_mean"
                   << ",epsilon" << id << "_squared_mean_se";
        }
        stream << '\n';
        for (std::size_t index = 0; index < results.bins.size(); ++index) {
            const auto& bin = results.bins[index];
            stream << index << ',' << bin.interval.low << ',' << bin.interval.high
                   << ',' << bin.event_count;
            for (std::size_t n = 0; n < 4; ++n) {
                stream << ',' << bin.epsilon_mean[n]
                       << ',' << bin.epsilon_mean_se[n]
                       << ',' << bin.epsilon_squared_mean[n]
                       << ',' << bin.epsilon_squared_mean_se[n];
            }
            stream << '\n';
        }
        stream.flush();
        ensure_good(stream, bins_path);
    }
}
}  // namespace eccentricities
