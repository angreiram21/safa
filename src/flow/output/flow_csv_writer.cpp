/** @file flow_csv_writer.cpp @brief Individual and entropy-binned Flow CSVs. */
#include "flow/output/flow_csv_writer.h"
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <stdexcept>
#include <string>
namespace flow {
namespace {
std::ofstream open_csv(const std::filesystem::path& path) {
    std::ofstream output(path, std::ios::trunc);
    if (!output) throw std::runtime_error("Flow: cannot open CSV " + path.string());
    output.imbue(std::locale::classic());
    output << std::setprecision(17);
    return output;
}
void write_value(std::ofstream& out, double value) {
    if (std::isfinite(value)) out << value;
    else out << "NaN";
}
void flush_checked(std::ofstream& output, const std::filesystem::path& path) {
    output.flush();
    if (!output) throw std::runtime_error("Flow: CSV write failed " + path.string());
}
}
void write_flow_csv(const FlowRunResults& results,
                    const std::filesystem::path& output_root) {
    if (output_root.empty()) throw std::invalid_argument("Flow: empty output root");
    const auto directory = output_root / "flow";
    std::filesystem::create_directories(directory);

    const auto individual_path = directory / "subevents.csv";
    {
        auto output = open_csv(individual_path);
        output << "event_id,subevent_id,entropy_bin,multiplicity,v1,v2,v3,v4\n";
        for (const auto& row : results.subevents) {
            output << row.event_id << ',' << row.subevent_id << ',';
            if (row.entropy_bin) output << *row.entropy_bin;
            else output << "out_of_range";
            output << ',' << row.multiplicity;
            for (std::size_t n = 0; n < flow_harmonic_count; ++n) {
                output << ',';
                if (row.vn) write_value(output, (*row.vn)[n]);
                else output << "NaN";
            }
            output << '\n';
        }
        flush_checked(output, individual_path);
    }

    const auto bin_path = directory / "entropy_bins.csv";
    {
        auto output = open_csv(bin_path);
        output << "entropy_bin,S_lf_min,S_lf_max,subevent_count";
        for (int n = 1; n <= 4; ++n) {
            output << ",v" << n << "_mean,v" << n << "_mean_se";
        }
        output << '\n';
        for (std::size_t i = 0; i < results.bins.size(); ++i) {
            const auto& bin = results.bins[i];
            output << i << ',' << bin.interval.low << ',' << bin.interval.high
                   << ',' << bin.subevent_count;
            for (std::size_t n = 0; n < flow_harmonic_count; ++n) {
                output << ',';
                write_value(output, bin.vn_mean[n]);
                output << ',';
                write_value(output, bin.vn_mean_se[n]);
            }
            output << '\n';
        }
        flush_checked(output, bin_path);
    }
}
}  // namespace flow
