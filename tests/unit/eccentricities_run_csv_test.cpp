/** @file eccentricities_run_csv_test.cpp @brief Event integration and CSV tests. */
#include "eccentricities/processing/eccentricities_run.h"
#include "eccentricities/output/eccentricities_csv_writer.h"

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <stdexcept>
#include <string>

namespace fs = std::filesystem;
namespace {
void write_fixture(const fs::path& path, const std::string& data) {
    fs::create_directories(path.parent_path());
    std::ofstream out(path);
    out << data;
    if (!out) throw std::runtime_error("cannot create fixture: " + path.string());
}
std::string read_all(const fs::path& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot read generated CSV: " + path.string());
    return {std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
}
bool approx(double a, double b) { return std::abs(a-b) < 1e-12; }
}
int main() {
    namespace e = eccentricities;
    bool ok = true;
    const fs::path work = fs::temp_directory_path() / "safa_eccentricities_run_csv_test_fixture";
    fs::remove_all(work);
    const auto grid = [](const fs::path& folder) {
        write_fixture(folder / "Hydro" / "Terminal_Output.txt",
            "nx = 3\nny = 3\nnz = 3\n"
            "xmin = 0\nxmax = 2\nymin = 0\nymax = 2\n"
            "etamin = -1\netamax = 1\n");
    };
    try {
        grid(work / "events" / "1");
        grid(work / "events" / "2");
        grid(work / "events" / "3");
        // S_lf = 2.0 at eta=0, epsilon_2=0.
        write_fixture(work / "events" / "1" / "Hydro" / "out3D.dat",
            "0.5 1 0 0 0 0 0 1 0 0 0 0 2\n"
            "0.5 0 1 0 0 0 0 1 0 0 0 0 2\n");
        // S_lf = 3.0, epsilon_n = 1. These two events share an entropy bin.
        write_fixture(work / "events" / "2" / "Hydro" / "out3D.dat",
            "0.5 1 0 0 0 0 0 1 0 0 0 0 6\n");
        // S_lf = 20.0: valid, but outside [0,10].
        write_fixture(work / "events" / "3" / "Hydro" / "out3D.dat",
            "0.5 1 0 0 0 0 0 1 0 0 0 0 40\n");

        const e::EccentricitiesConfig config{0.5, 0.0, 10.0, 2.0};
        std::size_t progress_notifications = 0U;
        const auto results = e::analyze_eccentricities_run(
            work / "events", 3U, config,
            [&](std::size_t completed, std::size_t event_id) {
                ++progress_notifications;
                ok &= completed == progress_notifications;
                ok &= event_id == progress_notifications;
            });
        ok &= progress_notifications == 3U;
        ok &= !results.has_unresolved_invalid_events;
        ok &= results.events.size() == 3U;
        ok &= results.bins.size() == 5U;
        ok &= results.events[0].event_id == 1U && results.events[0].entropy_bin == 1U;
        ok &= results.events[1].event_id == 2U && results.events[1].entropy_bin == 1U;
        ok &= results.events[2].event_id == 3U && !results.events[2].entropy_bin;
        ok &= results.bins[1].event_count == 2U && approx(results.bins[1].epsilon_mean[1], 0.5);
        ok &= approx(results.bins[1].epsilon_squared_mean[1], 0.5);
        ok &= approx(results.bins[1].epsilon_mean_se[1], 0.5);
        ok &= approx(results.bins[1].epsilon_squared_mean_se[1], 0.5);
        e::write_eccentricities_csv(results, work / "output");
        const auto events = read_all(work / "output" / "eccentricities" / "events.csv");
        const auto bins = read_all(work / "output" / "eccentricities" / "entropy_bins.csv");
        ok &= events.find("event_id,S_lf,entropy_bin,epsilon1,epsilon2,epsilon3,epsilon4\n") == 0U;
        ok &= events.find("1,2,1,") != std::string::npos;
        ok &= events.find("2,3,1,") != std::string::npos;
        ok &= events.find("3,20,out_of_range,") != std::string::npos;
        ok &= bins.find("entropy_bin,S_lf_min,S_lf_max,hydro_event_count,") == 0U;
        ok &= bins.find("1,2,4,2,") != std::string::npos;
        // Incomplete Hydro input cannot be silently exported as a valid run.
        const auto invalid = e::analyze_eccentricities_run(work / "events", 4U, config);
        ok &= invalid.has_unresolved_invalid_events && invalid.events.size() == 4U;
        ok &= !invalid.events[3].initial.valid;
        bool refused = false;
        try { e::write_eccentricities_csv(invalid, work / "invalid_output"); }
        catch (const std::runtime_error&) { refused = true; }
        ok &= refused && !fs::exists(work / "invalid_output" / "eccentricities" / "events.csv");
    } catch (const std::exception& e) {
        std::cerr << "unexpected exception: " << e.what() << '\n';
        ok = false;
    }
    fs::remove_all(work);
    if (!ok) std::cerr << "eccentricities_run_csv_test FAILED\n";
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
