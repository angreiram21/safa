#include "eccentricities/calculation/initial_eccentricities.h"
#include "eccentricities/statistics/eccentricity_bin_statistics.h"

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>

namespace fs = std::filesystem;
namespace {
bool close(double lhs, double rhs, double tol = 1e-12) {
    return std::abs(lhs-rhs) <= tol;
}
void write_file(const fs::path& path, const std::string& content) {
    std::ofstream output(path);
    output << content;
    if (!output) throw std::runtime_error("failed to create fixture");
}
}
int main() {
    bool ok = true;
    const fs::path directory = fs::temp_directory_path() / "safa_initial_eccentricities_test_fixture";
    fs::create_directories(directory / "Hydro");
    const fs::path grid = directory / "Hydro" / "Terminal_Output.txt";
    const fs::path snapshot = directory / "Hydro" / "out3D.dat";
    write_file(grid,
        "nx = 3\nny = 3\nnz = 3\nxmin = 0\nxmax = 2\n"
        "ymin = 0\nymax = 2\netamin = -1\netamax = 1\n");
    // Two equally weighted cells at phi=0 and pi/2; another cell is outside
    // the eta window. A subsequent proper-time slice must not contribute.
    write_file(snapshot,
        "0.5 1 0 -0.5 0 0 0 1 0 0 0 0 2\n"
        "0.5 0 1 0.5 0 0 0 1 0 0 0 0 2\n"
        "0.5 100 0 0.6 0 0 0 1 0 0 0 0 2\n"
        "0.6 2 0 0 0 0 0 1 0 0 0 0 2\n");
    const auto event = eccentricities::analyze_hydrodynamic_event(directory, 0.5);
    if (!event.valid) std::cerr << "fixture failure: " << event.diagnostic << '\n';
    ok &= event.valid && event.cells_in_eta_window == 2 && close(event.tau0, 0.5);
    ok &= close(event.s_lf, 2.0*std::cosh(0.5));
    ok &= close(event.epsilon[0], std::sqrt(0.5));
    ok &= close(event.epsilon[1], 0.0);
    ok &= close(event.epsilon[2], std::sqrt(0.5));
    ok &= close(event.epsilon[3], 1.0);
    const auto excluded = eccentricities::analyze_hydrodynamic_event(directory, 0.49);
    ok &= !excluded.valid;

    // Test the source's longitudinal-rapidity-to-velocity conversion.
    write_file(snapshot, "0.5 1 0 0.5 0.1 -0.2 0.4 1 0 0 0 0 3\n");
    const auto moving = eccentricities::analyze_initial_eccentricities(grid, snapshot, 0.5);
    const double vz = std::tanh(0.4);
    const double gamma = 1.0/std::sqrt(1.0-0.1*0.1-0.2*0.2-vz*vz);
    ok &= moving.valid;
    ok &= close(moving.s_lf, 0.5*3.0*gamma*(std::cosh(0.5)-vz*std::sinh(0.5)));
    for (double epsilon : moving.epsilon) ok &= close(epsilon, 1.0);

    // Source-matched first/second moment and SE formulas, event-level weights.
    eccentricities::EccentricityBinStatistics stats(
        eccentricities::make_entropy_bins(0.0, 3.0, 1.0));
    eccentricities::InitialEccentricities first, second, out_of_range;
    first.valid = true; first.s_lf = 1.2; first.epsilon.fill(0.2);
    second.valid = true; second.s_lf = 1.8; second.epsilon.fill(0.4);
    out_of_range.valid = true; out_of_range.s_lf = 10.0; out_of_range.epsilon.fill(1.0);
    ok &= stats.add_event(first) == 1U;
    ok &= stats.add_event(second) == 1U;
    ok &= !stats.add_event(out_of_range).has_value();
    auto summaries = stats.summaries();
    ok &= summaries.size() == 3 && summaries[1].event_count == 2;
    for (std::size_t n=0; n<4; ++n) {
        ok &= close(summaries[1].epsilon_mean[n], 0.3);
        ok &= close(summaries[1].epsilon_mean_se[n], 0.1);
        ok &= close(summaries[1].epsilon_squared_mean[n], 0.1);
        ok &= close(summaries[1].epsilon_mean_squared[n], 0.09);
        ok &= close(summaries[1].epsilon_squared_mean_se[n], 0.06);
    }
    ok &= summaries[0].event_count == 0 && summaries[2].event_count == 0;
    write_file(snapshot, "0.5 malformed row\n");
    ok &= !eccentricities::analyze_hydrodynamic_event(directory, 0.5).valid;
    fs::remove(snapshot);
    ok &= !eccentricities::analyze_hydrodynamic_event(directory, 0.5).valid;
    fs::remove_all(directory);
    if (!ok) std::cerr << "initial_eccentricities_test FAILED\n";
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
