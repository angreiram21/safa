/** @file flow_run_integration_test.cpp @brief Flow stream, entropy reductions and CSV contract. */
#include "flow/processing/flow_event_processor.h"
#include "flow/processing/flow_results.h"
#include "flow/output/flow_csv_writer.h"

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
bool near(double x, double y) { return std::fabs(x-y) < 1.0e-12; }
void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}
std::string particle(int pdg, int charge, double px, double py, int id) {
    // Exactly 22 OSCAR2013Extended particle fields, as expected by SAFA.
    return "0 0 0 0 0.14 2 " + std::to_string(px) + " " + std::to_string(py) +
           " 0 " + std::to_string(pdg) + " " + std::to_string(id) + " " +
           std::to_string(charge) + " 0 0 1 0 0 0 0 0 0 0\n";
}
void create_oscar(const std::filesystem::path& path) {
    std::ofstream file(path);
    file << "#!OSCAR2013Extended particle_lists t x y z mass p0 px py pz pdg ID charge ncoll form_time xsecfac proc_id_origin proc_type_origin time_last_coll pdg_mother1 pdg_mother2 baryon_number strangeness\n"
            "# Units: fm fm fm fm GeV GeV GeV GeV GeV none none e none fm none none none fm none none none none\n"
            "# SMASH-3.0\n"
            "# event 0 ensemble 0 out 5\n"
         << particle(211, 1, 1.0, 0.0, 1)
         << particle(211, 1, 0.0, 1.0, 2)
         << particle(22, 0, 1.0, 0.0, 3)
         << particle(211, 1, 0.2, 0.0, 5) // Exactly at lower pT bound.
         << particle(211, 1, 3.0, 0.0, 6) // Exactly at upper pT bound.
         << "# event 0 ensemble 0 end 0 impact 0 scattering_projectile_target no\n"
            "# event 1 ensemble 0 out 1\n"
         << particle(22, 0, 1.0, 0.0, 4)
         << "# event 1 ensemble 0 end 0 impact 0 scattering_projectile_target no\n";
    require(static_cast<bool>(file), "fixture write error");
}
std::string read_file(const std::filesystem::path& path) {
    std::ifstream file(path);
    return {std::istreambuf_iterator<char>(file), std::istreambuf_iterator<char>()};
}
}  // namespace

int main() {
    const std::filesystem::path path = "flow_run_integration_test_data";
    std::filesystem::remove_all(path);
    try {
        std::filesystem::create_directories(path);
        create_oscar(path / "particle_lists.oscar");
        const flow::FlowConfig config{
            flow::ChargeSelection::Charged,
            flow::LongitudinalVariable::Pseudorapidity,
            0.8, 0.2, 3.0
        };
        int progress_count = 0;
        auto rows = flow::process_flow_event(path / "particle_lists.oscar",
            1, 2, 0, config,
            [&](std::size_t event_id, std::size_t subevent_number) {
                require(event_id == 1 && subevent_number >= 1 && subevent_number <= 2,
                        "incorrect progress callback");
                ++progress_count;
            });
        require(progress_count == 2 && rows.size() == 2, "subevent count");
        require(rows[0].multiplicity == 2 && rows[1].multiplicity == 0,
                "particle filter / photon exclusion / strict cut edges");
        require(rows[0].vn.has_value() && !rows[1].vn.has_value(), "M=0 undefined");
        const auto& values = *rows[0].vn;
        require(near(values[0], std::sqrt(2.0)/2.0), "v1");
        require(near(values[1], 0), "v2");
        require(near(values[2], std::sqrt(2.0)/2.0), "v3");
        require(near(values[3], 1), "v4");
        // Second valid subevent, same entropy bin, different outer event.
        rows.push_back({2, 7, 0, 1, flow::FlowHarmonics{1.,1.,1.,1.}});
        // Out-of-range event is present in CSV but contributes no statistics.
        rows.push_back({3, 8, std::nullopt, 1, flow::FlowHarmonics{1.,1.,1.,1.}});
        eccentricities::EccentricitiesRunResults ecc;
        ecc.events.resize(3);
        ecc.events[0].event_id = 1; ecc.events[0].entropy_bin = 0;
        ecc.events[1].event_id = 2; ecc.events[1].entropy_bin = 0;
        ecc.events[2].event_id = 3; ecc.events[2].entropy_bin = std::nullopt;
        ecc.bins.resize(2);
        ecc.bins[0].interval = {0.0, 100.0};
        ecc.bins[1].interval = {100.0, 200.0};
        const auto result = flow::finalize_flow_results(std::move(rows), ecc);
        require(result.bins[0].subevent_count == 2, "valid subevent count");
        require(result.bins[1].subevent_count == 0, "empty interval count");
        require(near(result.bins[0].vn_mean[0], (std::sqrt(2.0)/2.0+1.)/2.),
                "arithmetic mean instead of pair weight");
        require(near(result.bins[0].vn_mean_se[0],
                     (1.-std::sqrt(2.0)/2.0)/2.), "sample SE");
        require(std::isnan(result.bins[1].vn_mean[0]) &&
                std::isnan(result.bins[1].vn_mean_se[0]), "empty-bin SE");
        flow::write_flow_csv(result, path);
        const std::string individual = read_file(path / "flow/subevents.csv");
        const std::string binned = read_file(path / "flow/entropy_bins.csv");
        require(individual.find("1,1,0,0,NaN,NaN,NaN,NaN") != std::string::npos,
                "M=0 CSV row missing");
        require(individual.find("3,8,out_of_range,1") != std::string::npos,
                "out-of-range CSV row missing");
        require(binned.find("subevent_count,v1_mean,v1_mean_se") != std::string::npos,
                "CSV columns");
        bool failed = false;
        try {
            static_cast<void>(flow::process_flow_event(
                path / "particle_lists.oscar", 1, 3, 0, config, {}));
        } catch (const std::runtime_error&) { failed = true; }
        require(failed, "missing configured subevent must not pass silently");
    } catch (const std::exception& error) {
        std::cerr << "flow_run_integration_test: " << error.what() << '\n';
        std::filesystem::remove_all(path);
        return EXIT_FAILURE;
    }
    std::filesystem::remove_all(path);
    return EXIT_SUCCESS;
}
