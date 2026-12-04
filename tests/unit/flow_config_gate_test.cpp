/**
 * @file flow_config_gate_test.cpp
 * @brief Tests for loading Flow independently of HBT activation.
 */
#include "app/flow_config_gate.h"

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <optional>
#include <stdexcept>
#include <string>

namespace {

const std::filesystem::path test_file = "flow_config_gate_test.yaml";

bool check_disabled_gate() {
    config::RunConfig run{
        "events", "output", 1U, 1U, false, std::nullopt
    };
    run.flow_enabled = false;
    run.flow_config_path = "missing_flow_config_gate_test.yaml";
    try {
        return !app::load_flow_config_if_enabled(run).has_value();
    } catch (const std::exception&) {
        return false;
    }
}

bool check_missing_path() {
    config::RunConfig run{
        "events", "output", 1U, 1U, false, std::nullopt
    };
    run.flow_enabled = true;
    try {
        static_cast<void>(app::load_flow_config_if_enabled(run));
    } catch (const std::invalid_argument&) {
        return true;
    }
    return false;
}

bool check_enabled_gate() {
    std::ofstream yaml(test_file);
    yaml << R"(flow_reference_particles:
  charge: neutral
  longitudinal_variable: rapidity
  longitudinal_abs_max: 0.5
  pt_min_gev: 0.0
  pt_max_gev: 1.5
)";
    yaml.close();
    if (!yaml) return false;

    config::RunConfig run{
        "events", "output", 1U, 1U, false, std::nullopt
    };
    run.flow_enabled = true;
    run.flow_config_path = test_file;
    try {
        const auto result = app::load_flow_config_if_enabled(run);
        return result.has_value() &&
               result->charge == flow::ChargeSelection::Neutral &&
               result->pt_min_gev == 0.0;
    } catch (const std::exception& error) {
        std::cerr << "enabled Flow load failed: " << error.what() << '\n';
        return false;
    }
}

}  // namespace

int main() {
    const bool result = check_disabled_gate() &&
                        check_missing_path() &&
                        check_enabled_gate();
    std::error_code error;
    std::filesystem::remove(test_file, error);
    return result ? EXIT_SUCCESS : EXIT_FAILURE;
}
