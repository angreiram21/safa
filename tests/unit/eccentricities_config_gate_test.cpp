#include "app/eccentricities_config_gate.h"
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <optional>
#include <stdexcept>
int main() {
    const std::filesystem::path path="eccentricities_gate_test.yaml";
    config::RunConfig run{"events", "output", 1U, 1U, false, std::nullopt};
    run.eccentricities_enabled=false;
    run.eccentricities_config_path="nonexistent_eccentricities.yaml";
    if (app::load_eccentricities_config_if_enabled(run)) return EXIT_FAILURE;
    run.eccentricities_enabled=true;
    run.eccentricities_config_path.reset();
    try {static_cast<void>(app::load_eccentricities_config_if_enabled(run));
        return EXIT_FAILURE;
    } catch(const std::invalid_argument&) {}
    {std::ofstream f(path);f << R"(eccentricities:
  eta_abs_max: 0.5
  entropy_s_min: 0.0
  entropy_s_max: 20000.0
  entropy_bin_width: 100.0
)";}
    run.eccentricities_config_path=path;
    try {const auto config=app::load_eccentricities_config_if_enabled(run);
         if (!config || config->eta_abs_max!=0.5) return EXIT_FAILURE;
    } catch(const std::exception&) {return EXIT_FAILURE;}
    std::error_code ec; std::filesystem::remove(path,ec);
    return EXIT_SUCCESS;
}
