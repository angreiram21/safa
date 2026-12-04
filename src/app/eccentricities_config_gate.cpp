#include "app/eccentricities_config_gate.h"
#include "eccentricities/config/eccentricities_config_loader.h"
#include <stdexcept>
namespace app {
std::optional<eccentricities::EccentricitiesConfig> load_eccentricities_config_if_enabled(
    const config::RunConfig& run_config) {
    if (!run_config.eccentricities_enabled) return std::nullopt;
    if (!run_config.eccentricities_config_path.has_value())
        throw std::invalid_argument("Eccentricities is enabled but configuration path is missing");
    return eccentricities::load_eccentricities_config(run_config.eccentricities_config_path.value());
}
}
