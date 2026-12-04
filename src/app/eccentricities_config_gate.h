#ifndef APP_ECCENTRICITIES_CONFIG_GATE_H
#define APP_ECCENTRICITIES_CONFIG_GATE_H
#include "config/run_config.h"
#include "eccentricities/config/eccentricities_config.h"
#include <optional>
namespace app {
std::optional<eccentricities::EccentricitiesConfig> load_eccentricities_config_if_enabled(
    const config::RunConfig& run_config);
}
#endif
