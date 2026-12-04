/**
 * @file flow_config_gate.cpp
 * @brief Independent activation gate for the Flow scientific configuration.
 */
#include "app/flow_config_gate.h"

#include "flow/config/flow_config_loader.h"

#include <stdexcept>

namespace app {

std::optional<flow::FlowConfig> load_flow_config_if_enabled(
    const config::RunConfig& run_config
) {
    if (!run_config.flow_enabled) return std::nullopt;
    if (!run_config.flow_config_path.has_value()) {
        throw std::invalid_argument(
            "Flow is enabled but RunConfig does not contain flow_config_path"
        );
    }
    return flow::load_flow_config(run_config.flow_config_path.value());
}

}  // namespace app
