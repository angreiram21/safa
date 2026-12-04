/**
 * @file flow_config_gate.h
 * @brief Conditionally load Flow settings without any HBT dependency.
 */
#ifndef APP_FLOW_CONFIG_GATE_H
#define APP_FLOW_CONFIG_GATE_H

#include "config/run_config.h"
#include "flow/config/flow_config.h"

#include <optional>

namespace app {

/**
 * @brief Load Flow science settings only when Flow is enabled.
 * @return std::nullopt when disabled, without accessing flow.yaml.
 */
std::optional<flow::FlowConfig> load_flow_config_if_enabled(
    const config::RunConfig& run_config
);

}  // namespace app

#endif  // APP_FLOW_CONFIG_GATE_H
