/**
 * @file flow_config_loader.h
 * @brief Load and strictly validate Flow scientific settings from YAML.
 */
#ifndef FLOW_CONFIG_FLOW_CONFIG_LOADER_H
#define FLOW_CONFIG_FLOW_CONFIG_LOADER_H

#include "flow/config/flow_config.h"

#include <filesystem>

namespace flow {

/**
 * @brief Read and validate a complete Flow configuration file.
 *
 * No HBT configuration or particle selection is accessed. Unknown,
 * duplicate, or missing YAML keys cause errors. n=1..4 and the single-particle
 * Fourier-magnitude estimator are fixed by the agreed Flow design.
 *
 * @throws std::runtime_error for file, YAML structure, or value failures.
 */
FlowConfig load_flow_config(const std::filesystem::path& path);

}  // namespace flow

#endif  // FLOW_CONFIG_FLOW_CONFIG_LOADER_H
