#ifndef ECCENTRICITIES_CONFIG_ECCENTRICITIES_CONFIG_LOADER_H
#define ECCENTRICITIES_CONFIG_ECCENTRICITIES_CONFIG_LOADER_H
#include "eccentricities/config/eccentricities_config.h"
#include <filesystem>
namespace eccentricities {
EccentricitiesConfig load_eccentricities_config(const std::filesystem::path& path);
}
#endif
