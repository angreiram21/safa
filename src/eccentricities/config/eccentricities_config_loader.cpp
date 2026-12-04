/** @file eccentricities_config_loader.cpp @brief Strict absolute entropy configuration. */
#include "eccentricities/config/eccentricities_config_loader.h"
#include <yaml-cpp/yaml.h>
#include <cmath>
#include <set>
#include <stdexcept>
#include <string>
namespace eccentricities {
namespace {
YAML::Node mapping(const YAML::Node& node, const std::set<std::string>& required,
                   const std::string& name) {
    if (!node.IsMap()) throw std::runtime_error(name + " must be a mapping");
    std::set<std::string> seen;
    for (const auto& item : node) {
        if (!item.first.IsScalar()) throw std::runtime_error(name + " has a non-scalar key");
        const std::string key = item.first.Scalar();
        if (!required.count(key)) throw std::runtime_error(name + " has unknown key '" + key + "'");
        if (!seen.insert(key).second) throw std::runtime_error(name + " has duplicate key '" + key + "'");
    }
    for (const auto& key : required)
        if (!seen.count(key)) throw std::runtime_error(name + " is missing key '" + key + "'");
    return node;
}
double number(const YAML::Node& node, const std::string& key) {
    if (!node.IsScalar()) throw std::runtime_error(key + " must be a finite number");
    try {
        const double v = node.as<double>();
        if (std::isfinite(v)) return v;
    } catch (const YAML::Exception&) {}
    throw std::runtime_error(key + " must be a finite number");
}
}
EccentricitiesConfig load_eccentricities_config(const std::filesystem::path& path) {
    YAML::Node doc;
    try { doc = YAML::LoadFile(path.string()); }
    catch (const YAML::Exception& e) { throw std::runtime_error(
        "failed to load Eccentricities config '"+path.string()+"': "+e.what()); }
    mapping(doc, {"eccentricities"}, "Eccentricities root");
    const auto cfg = mapping(doc["eccentricities"],
        {"eta_abs_max", "entropy_s_min", "entropy_s_max", "entropy_bin_width"},
        "eccentricities");
    EccentricitiesConfig c{number(cfg["eta_abs_max"],"eta_abs_max"),
        number(cfg["entropy_s_min"],"entropy_s_min"),
        number(cfg["entropy_s_max"],"entropy_s_max"),
        number(cfg["entropy_bin_width"],"entropy_bin_width")};
    if (c.eta_abs_max < 0) throw std::runtime_error("eta_abs_max must be >= 0");
    if (!(c.entropy_s_max > c.entropy_s_min))
        throw std::runtime_error("entropy_s_max must be > entropy_s_min");
    if (!(c.entropy_bin_width > 0)) throw std::runtime_error("entropy_bin_width must be > 0");
    return c;
}
}
