/** @file flow_config_loader.cpp @brief Strict parser for agreed Flow acceptance cuts. */
#include "flow/config/flow_config_loader.h"
#include <yaml-cpp/yaml.h>
#include <cmath>
#include <set>
#include <stdexcept>
#include <string>

namespace flow {
namespace {
YAML::Node mapping(const YAML::Node& node,
                   const std::set<std::string>& keys,
                   const std::string& location) {
    if (!node.IsMap()) throw std::runtime_error(location + " must be a mapping");
    std::set<std::string> seen;
    for (const auto& item : node) {
        if (!item.first.IsScalar()) throw std::runtime_error(location + " has a non-scalar key");
        const std::string key = item.first.Scalar();
        if (!keys.count(key)) throw std::runtime_error(location + " has unknown key '" + key + "'");
        if (!seen.insert(key).second) throw std::runtime_error(location + " has duplicate key '" + key + "'");
    }
    for (const auto& key : keys)
        if (!seen.count(key)) throw std::runtime_error(location + " is missing key '" + key + "'");
    return node;
}
std::string token(const YAML::Node& value, const std::string& key) {
    if (!value.IsScalar()) throw std::runtime_error(key + " must be scalar");
    return value.Scalar();
}
double finite_real(const YAML::Node& node, const std::string& name) {
    token(node,name);
    try {
        const double v = node.as<double>();
        if (std::isfinite(v)) return v;
    } catch (const YAML::Exception&) {}
    throw std::runtime_error(name + " must be a finite real number");
}
} // namespace
FlowConfig load_flow_config(const std::filesystem::path& path) {
    YAML::Node doc;
    try { doc = YAML::LoadFile(path.string()); }
    catch (const YAML::Exception& e) { throw std::runtime_error(
        "failed to load Flow config '" + path.string() + "': " + e.what()); }
    mapping(doc, {"flow_reference_particles"}, "Flow root");
    const auto p = mapping(doc["flow_reference_particles"],
        {"charge", "longitudinal_variable", "longitudinal_abs_max",
         "pt_min_gev", "pt_max_gev"}, "flow_reference_particles");
    const auto ch = token(p["charge"],"charge");
    ChargeSelection charge;
    if (ch=="charged") charge=ChargeSelection::Charged;
    else if (ch=="neutral") charge=ChargeSelection::Neutral;
    else if (ch=="all") charge=ChargeSelection::All;
    else throw std::runtime_error("charge must be charged, neutral, or all");
    const auto lv = token(p["longitudinal_variable"],"longitudinal_variable");
    LongitudinalVariable longitudinal;
    if (lv=="rapidity") longitudinal=LongitudinalVariable::Rapidity;
    else if (lv=="pseudorapidity") longitudinal=LongitudinalVariable::Pseudorapidity;
    else throw std::runtime_error("longitudinal_variable must be rapidity or pseudorapidity");
    const double limit = finite_real(p["longitudinal_abs_max"],"longitudinal_abs_max");
    const double min = finite_real(p["pt_min_gev"],"pt_min_gev");
    const double max = finite_real(p["pt_max_gev"],"pt_max_gev");
    if (!(limit>0.0)) throw std::runtime_error("longitudinal_abs_max must be positive");
    if (!(min>=0.0 && max>min)) throw std::runtime_error("requires 0 <= pt_min_gev < pt_max_gev");
    return {charge,longitudinal,limit,min,max};
}
} // namespace flow
