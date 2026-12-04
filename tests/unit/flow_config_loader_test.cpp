#include "flow/config/flow_config_loader.h"
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
int main() {
    const std::filesystem::path p="flow_config_loader_test.yaml";
    auto write=[&](const std::string& s) {std::ofstream f(p); f<<s;};
    const std::string valid=R"(flow_reference_particles:
  charge: charged
  longitudinal_variable: pseudorapidity
  longitudinal_abs_max: 0.8
  pt_min_gev: 0.2
  pt_max_gev: 3.0
)";
    bool ok=true;
    write(valid);
    try { const auto c=flow::load_flow_config(p);
          ok=c.charge==flow::ChargeSelection::Charged && c.pt_min_gev==0.2; }
    catch(const std::exception& e) {std::cerr<<e.what()<<'\n';ok=false;}
    write(valid+"method: two_particle_cumulant\n");
    try { static_cast<void>(flow::load_flow_config(p)); ok=false; }
    catch(const std::runtime_error&) {}
    write(R"(flow_reference_particles:
  charge: neutral
  longitudinal_variable: rapidity
  longitudinal_abs_max: 0.5
  pt_min_gev: 0.0
  pt_max_gev: 1.5
)");
    try { const auto c=flow::load_flow_config(p);
          ok=ok && c.charge==flow::ChargeSelection::Neutral; }
    catch(const std::exception&) {ok=false;}
    std::error_code ec;std::filesystem::remove(p,ec);
    return ok?EXIT_SUCCESS:EXIT_FAILURE;
}
