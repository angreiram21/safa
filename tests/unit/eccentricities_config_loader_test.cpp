#include "eccentricities/config/eccentricities_config_loader.h"
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
int main() {
    const std::filesystem::path p="eccentricities_config_loader_test.yaml";
    auto write=[&](const std::string& s){std::ofstream f(p); f<<s;};
    const std::string valid=R"(eccentricities:
  eta_abs_max: 0.5
  entropy_s_min: 0
  entropy_s_max: 20000
  entropy_bin_width: 100
)";
    bool ok=true;
    write(valid);
    try {const auto c=eccentricities::load_eccentricities_config(p);
         ok=c.eta_abs_max==0.5 && c.entropy_bin_width==100;}
    catch(const std::exception& e){std::cerr<<e.what()<<'\n';ok=false;}
    const std::string invalid=R"(eccentricities:
  eta_abs_max: 0.5
  entropy_s_min: 20000
  entropy_s_max: 10000
  entropy_bin_width: 100
)";
    write(invalid);
    try {static_cast<void>(eccentricities::load_eccentricities_config(p)); ok=false;}
    catch(const std::runtime_error&) {}
    std::error_code ec;std::filesystem::remove(p,ec);
    return ok?EXIT_SUCCESS:EXIT_FAILURE;
}
