#include "eccentricities/entropy_bins.h"
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <vector>
int main() {
    using namespace eccentricities;
    const auto bins=make_entropy_bins(0.0,500.0,100.0);
    bool ok=bins.size()==5U;
    auto check=[&](double s, std::size_t i) {
        const auto n=classify_entropy(s,bins);
        if (!n || n.value()!=i) ok=false;
    };
    check(0.0,0); check(99.99,0); check(100.0,1);
    check(200.0,2); check(400.0,4); check(500.0,4);
    if (classify_entropy(-0.01,bins) || classify_entropy(500.01,bins)) ok=false;
    if (classify_entropy(std::numeric_limits<double>::quiet_NaN(),bins)) ok=false;
    if (!included_in_eta_window(-0.5,0.5) ||
        !included_in_eta_window(0.5,0.5) ||
        included_in_eta_window(0.5001,0.5)) ok=false;
    const auto overhang=make_entropy_bins(0,250,100);
    if (overhang.size()!=3 || overhang.back().high!=300.0 ||
        classify_entropy(300.0,overhang)!=2U ||
        classify_entropy(300.01,overhang)) ok=false;
    try { make_entropy_bins(0,10,0); ok=false; } catch(const std::invalid_argument&) {}
    if (!ok) std::cerr<<"eccentricities_bins_test failed\n";
    return ok?EXIT_SUCCESS:EXIT_FAILURE;
}
