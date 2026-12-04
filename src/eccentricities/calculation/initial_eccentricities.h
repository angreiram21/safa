/**
 * @file initial_eccentricities.h
 * @brief Read the initial vHLLE 3D snapshot and reproduce the source analysis.
 *
 * No SMASH subevents are accessed. The caller owns the decision on how to
 * handle an invalid input event; this reader only returns a diagnostic.
 */
#ifndef ECCENTRICITIES_CALCULATION_INITIAL_ECCENTRICITIES_H
#define ECCENTRICITIES_CALCULATION_INITIAL_ECCENTRICITIES_H

#include <array>
#include <cstddef>
#include <filesystem>
#include <string>

namespace eccentricities {

struct InitialEccentricities {
    bool valid{false};
    std::string diagnostic{};
    double tau0{0.0};
    double s_lf{0.0};
    std::array<double, 4> epsilon{};  // epsilon_1, ..., epsilon_4
    std::size_t cells_in_eta_window{0};
};

/**
 * @brief Integrate S_lf and |E_n| from the first proper-time slice in out3D.
 *
 * The grid spacing comes from Hydro/Terminal_Output.txt. This reproduces the
 * integration definitions of vhlle-fluidization-analysis/src/main.cpp:
 *  - all four harmonics use tau0 * s_rf * gamma * r^n,
 *  - S_lf uses tau0 * s_rf * gamma * (cosh(eta_s)-v_z*sinh(eta_s)),
 *  - v_z=tanh(Y), where Y is the longitudinal fluid rapidity,
 *  - |eta_s|<=eta_abs_max, including both endpoints,
 *  - the cell volume factor is dx*dy*deta.
 *
 * A bad input produces valid=false plus a diagnostic. The caller must decide
 * whether that invalid event is fatal or recoverable; no policy is assumed.
 */
InitialEccentricities analyze_initial_eccentricities(
    const std::filesystem::path& grid_terminal_output,
    const std::filesystem::path& out3d_path,
    double eta_abs_max);

/** @brief Convenience entry point, using the agreed paths per outer event. */
InitialEccentricities analyze_hydrodynamic_event(
    const std::filesystem::path& outer_event_directory,
    double eta_abs_max);

}  // namespace eccentricities
#endif
