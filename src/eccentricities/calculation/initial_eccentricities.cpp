/** @file initial_eccentricities.cpp @brief vHLLE tau0 entropy/eccentricity integral. */
#include "eccentricities/calculation/initial_eccentricities.h"
#include "eccentricities/entropy_bins.h"

#include <array>
#include <cmath>
#include <complex>
#include <fstream>
#include <limits>
#include <sstream>
#include <string>

namespace eccentricities {
namespace {
struct Grid {
    int nx{0}, ny{0}, nz{0};
    double xmin{0.0}, xmax{0.0}, ymin{0.0}, ymax{0.0};
    double etamin{0.0}, etamax{0.0};
    bool has_nx{false}, has_ny{false}, has_nz{false};
    bool has_xmin{false}, has_xmax{false}, has_ymin{false}, has_ymax{false};
    bool has_etamin{false}, has_etamax{false};
};

bool read_grid(const std::filesystem::path& path, Grid& g, std::string& why) {
    std::ifstream input(path);
    if (!input) { why = "cannot open Hydro grid metadata: " + path.string(); return false; }
    std::string line;
    while (std::getline(input, line)) {
        std::istringstream stream(line);
        std::string name, equals, field;
        if (!(stream >> name >> equals >> field) || equals != "=") continue;
        try {
            std::size_t used = 0;
            auto parse_double = [&] {
                const double value = std::stod(field, &used);
                if (used != field.size() || !std::isfinite(value))
                    throw std::invalid_argument("invalid value");
                return value;
            };
            auto parse_int = [&] {
                const int value = std::stoi(field, &used);
                if (used != field.size()) throw std::invalid_argument("invalid size");
                return value;
            };
            if (name == "nx") { g.nx = parse_int(); g.has_nx = true; }
            else if (name == "ny") { g.ny = parse_int(); g.has_ny = true; }
            else if (name == "nz") { g.nz = parse_int(); g.has_nz = true; }
            else if (name == "xmin") { g.xmin = parse_double(); g.has_xmin = true; }
            else if (name == "xmax") { g.xmax = parse_double(); g.has_xmax = true; }
            else if (name == "ymin") { g.ymin = parse_double(); g.has_ymin = true; }
            else if (name == "ymax") { g.ymax = parse_double(); g.has_ymax = true; }
            else if (name == "etamin") { g.etamin = parse_double(); g.has_etamin = true; }
            else if (name == "etamax") { g.etamax = parse_double(); g.has_etamax = true; }
        } catch (const std::exception&) {
            why = "invalid Hydro grid entry '" + name + "' in " + path.string();
            return false;
        }
    }
    if (!(g.has_nx && g.has_ny && g.has_nz && g.has_xmin && g.has_xmax &&
          g.has_ymin && g.has_ymax && g.has_etamin && g.has_etamax) ||
        g.nx < 2 || g.ny < 2 || g.nz < 2 ||
        !(g.xmax > g.xmin && g.ymax > g.ymin && g.etamax > g.etamin)) {
        why = "incomplete or invalid Hydro grid metadata: " + path.string();
        return false;
    }
    return true;
}

// The exact column order of vHLLE's initial out3D.dat.
struct Cell {
    double tau{}, x{}, y{}, eta{}, vx{}, vy{}, Y{}, e{}, nb{}, T{}, mub{}, p{}, srf{};
};

bool read_cell(const std::string& line, Cell& c) {
    std::istringstream stream(line);
    if (!(stream >> c.tau >> c.x >> c.y >> c.eta >> c.vx >> c.vy >> c.Y
          >> c.e >> c.nb >> c.T >> c.mub >> c.p >> c.srf)) return false;
    std::string extra;
    if (stream >> extra) return false;
    const std::array<double, 13> fields{{c.tau, c.x, c.y, c.eta, c.vx,
        c.vy, c.Y, c.e, c.nb, c.T, c.mub, c.p, c.srf}};
    for (const double value : fields)
        if (!std::isfinite(value)) return false;
    return true;
}
}  // namespace

InitialEccentricities analyze_initial_eccentricities(
    const std::filesystem::path& grid_terminal_output,
    const std::filesystem::path& out3d_path,
    double eta_abs_max) {
    InitialEccentricities result;
    if (!std::isfinite(eta_abs_max) || eta_abs_max < 0.0) {
        result.diagnostic = "eta_abs_max must be finite and nonnegative";
        return result;
    }
    Grid grid;
    if (!read_grid(grid_terminal_output, grid, result.diagnostic)) return result;
    const double volume = ((grid.xmax-grid.xmin)/(grid.nx-1)) *
                          ((grid.ymax-grid.ymin)/(grid.ny-1)) *
                          ((grid.etamax-grid.etamin)/(grid.nz-1));
    if (!std::isfinite(volume) || volume <= 0.0) {
        result.diagnostic = "invalid Hydro cell volume";
        return result;
    }
    std::ifstream input(out3d_path);
    if (!input) {
        result.diagnostic = "cannot open initial 3D snapshot: " + out3d_path.string();
        return result;
    }

    double s_rf_sum = 0.0;
    double s_lf_sum = 0.0;
    std::array<double, 4> radius_sum{};
    std::array<std::complex<double>, 4> numerator{};
    bool tau0_seen = false;
    std::string line;
    std::size_t line_number = 0;
    while (std::getline(input, line)) {
        ++line_number;
        if (line.empty() || line[0] == '#') continue;
        Cell c;
        if (!read_cell(line, c)) {
            result.diagnostic = "invalid 13-column out3D record at line " +
                std::to_string(line_number) + " in " + out3d_path.string();
            return result;
        }
        if (!tau0_seen) { result.tau0 = c.tau; tau0_seen = true; }
        // Identical initial-slice stopping convention to the original code.
        if (c.tau > result.tau0) break;
        if (!included_in_eta_window(c.eta, eta_abs_max)) continue;

        const double vz = std::tanh(c.Y);
        const double one_over_gamma_squared = 1.0 - c.vx*c.vx - c.vy*c.vy - vz*vz;
        if (!(one_over_gamma_squared > 0.0) || !std::isfinite(one_over_gamma_squared)) {
            result.diagnostic = "invalid fluid velocity at line " + std::to_string(line_number);
            return result;
        }
        const double gamma = 1.0 / std::sqrt(one_over_gamma_squared);
        const double radius2 = c.x*c.x + c.y*c.y;
        const double radius = std::sqrt(radius2);
        const double phi = std::atan2(c.y, c.x);
        const double rest_weight = c.srf*result.tau0;
        const double eps_weight = gamma*rest_weight;

        ++result.cells_in_eta_window;
        s_rf_sum += rest_weight;
        s_lf_sum += result.tau0*c.srf*gamma*
            (std::cosh(c.eta) - vz*std::sinh(c.eta));
        const std::array<double, 4> powers{{radius, radius2, radius*radius2, radius2*radius2}};
        for (int n = 1; n <= 4; ++n) {
            const std::size_t index = static_cast<std::size_t>(n-1);
            const double factor = powers[index]*eps_weight;
            radius_sum[index] += factor;
            // Preserve the exact trigonometric definition of the source program.
            numerator[index] += std::complex<double>(
                std::cos(static_cast<double>(n)*phi),
                std::sin(static_cast<double>(n)*phi)) * factor;
        }
    }
    if (input.bad()) {
        result.diagnostic = "I/O failure reading " + out3d_path.string();
        return result;
    }
    if (!tau0_seen || result.cells_in_eta_window == 0 || s_rf_sum == 0.0) {
        result.diagnostic = "missing initial slice or zero entropy normalization";
        return result;
    }
    for (std::size_t n = 0; n < 4; ++n) {
        // The original code scales numerator and denominator by the same cell
        // volume before division; division here is algebraically equivalent.
        if (radius_sum[n] == 0.0 || !std::isfinite(radius_sum[n])) {
            result.diagnostic = "invalid radial normalization for epsilon_" +
                std::to_string(n+1);
            return result;
        }
        result.epsilon[n] = std::abs(numerator[n] / radius_sum[n]);
        if (!std::isfinite(result.epsilon[n])) {
            result.diagnostic = "non-finite epsilon_" + std::to_string(n+1);
            return result;
        }
    }
    result.s_lf = s_lf_sum*volume;
    if (!std::isfinite(result.s_lf)) {
        result.diagnostic = "non-finite initial S_lf";
        return result;
    }
    result.valid = true;
    return result;
}

InitialEccentricities analyze_hydrodynamic_event(
    const std::filesystem::path& outer_event_directory,
    double eta_abs_max) {
    return analyze_initial_eccentricities(
        outer_event_directory / "Hydro" / "Terminal_Output.txt",
        outer_event_directory / "Hydro" / "out3D.dat", eta_abs_max);
}
}  // namespace eccentricities
