/** @file console_progress_bar_test.cpp
 *  @brief Regression tests for independent HBT, Flow, and Eccentricities progress.
 */
#include "app/console_progress_bar.h"

#include <cstdlib>
#include <iostream>
#include <sstream>
#include <string>

namespace {

bool require(bool condition, const char* message) {
    if (!condition) {
        std::cerr << "console_progress_bar_test: " << message << '\n';
    }
    return condition;
}

bool hbt_only_preserves_existing_log() {
    std::ostringstream log;
    app::ConsoleProgressBar display(log, false, 80U);
    // Legacy callers do not need to configure the modules explicitly.
    display.begin(1U, 2U);
    display.subevent_completed(1U, 1U, 1U);
    display.subevent_completed(2U, 1U, 2U);
    display.begin_postprocessing();
    display.analysis_complete();
    display.begin_output();
    display.finish();
    const std::string value = log.str();
    return require(value.find("HBT progress: 100% (2/2 subevents)") != std::string::npos,
                   "HBT-only progress missing") &&
        require(value.find("Flow") == std::string::npos &&
                value.find("Eccentricities") == std::string::npos,
                "disabled modules appeared in HBT-only output") &&
        require(value.find("HBT stage: complete") != std::string::npos,
                "HBT-only completion stage missing");
}

bool flow_and_eccentricities_have_separate_units() {
    std::ostringstream log;
    app::ConsoleProgressBar display(log, false, 80U);
    display.configure_modules(false, true, true);
    display.begin(2U, 6U);
    display.eccentricities_event_completed(1U, 1U);
    display.eccentricities_event_completed(2U, 2U);
    display.subevent_completed(1U, 1U, 1U);
    display.subevent_completed(6U, 2U, 3U);
    display.begin_postprocessing();
    display.analysis_complete();
    display.begin_output();
    display.finish();
    const std::string value = log.str();
    return require(value.find("Eccentricities progress: 100% (2/2 events)") !=
                       std::string::npos, "Eccentricities should count events") &&
        require(value.find("Flow progress: 100% (6/6 subevents)") !=
                       std::string::npos, "Flow should count subevents") &&
        require(value.find("HBT") == std::string::npos,
                "disabled HBT appeared in Flow-only output") &&
        require(value.find("Eccentricities stage: post-sample") == std::string::npos,
                "Eccentricities incorrectly reported HBT postprocessing");
}

bool combined_modules_have_independent_bars() {
    std::ostringstream display_output;
    app::ConsoleProgressBar display(display_output, true, 64U);
    display.configure_modules(true, true, true);
    display.begin(2U, 4U);
    std::string value = display_output.str();
    if (!require(value.find("Eccentricities [") != std::string::npos &&
                 value.find("Flow [") != std::string::npos &&
                 value.find("HBT [") != std::string::npos,
                 "three independent bars missing")) return false;
    display.eccentricities_event_completed(2U, 2U);
    value = display_output.str();
    if (!require(value.find("Eccentricities [") != std::string::npos &&
                 value.find("] 100.0%") != std::string::npos,
                 "completed Eccentricities bar missing")) return false;
    display.subevent_completed(2U, 1U, 2U);
    value = display_output.str();
    return require(value.find("Flow [") != std::string::npos &&
                   value.find("HBT [") != std::string::npos &&
                   value.find("]  50.0%") != std::string::npos,
                   "combined subevent progress missing");
}

bool narrow_terminal_remains_bounded() {
    std::ostringstream log;
    app::ConsoleProgressBar display(log, true, 14U);
    display.configure_modules(true, true, true);
    display.begin(1U, 2U);
    // Only check the initial render: redraw sequences are control codes.
    std::string text = log.str();
    const auto start = text.find("\033[92m");
    if (!require(start != std::string::npos, "expected terminal color")) return false;
    text.erase(start, 5U);
    const auto reset = text.find("\033[0m");
    if (reset != std::string::npos) text.erase(reset, 4U);
    std::istringstream lines(text);
    std::string line;
    while (std::getline(lines, line)) {
        if (!require(line.size() <= 14U, "progress exceeds 14-column terminal")) {
            return false;
        }
    }
    return true;
}

}  // namespace

int main() {
    if (!hbt_only_preserves_existing_log()) return EXIT_FAILURE;
    if (!flow_and_eccentricities_have_separate_units()) return EXIT_FAILURE;
    if (!combined_modules_have_independent_bars()) return EXIT_FAILURE;
    if (!narrow_terminal_remains_bounded()) return EXIT_FAILURE;
    return EXIT_SUCCESS;
}
