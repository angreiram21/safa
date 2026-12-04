/** @file eccentricities_csv_writer.h @brief Eccentricities CSV production output. */
#ifndef ECCENTRICITIES_OUTPUT_ECCENTRICITIES_CSV_WRITER_H
#define ECCENTRICITIES_OUTPUT_ECCENTRICITIES_CSV_WRITER_H
#include "eccentricities/processing/eccentricities_run.h"
#include <filesystem>
namespace eccentricities {
/**
 * @brief Write approved per-event and per-entropy-bin CSV files.
 *
 * Refuses to publish incomplete results while the run-level handling of
 * invalid Hydro input is not yet decided. Files are written below
 * output_root/eccentricities, without modifying the HBT hierarchy.
 */
void write_eccentricities_csv(const EccentricitiesRunResults& results,
                              const std::filesystem::path& output_root);
}
#endif
