/** @file flow_csv_writer.h @brief Flow-only filesystem output. */
#ifndef SAFA_FLOW_OUTPUT_FLOW_CSV_WRITER_H
#define SAFA_FLOW_OUTPUT_FLOW_CSV_WRITER_H
#include "flow/processing/flow_results.h"
#include <filesystem>
namespace flow {
void write_flow_csv(const FlowRunResults& results,
                    const std::filesystem::path& output_root);
}
#endif
