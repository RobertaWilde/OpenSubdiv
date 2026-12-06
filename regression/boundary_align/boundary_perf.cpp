//  Performance gate for the boundary-alignment table + evaluator:
//  a regular grid with (999+1)^2 = 1,000,000 control vertices is classified
//  into the vertex/type/weight/adjacency table and then evaluated once.
//  The acceptance threshold is a single evaluation <= 3.0 s (Release build).
//
#include "boundary_fixtures.h"

#include <opensubdiv/boundaryalign/boundaryAlign.h>

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <string>

using namespace OpenSubdiv::BoundaryAlign;
using namespace boundary_align_test;

namespace {

double
ElapsedSeconds(std::chrono::steady_clock::time_point start,
               std::chrono::steady_clock::time_point stop) {
    return std::chrono::duration<double>(stop - start).count();
}

} // namespace

int main(int argc, char ** argv) {
    int side = 999; // (side+1)^2 control vertices -> 1,000,000
    double thresholdSeconds = 3.0;

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--help" || arg == "-h") {
            std::printf("usage: boundary_perf [--side N] [--threshold SECONDS]\n");
            std::printf("  default: side=999 (1,000,000 control vertices), "
                        "threshold=3.0s per evaluation\n");
            return 0;
        } else if (arg == "--version" || arg == "-v") {
            std::printf("boundary_perf 1.0\n");
            return 0;
        } else if (arg == "--side" && i + 1 < argc) {
            side = std::atoi(argv[++i]);
        } else if (arg == "--threshold" && i + 1 < argc) {
            thresholdSeconds = std::atof(argv[++i]);
        }
    }

    MeshBuilder mesh = MakePerfGrid(side);
    MeshInput input = mesh.Input();
    int const controlPoints = input.numVertices;
    std::printf("boundary_perf: grid side=%d control_points=%d faces=%d\n",
                side, controlPoints, input.numFaces);

    AlignmentPolicy policy = AlignmentPolicy::DccAligned();

    // Phase 1: classification into the mandatory table (before evaluation).
    auto classifyStart = std::chrono::steady_clock::now();
    ClassificationReport report;
    std::unique_ptr<VertexRuleTable> table =
        VertexRuleTable::Classify(input, policy, &report);
    auto classifyStop = std::chrono::steady_clock::now();
    if (!table) {
        std::printf("PERF FAIL: classification returned null\n");
        return 2;
    }
    double classifySeconds = ElapsedSeconds(classifyStart, classifyStop);
    std::printf("classify: %.3f s | %s\n", classifySeconds, report.Summary().c_str());
    std::printf("table rows=%d edges=%d neighbor_entries=%zu\n",
                table->NumVertices(), table->NumEdges(),
                table->NeighborData().size());

    // Phase 2: one evaluation (the gated metric).  Time the full call including
    // output allocation; run it once exactly as the requirement states.
    RefinedPositions output;
    std::string error;
    auto evalStart = std::chrono::steady_clock::now();
    bool ok = BoundaryEvaluator::EvaluateDouble(*table, input.positionsDouble,
                                                output, &error);
    auto evalStop = std::chrono::steady_clock::now();
    double evaluateSeconds = ElapsedSeconds(evalStart, evalStop);
    if (!ok) {
        std::printf("PERF FAIL: evaluation error: %s\n", error.c_str());
        return 2;
    }

    // Checksum to keep the result live and sanity-check output size.
    double checksum = 0.0;
    for (double value : output.vertex) {
        checksum += value;
    }
    int outputPoints = output.NumVertexPoints() + output.NumFacePoints() +
                       output.NumEdgePoints();

    double controlPointsPerSecond =
        static_cast<double>(controlPoints) / evaluateSeconds;
    std::printf("evaluate(1x): %.3f s (threshold %.1f s) | output_points=%d "
                "(vertex=%d face=%d edge=%d) | %.0f control-points/s | checksum=%.1f\n",
                evaluateSeconds, thresholdSeconds, outputPoints,
                output.NumVertexPoints(), output.NumFacePoints(),
                output.NumEdgePoints(), controlPointsPerSecond, checksum);

    bool passed = evaluateSeconds <= thresholdSeconds;
    std::printf("PERF %s: one evaluation of %d control points took %.3f s "
                "(limit %.1f s)\n",
                passed ? "PASS" : "FAIL", controlPoints, evaluateSeconds,
                thresholdSeconds);
    return passed ? 0 : 1;
}
