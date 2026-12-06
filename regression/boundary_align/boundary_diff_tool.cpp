//  osd_boundary_diff -- boundary rule alignment and difference comparison CLI.
//
//  For each mandated boundary scenario it:
//    1. builds the mandatory vertex/type/weight/adjacency table and classifies
//       before evaluation;
//    2. evaluates the OpenSubdiv-compatible EDGE_ONLY / EDGE_AND_CORNER profiles
//       with the table-driven evaluator;
//    3. evaluates the same meshes with the real Far::TopologyRefiner pipeline as
//       the reference;
//    4. reports the cross-implementation difference and the DCC-aligned vs
//       OpenSubdiv-default alignment delta, plus seam gaps and conflicts.
//
#include "boundary_fixtures.h"
#include "osd_reference.h"

#include <opensubdiv/boundaryalign/boundaryAlign.h>

#include <cstdio>
#include <string>

using namespace OpenSubdiv::BoundaryAlign;
using namespace boundary_align_test;

namespace {

int g_failures = 0;

void ExpectPass(bool condition, char const * message) {
    if (!condition) {
        ++g_failures;
        std::printf("  [VERIFY FAIL] %s\n", message);
    }
}

RefinedPositions EvaluatePolicy(MeshBuilder const & builder,
                               AlignmentPolicy const & policy,
                               std::unique_ptr<VertexRuleTable> * tableOut = nullptr,
                               ClassificationReport * reportOut = nullptr) {
    MeshInput mesh = builder.Input();
    ClassificationReport report;
    std::unique_ptr<VertexRuleTable> table =
        VertexRuleTable::Classify(mesh, policy, reportOut ? reportOut : &report);
    RefinedPositions output;
    if (table) {
        std::string error;
        BoundaryEvaluator::EvaluateDouble(*table, mesh.positionsDouble, output, &error);
    }
    if (tableOut) {
        *tableOut = std::move(table);
    }
    return output;
}

void PrintReport(char const * title, DiffReport const & report) {
    (void) title; // callers print the scenario/section header themselves
    std::printf("  %s\n", report.ToText().c_str());
}

/// Run one mesh through both OSD-compatible profiles and the Far reference.
void CompareScenario(char const * name, MeshBuilder const & builder,
                     double crossTolerance = 3e-5) {
    std::printf("\n============================================================\n");
    std::printf("Scenario: %s\n", name);
    std::printf("============================================================\n");

    MeshInput mesh = builder.Input();

    ClassificationReport dccReport;
    std::unique_ptr<VertexRuleTable> dccTable;
    RefinedPositions dccOutput =
        EvaluatePolicy(builder, AlignmentPolicy::DccAligned(), &dccTable, &dccReport);
    std::printf("DCC table: %s\n", dccReport.Summary().c_str());
    for (ConflictRecord const & conflict : dccReport.conflicts) {
        std::printf("  conflict [v=%d e=%d flags=0x%x w=%.3f] %s\n",
                    conflict.vertex, conflict.edge, conflict.kind,
                    conflict.resolvedWeight, conflict.message.c_str());
    }

    ClassificationReport edgeOnlyReport;
    RefinedPositions edgeOnlyOutput =
        EvaluatePolicy(builder, AlignmentPolicy::OsdEdgeOnly(), nullptr, &edgeOnlyReport);

    // Reference: real OpenSubdiv with EDGE_ONLY.
    OsdLevel1Reference osdEdgeOnly;
    bool ok = EvaluateWithOpenSubdiv(
        mesh, OpenSubdiv::Sdc::Options::VTX_BOUNDARY_EDGE_ONLY, osdEdgeOnly);
    ExpectPass(ok, (std::string(name) + ": OSD EDGE_ONLY refiner creation").c_str());
    if (ok) {
        DiffReport cross = BoundaryDiff::ComparePositions(
            osdEdgeOnly.vertexPoints.data(), edgeOnlyOutput.vertex.data(),
            mesh.numVertices, crossTolerance, 4);
        std::printf("[cross] table-engine EDGE_ONLY vs OpenSubdiv Far EDGE_ONLY:\n");
        PrintReport("cross-edge-only", cross);
        ExpectPass(cross.Passed(),
                   (std::string(name) + ": EDGE_ONLY cross-check tolerance").c_str());
    }

    // Reference: real OpenSubdiv with EDGE_AND_CORNER (== DCC aligned profile).
    OsdLevel1Reference osdCorner;
    ok = EvaluateWithOpenSubdiv(
        mesh, OpenSubdiv::Sdc::Options::VTX_BOUNDARY_EDGE_AND_CORNER, osdCorner);
    ExpectPass(ok, (std::string(name) + ": OSD EDGE_AND_CORNER refiner creation").c_str());
    if (ok) {
        DiffReport cross = BoundaryDiff::ComparePositions(
            osdCorner.vertexPoints.data(), dccOutput.vertex.data(),
            mesh.numVertices, crossTolerance, 4);
        std::printf("[cross] DCC-aligned table engine vs OpenSubdiv "
                    "EDGE_AND_CORNER:\n");
        PrintReport("cross-dcc", cross);
        ExpectPass(cross.Passed(),
                   (std::string(name) + ": DCC cross-check tolerance").c_str());

        // The headline alignment difference: OpenSubdiv's common EDGE_ONLY
        // boundary (rounded topological corners) versus the DCC-aligned
        // corner-interpolating result.
        DiffReport delta = BoundaryDiff::ComparePositions(
            osdEdgeOnly.vertexPoints.data(), dccOutput.vertex.data(),
            mesh.numVertices, 1e-9, 8);
        std::printf("[align] DCC-aligned minus OSD EDGE_ONLY (boundary/corner "
                    "alignment delta):\n");
        PrintReport("alignment-delta", delta);
    }
}

void RunSeamScenario() {
    std::printf("\n============================================================\n");
    std::printf("Scenario: duplicated-vertex seam consistency\n");
    std::printf("============================================================\n");
    MeshBuilder builder = MakeSeamGrid();
    MeshInput mesh = builder.Input();

    std::unique_ptr<VertexRuleTable> table;
    ClassificationReport report;
    RefinedPositions output =
        EvaluatePolicy(builder, AlignmentPolicy::DccAligned(), &table, &report);
    std::printf("DCC table: %s\n", report.Summary().c_str());

    double gap = BoundaryDiff::SeamMaxGap(output, mesh.numSeamPairs,
                                          mesh.seamPairs);
    std::printf("seam max evaluated gap = %.3e (threshold 1e-12)\n", gap);
    ExpectPass(gap < 1e-12, "seam sides evaluate identically");

    OsdLevel1Reference osd;
    if (EvaluateWithOpenSubdiv(
            mesh, OpenSubdiv::Sdc::Options::VTX_BOUNDARY_EDGE_AND_CORNER, osd)) {
        DiffReport cross = BoundaryDiff::ComparePositions(
            osd.vertexPoints.data(), output.vertex.data(), mesh.numVertices, 3e-5, 4);
        std::printf("[cross] seam DCC vs OpenSubdiv EDGE_AND_CORNER:\n");
        PrintReport("seam-cross", cross);
        ExpectPass(cross.Passed(), "seam cross-check tolerance");
    }
}

} // namespace

int main(int argc, char ** argv) {
    std::string csvPath;
    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--help" || arg == "-h") {
            std::printf(
                "usage: osd_boundary_diff [--csv PATH]\n"
                "Runs the full-boundary-grid, single-corner, crease-conflict,\n"
                "non-manifold and seam scenarios with OpenSubdiv cross-comparison.\n"
                "  --csv PATH   write the full-grid vertex/type/weight/adjacency "
                "table as CSV\n");
            return 0;
        }
        if (arg == "--version" || arg == "-v") {
            std::printf("osd_boundary_diff 1.0\n");
            return 0;
        }
        if (arg == "--csv" && i + 1 < argc) {
            csvPath = argv[++i];
        }
    }

    std::printf("OpenSubdiv boundary alignment difference comparison\n");

    CompareScenario("full boundary grid (8x8)", MakeFullBoundaryGrid());
    CompareScenario("single corner patch (2x2, one marked corner)",
                    MakeSingleCornerPatch());
    CompareScenario("crease mark conflict", MakeCreaseConflict());
    CompareScenario("non-manifold adjacency (3-face edge + bow-tie)",
                    MakeNonManifold(), 8e-5);
    RunSeamScenario();

    if (!csvPath.empty()) {
        MeshBuilder grid = MakeFullBoundaryGrid();
        std::unique_ptr<VertexRuleTable> table;
        EvaluatePolicy(grid, AlignmentPolicy::DccAligned(), &table);
        if (table && table->WriteCsv(csvPath)) {
            std::printf("\nWrote vertex rule table CSV to %s (%d rows)\n",
                        csvPath.c_str(), table->NumVertices());
        } else {
            std::printf("\nFailed to write CSV to %s\n", csvPath.c_str());
            ++g_failures;
        }
    }

    std::printf("\n============================================================\n");
    if (g_failures == 0) {
        std::printf("boundary diff comparison: all cross-checks passed.\n");
        return 0;
    }
    std::printf("boundary diff comparison: %d verification failure(s).\n", g_failures);
    return 1;
}
