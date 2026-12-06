//  Regression tests for the boundary/corner rule alignment module:
//    - mandatory vertex/type/weight/adjacency table classified before evaluation;
//    - analytic boundary/corner numerics;
//    - cross-validation of OpenSubdiv-compatible profiles against Far;
//    - the four mandated boundary cases: full boundary grid, single corner,
//      crease mark conflict, non-manifold adjacency;
//    - seam consistency and difference reporting.
//
#include "boundary_fixtures.h"
#include "osd_reference.h"

#include <opensubdiv/boundaryalign/boundaryAlign.h>

#include <cmath>
#include <cstdio>
#include <filesystem>
#include <string>
#include <vector>

using namespace OpenSubdiv::BoundaryAlign;
using namespace boundary_align_test;

namespace {

int g_checks = 0;
int g_failures = 0;

void Check(bool condition, char const * expression, char const * file, int line) {
    ++g_checks;
    if (!condition) {
        ++g_failures;
        std::printf("  FAIL %s:%d: %s\n", file, line, expression);
    }
}

#define CHECK(cond) Check((cond), #cond, __FILE__, __LINE__)

bool Near(double actual, double expected, double tolerance = 1e-9) {
    return std::fabs(actual - expected) <= tolerance;
}

bool Near3(double const * point, double x, double y, double z, double tolerance = 1e-9) {
    return Near(point[0], x, tolerance) && Near(point[1], y, tolerance) &&
           Near(point[2], z, tolerance);
}

/// Write a table CSV into the system temp directory so direct test runs do not
/// leave artifacts in the source/working tree.
bool WriteTempCsv(VertexRuleTable const & table, char const * fileName) {
    std::filesystem::path path = std::filesystem::temp_directory_path() / fileName;
    return table.WriteCsv(path.string());
}

/// Classify + evaluate a builder mesh with a policy.
bool RunAligned(MeshBuilder const & builder, AlignmentPolicy const & policy,
                std::unique_ptr<VertexRuleTable> & table,
                RefinedPositions & output,
                ClassificationReport * report = nullptr) {
    MeshInput mesh = builder.Input();
    ClassificationReport local;
    ClassificationReport * reportPtr = report ? report : &local;
    table = VertexRuleTable::Classify(mesh, policy, reportPtr);
    if (!table) {
        std::printf("  classify failed: %s\n", reportPtr->Summary().c_str());
        return false;
    }
    std::string error;
    if (!BoundaryEvaluator::EvaluateDouble(*table, mesh.positionsDouble, output, &error)) {
        std::printf("  evaluate failed: %s\n", error.c_str());
        return false;
    }
    return true;
}

/// Compare my vertex block against the real OpenSubdiv Far evaluation.
DiffReport CrossCheckOsd(MeshBuilder const & builder,
                          AlignmentPolicy const & policy,
                          OpenSubdiv::Sdc::Options::VtxBoundaryInterpolation osdMode,
                          RefinedPositions const & output,
                          double tolerance = 2e-5) {
    (void) policy; // the profile is represented by osdMode for the Far reference
    MeshInput mesh = builder.Input();
    OsdLevel1Reference reference;
    bool ok = EvaluateWithOpenSubdiv(mesh, osdMode, reference);
    CHECK(ok);
    DiffReport report = BoundaryDiff::ComparePositions(
        reference.vertexPoints.data(), output.vertex.data(),
        mesh.numVertices, tolerance, 8);
    std::printf("  OSD cross-check (%s): %s",
                (osdMode == OpenSubdiv::Sdc::Options::VTX_BOUNDARY_EDGE_ONLY)
                    ? "EDGE_ONLY" : "EDGE_AND_CORNER",
                report.ToText().c_str());
    CHECK(report.Passed());
    return report;
}

uint32_t ConflictKinds(ClassificationReport const & report) {
    return report.CombinedConflictFlags();
}

// ---------------------------------------------------------------------------
// Atomic single-quad case: analytic boundary mask + profile equivalence.
// ---------------------------------------------------------------------------
void TestSingleQuadAnalytic() {
    std::printf("[test] single quad analytic boundary/corner rules\n");
    MeshBuilder mesh = MakeSingleQuad();

    // EDGE_ONLY: the four topological corners stay on the smooth boundary curve.
    std::unique_ptr<VertexRuleTable> table;
    RefinedPositions output;
    ClassificationReport report;
    CHECK(RunAligned(mesh, AlignmentPolicy::OsdEdgeOnly(), table, output, &report));

    CHECK(table->NumVertices() == 4);
    CHECK(table->NumEdges() == 4);
    CHECK(table->NumFaces() == 1);
    CHECK(report.kindCounts[static_cast<int>(VertexKind::Boundary)] == 4);
    CHECK(report.kindCounts[static_cast<int>(VertexKind::BoundaryCorner)] == 0);
    for (int v = 0; v < 4; ++v) {
        VertexRow const & row = table->Row(v);
        CHECK(row.kind == VertexKind::Boundary);
        CHECK(row.rule == VertexRule::CreasePair);
        CHECK(row.creaseEdge0 >= 0 && row.creaseEdge1 >= 0);
        CHECK(row.adjacencyCount == 2);
        CHECK(row.weight > 0.999);
    }

    // Analytic values from the 0.75/0.125/0.125 boundary crease mask.
    CHECK(Near3(&output.vertex[0], 0.125, 0.125, 0.0, 1e-12));
    CHECK(Near3(&output.vertex[3 * 3], 0.125, 0.875, 0.0, 1e-12));
    CHECK(Near3(&output.vertex[3 * 2], 0.875, 0.875, 0.0, 1e-12));
    CHECK(Near3(&output.vertex[3 * 1], 0.875, 0.125, 0.0, 1e-12));
    // Face point is the quad centroid.
    CHECK(Near3(&output.face[0], 0.5, 0.5, 0.0, 1e-12));
    // Canonical edge ordering is (0,1),(0,3),(1,2),(2,3); all hard boundary
    // edge children are midpoints.
    int e01 = FindEdge(*table, 0, 1);
    int e03 = FindEdge(*table, 0, 3);
    int e12 = FindEdge(*table, 1, 2);
    int e23 = FindEdge(*table, 2, 3);
    CHECK(e01 == 0 && e03 == 1 && e12 == 2 && e23 == 3);
    CHECK(Near3(&output.edge[3 * e01], 0.5, 0.0, 0.0, 1e-12));
    CHECK(Near3(&output.edge[3 * e03], 0.0, 0.5, 0.0, 1e-12));
    CHECK(Near3(&output.edge[3 * e12], 1.0, 0.5, 0.0, 1e-12));
    CHECK(Near3(&output.edge[3 * e23], 0.5, 1.0, 0.0, 1e-12));

    // The CSV table must carry the vertex/type/weight/adjacency columns.
    std::string csv = table->ToCsv();
    CHECK(csv.find("vertex,type,weight,adjacency") != std::string::npos);
    CHECK(csv.find("0,boundary,1,[1;3]") != std::string::npos);
    CHECK(WriteTempCsv(*table, "boundary_align_single_quad.csv"));

    // My EDGE_ONLY profile must match real OpenSubdiv EDGE_ONLY to float precision.
    CrossCheckOsd(mesh, AlignmentPolicy::OsdEdgeOnly(),
                  OpenSubdiv::Sdc::Options::VTX_BOUNDARY_EDGE_ONLY, output);

    // EDGE_AND_CORNER / DCC: all four corners are pinned to their control points.
    std::unique_ptr<VertexRuleTable> cornerTable;
    RefinedPositions cornerOutput;
    CHECK(RunAligned(mesh, AlignmentPolicy::OsdEdgeAndCorner(), cornerTable, cornerOutput));
    CHECK(cornerTable->Row(0).kind == VertexKind::BoundaryCorner);
    CHECK(cornerTable->Row(0).rule == VertexRule::CornerBlend);
    CHECK(Near3(&cornerOutput.vertex[0], 0.0, 0.0, 0.0, 1e-12));
    CHECK(Near3(&cornerOutput.vertex[3 * 2], 1.0, 1.0, 0.0, 1e-12));
    CrossCheckOsd(mesh, AlignmentPolicy::OsdEdgeAndCorner(),
                  OpenSubdiv::Sdc::Options::VTX_BOUNDARY_EDGE_AND_CORNER, cornerOutput);

    // Difference comparison: DCC pinned corners vs OSD-style smooth boundary.
    DiffReport alignmentDelta = BoundaryDiff::CompareVertexPoints(
        output, cornerOutput, 1e-9, 8);
    std::printf("  alignment delta EDGE_ONLY -> DCC corner-pin:\n%s",
                alignmentDelta.ToText().c_str());
    CHECK(alignmentDelta.exceedTolerance == 4);
    CHECK(Near(alignmentDelta.maxAbs, std::sqrt(0.125 * 0.125 * 2.0), 1e-12));

    // Weighted corner semantics: w=0.5 blends the pinned position with the
    // smooth boundary crease result (0.125,0.125) -> (0.0625,0.0625).
    MeshBuilder weighted = MakeSingleQuad();
    weighted.AddCorner(0, 0.5);
    std::unique_ptr<VertexRuleTable> weightedTable;
    RefinedPositions weightedOutput;
    CHECK(RunAligned(weighted, AlignmentPolicy::OsdEdgeOnly(), weightedTable, weightedOutput));
    CHECK(weightedTable->Row(0).kind == VertexKind::Corner);
    CHECK(Near(weightedTable->Row(0).weight, 0.5, 1e-12));
    CHECK(Near3(&weightedOutput.vertex[0], 0.0625, 0.0625, 0.0, 1e-12));

    // Linear boundary policy pins every boundary parent vertex.
    AlignmentPolicy linearPolicy;
    linearPolicy.boundary = BoundaryInterpolation::Linear;
    std::unique_ptr<VertexRuleTable> linearTable;
    RefinedPositions linearOutput;
    CHECK(RunAligned(mesh, linearPolicy, linearTable, linearOutput));
    CHECK(linearTable->Row(0).rule == VertexRule::LinearPin);
    CHECK(Near3(&linearOutput.vertex[0], 0.0, 0.0, 0.0, 1e-12));
    CHECK(Near3(&linearOutput.vertex[3 * 1], 1.0, 0.0, 0.0, 1e-12));
}

// ---------------------------------------------------------------------------
// Case 1: full boundary grid -- classification counts + OSD equivalence.
// ---------------------------------------------------------------------------
void TestFullBoundaryGrid() {
    std::printf("[test] full boundary grid (8x8 quads)\n");
    MeshBuilder mesh = MakeFullBoundaryGrid();
    MeshInput input = mesh.Input();
    CHECK(input.numVertices == 81);
    CHECK(input.numFaces == 64);

    ClassificationReport report;
    std::unique_ptr<VertexRuleTable> table;
    RefinedPositions output;
    CHECK(RunAligned(mesh, AlignmentPolicy::DccAligned(), table, output, &report));
    std::printf("  %s\n", report.Summary().c_str());

    CHECK(table->NumEdges() == 144);
    CHECK(report.kindCounts[static_cast<int>(VertexKind::Interior)] == 49);
    CHECK(report.kindCounts[static_cast<int>(VertexKind::Boundary)] == 28);
    CHECK(report.kindCounts[static_cast<int>(VertexKind::BoundaryCorner)] == 4);
    CHECK(report.kindCounts[static_cast<int>(VertexKind::Corner)] == 0);
    CHECK(report.kindCounts[static_cast<int>(VertexKind::NonManifold)] == 0);

    int boundaryEdges = 0;
    for (int e = 0; e < table->NumEdges(); ++e) {
        if (table->EdgeIsBoundary(e)) {
            ++boundaryEdges;
        }
    }
    CHECK(boundaryEdges == 32); // perimeter of an 8x8 quad grid

    // Corner ids of the 9x9 vertex grid.
    int cornerIds[4] = {0, 8, 72, 80};
    for (int id : cornerIds) {
        CHECK(table->Row(id).kind == VertexKind::BoundaryCorner);
        CHECK(table->Row(id).adjacencyCount == 2);
    }
    // Row 0 adjacency is exactly the two boundary neighbors 1 and 9.
    int const * neighbors = table->Neighbors(0);
    bool has1 = false, has9 = false;
    for (int i = 0; i < table->Row(0).adjacencyCount; ++i) {
        has1 |= neighbors[i] == 1;
        has9 |= neighbors[i] == 9;
    }
    CHECK(has1 && has9);

    // Straight boundary midpoints stay on the boundary under the smooth rule.
    CHECK(Near3(&output.vertex[3 * 1], 0.125, 0.0, 0.0, 1e-12)); // v1
    CHECK(Near3(&output.vertex[3 * 9], 0.0, 0.125, 0.0, 1e-12));  // left side
    CHECK(Near3(&output.vertex[3 * 73], 0.125, 1.0, 0.0, 1e-12)); // top side
    // DCC pins the four corners.
    CHECK(Near3(&output.vertex[3 * 0], 0.0, 0.0, 0.0, 1e-12));
    CHECK(Near3(&output.vertex[3 * 80], 1.0, 1.0, 0.0, 1e-12));

    CHECK(WriteTempCsv(*table, "boundary_align_grid.csv"));

    // The EDGE_ONLY profile must match real OpenSubdiv on every control vertex.
    std::unique_ptr<VertexRuleTable> osdProfileTable;
    RefinedPositions osdProfileOutput;
    CHECK(RunAligned(mesh, AlignmentPolicy::OsdEdgeOnly(), osdProfileTable,
                    osdProfileOutput));
    CrossCheckOsd(mesh, AlignmentPolicy::OsdEdgeOnly(),
                  OpenSubdiv::Sdc::Options::VTX_BOUNDARY_EDGE_ONLY, osdProfileOutput,
                  3e-5);

    // DCC (corner-interpolating) must match OpenSubdiv EDGE_AND_CORNER.
    CrossCheckOsd(mesh, AlignmentPolicy::DccAligned(),
                  OpenSubdiv::Sdc::Options::VTX_BOUNDARY_EDGE_AND_CORNER, output,
                  3e-5);
}

// ---------------------------------------------------------------------------
// Case 2: a single explicitly weighted corner among smooth boundary vertices.
// ---------------------------------------------------------------------------
void TestSingleCorner() {
    std::printf("[test] single corner point patch\n");
    MeshBuilder mesh = MakeSingleCornerPatch();

    ClassificationReport report;
    std::unique_ptr<VertexRuleTable> table;
    RefinedPositions output;
    // Use EDGE_ONLY so topology alone does not pin the other three corners.
    CHECK(RunAligned(mesh, AlignmentPolicy::OsdEdgeOnly(), table, output, &report));
    std::printf("  %s\n", report.Summary().c_str());

    CHECK(report.kindCounts[static_cast<int>(VertexKind::Corner)] == 1);
    CHECK(table->Row(0).kind == VertexKind::Corner);
    CHECK(Near(table->Row(0).weight, 1.0, 1e-12));
    CHECK(Near3(&output.vertex[0], 0.0, 0.0, 0.0, 1e-12)); // pinned

    // The other three topological corners remain smooth-boundary (rounded).
    CHECK(table->Row(2).kind == VertexKind::Boundary);
    CHECK(table->Row(6).kind == VertexKind::Boundary);
    CHECK(table->Row(8).kind == VertexKind::Boundary);
    // v2 = (1,0): mask .75*(1,0)+.125*(.5,0)+.125*(1,.5) = (.9375,.0625).
    CHECK(Near3(&output.vertex[3 * 2], 0.9375, 0.0625, 0.0, 1e-12));

    // Real OpenSubdiv EDGE_ONLY with the same single corner mark agrees.
    CrossCheckOsd(mesh, AlignmentPolicy::OsdEdgeOnly(),
                  OpenSubdiv::Sdc::Options::VTX_BOUNDARY_EDGE_ONLY, output, 2e-5);

    // Under the DCC profile all four topological corners pin; the delta versus
    // the single-mark EDGE_ONLY evaluation is exactly at vertices 2, 6, 8.
    std::unique_ptr<VertexRuleTable> dccTable;
    RefinedPositions dccOutput;
    CHECK(RunAligned(mesh, AlignmentPolicy::DccAligned(), dccTable, dccOutput));
    DiffReport delta = BoundaryDiff::CompareVertexPoints(output, dccOutput, 1e-9, 8);
    std::printf("  single-corner alignment delta:\n%s", delta.ToText().c_str());
    CHECK(delta.exceedTolerance == 3);
    std::vector<int> changed;
    for (DiffReport::Entry const & entry : delta.worst) {
        if (entry.distance > 1e-6) {
            changed.push_back(entry.index);
        }
    }
    CHECK(changed.size() == 3);
    for (int id : changed) {
        CHECK(id == 2 || id == 6 || id == 8);
    }
    CrossCheckOsd(mesh, AlignmentPolicy::DccAligned(),
                  OpenSubdiv::Sdc::Options::VTX_BOUNDARY_EDGE_AND_CORNER, dccOutput,
                  2e-5);
}

// ---------------------------------------------------------------------------
// Case 3: crease mark conflicts are detected, resolved and evaluated safely.
// ---------------------------------------------------------------------------
void TestCreaseConflict() {
    std::printf("[test] crease mark conflicts\n");
    MeshBuilder mesh = MakeCreaseConflict();

    ClassificationReport report;
    std::unique_ptr<VertexRuleTable> table;
    RefinedPositions output;
    CHECK(RunAligned(mesh, AlignmentPolicy::DccAligned(), table, output, &report));
    std::printf("  %s\n", report.Summary().c_str());
    for (ConflictRecord const & conflict : report.conflicts) {
        std::printf("  conflict kind=0x%x vertex=%d edge=%d resolved=%.3f: %s\n",
                    conflict.kind, conflict.vertex, conflict.edge,
                    conflict.resolvedWeight, conflict.message.c_str());
    }

    uint32_t flags = ConflictKinds(report);
    CHECK((flags & ConflictKind::DuplicateCreaseMismatch) != 0);
    CHECK((flags & ConflictKind::BoundaryCreaseOverride) != 0);
    CHECK((flags & ConflictKind::CornerAndCrease) != 0);
    CHECK((flags & ConflictKind::DuplicateCornerMismatch) != 0);
    CHECK(report.duplicateCreaseMarks == 1);
    CHECK(report.duplicateCornerMarks == 1);

    // Resolved weights: every contested feature ends hard.
    int edge01 = FindEdge(*table, 0, 1);
    int edge12 = FindEdge(*table, 1, 2);
    CHECK(edge01 >= 0 && edge12 >= 0);
    CHECK(Near(table->EdgeSharpness(edge01), kHardSharpness, 1e-9));
    CHECK(Near(table->EdgeSharpness(edge12), kHardSharpness, 1e-9));
    CHECK(table->Row(2).kind == VertexKind::Corner);
    CHECK(Near(table->Row(2).weight, 1.0, 1e-12));
    CHECK(table->Row(6).kind == VertexKind::Corner);
    CHECK(Near(table->Row(6).weight, 1.0, 1e-12));
    // Unmarked topological corners are pinned by the DCC policy.
    CHECK(table->Row(0).kind == VertexKind::BoundaryCorner);
    CHECK(table->Row(8).kind == VertexKind::BoundaryCorner);

    // All outputs finite.
    for (double value : output.vertex) {
        CHECK(std::isfinite(value));
    }

    // Determinism: a second independent classification/evaluation is identical.
    std::unique_ptr<VertexRuleTable> table2;
    RefinedPositions output2;
    CHECK(RunAligned(mesh, AlignmentPolicy::DccAligned(), table2, output2));
    DiffReport deterministic = BoundaryDiff::ComparePositions(
        output.vertex.data(), output2.vertex.data(), mesh.Input().numVertices,
        0.0, 0);
    CHECK(deterministic.maxAbs == 0.0);

    // The resolved configuration matches real OpenSubdiv fed the same marks
    // (duplicate declarations collapse to last/strongest and boundary forcing
    // matches the resolution).
    CrossCheckOsd(mesh, AlignmentPolicy::DccAligned(),
                  OpenSubdiv::Sdc::Options::VTX_BOUNDARY_EDGE_AND_CORNER, output,
                  3e-5);
}

// ---------------------------------------------------------------------------
// Case 4: non-manifold adjacency (3-face edge + bow-tie fan).
// ---------------------------------------------------------------------------
void TestNonManifold() {
    std::printf("[test] non-manifold adjacency\n");
    MeshBuilder mesh = MakeNonManifold();
    MeshInput input = mesh.Input();
    CHECK(input.numVertices == 15);
    CHECK(input.numFaces == 5);

    ClassificationReport report;
    std::unique_ptr<VertexRuleTable> table;
    RefinedPositions output;
    // Validate against OpenSubdiv with the EDGE_ONLY profile so the comparison
    // exercises the shared-edge and fan rules without DCC corner auto-pinning.
    CHECK(RunAligned(mesh, AlignmentPolicy::OsdEdgeOnly(), table, output, &report));
    std::printf("  %s\n", report.Summary().c_str());
    for (ConflictRecord const & conflict : report.conflicts) {
        std::printf("  conflict kind=0x%x vertex=%d edge=%d: %s\n",
                    conflict.kind, conflict.vertex, conflict.edge,
                    conflict.message.c_str());
    }

    CHECK(report.nonManifoldEdges >= 1);
    int sharedEdge = FindEdge(*table, 0, 1);
    CHECK(sharedEdge >= 0);
    CHECK(table->NumEdgeFaces(sharedEdge) == 3);
    CHECK(table->EdgeIsNonManifold(sharedEdge));
    CHECK((report.CombinedConflictFlags() & ConflictKind::NonManifoldFeature) != 0);

    // Shared-edge endpoints and the bow-tie center are classified non-manifold.
    CHECK(table->Row(0).kind == VertexKind::NonManifold);
    CHECK(table->Row(1).kind == VertexKind::NonManifold);
    CHECK(table->Row(8).kind == VertexKind::NonManifold);
    CHECK(table->Row(0).rule == VertexRule::NonManifoldFallback);

    // The shared non-manifold edge refines to its midpoint (0,0,0.5).
    CHECK(Near3(&output.edge[3 * sharedEdge], 0.0, 0.0, 0.5, 1e-12));
    // Non-manifold fallback pins the shared endpoints and bow-tie center.
    CHECK(Near3(&output.vertex[0], 0.0, 0.0, 0.0, 1e-12));
    CHECK(Near3(&output.vertex[3], 0.0, 0.0, 1.0, 1e-12));
    CHECK(Near3(&output.vertex[3 * 8], 5.0, 5.0, 0.0, 1e-12));

    for (double value : output.vertex) {
        CHECK(std::isfinite(value));
    }

    // Cross-validate the whole non-manifold fixture against real OpenSubdiv.
    CrossCheckOsd(mesh, AlignmentPolicy::OsdEdgeOnly(),
                  OpenSubdiv::Sdc::Options::VTX_BOUNDARY_EDGE_ONLY, output,
                  5e-5);

    // The DCC profile must also evaluate the topology safely and deterministically.
    std::unique_ptr<VertexRuleTable> dccTable;
    RefinedPositions dccOutput;
    ClassificationReport dccReport;
    CHECK(RunAligned(mesh, AlignmentPolicy::DccAligned(), dccTable, dccOutput,
                     &dccReport));
    for (double value : dccOutput.vertex) {
        CHECK(std::isfinite(value));
    }
}

// ---------------------------------------------------------------------------
// Seam consistency: coincident duplicated boundary columns must evaluate equal.
// ---------------------------------------------------------------------------
void TestSeamConsistency() {
    std::printf("[test] duplicated-vertex seam consistency\n");
    MeshBuilder mesh = MakeSeamGrid();
    MeshInput input = mesh.Input();
    CHECK(input.numSeamPairs == 3);

    std::unique_ptr<VertexRuleTable> table;
    RefinedPositions output;
    CHECK(RunAligned(mesh, AlignmentPolicy::DccAligned(), table, output));

    double gap = BoundaryDiff::SeamMaxGap(output, input.numSeamPairs,
                                          input.seamPairs);
    std::printf("  seam max evaluated gap = %.3e\n", gap);
    CHECK(gap < 1e-12);

    // The seam corners are pinned at their shared coordinates.
    CHECK(Near3(&output.vertex[3 * 2], 1.0, 0.0, 0.0, 1e-12));
    CHECK(Near3(&output.vertex[3 * 9], 1.0, 0.0, 0.0, 1e-12));
}

// ---------------------------------------------------------------------------
// Difference report sanity: identical evaluations report zero differences.
// ---------------------------------------------------------------------------
void TestDiffReport() {
    std::printf("[test] difference reporting\n");
    MeshBuilder mesh = MakeFullBoundaryGrid();
    std::unique_ptr<VertexRuleTable> table;
    RefinedPositions output;
    CHECK(RunAligned(mesh, AlignmentPolicy::DccAligned(), table, output));

    DiffReport same = BoundaryDiff::CompareVertexPoints(output, output, 1e-9, 4);
    CHECK(same.maxAbs == 0.0);
    CHECK(same.Passed());

    RefinedPositions perturbed = output;
    perturbed.vertex[0] += 0.01;
    DiffReport different =
        BoundaryDiff::CompareVertexPoints(output, perturbed, 1e-6, 4);
    CHECK(!different.Passed());
    CHECK(different.exceedTolerance == 1);
    CHECK(Near(different.maxAbs, 0.01, 1e-12));
    CHECK(different.worst.size() == 4);
    CHECK(different.worst[0].index == 0);
    CHECK(Near(different.worst[0].distance, 0.01, 1e-12));
    std::printf("  %s", different.ToText().c_str());
}

} // namespace

int main(int argc, char ** argv) {
    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--help" || arg == "-h") {
            std::printf("boundary_align_test: OpenSubdiv boundary/corner alignment "
                        "regression suite\n");
            return 0;
        } else if (arg == "--version" || arg == "-v") {
            std::printf("boundary_align_test 1.0 (OpenSubdiv version number %d)\n",
                        OPENSUBDIV_VERSION_NUMBER);
            return 0;
        }
    }

    std::printf("=== boundary alignment regression tests ===\n");
    TestSingleQuadAnalytic();
    TestFullBoundaryGrid();
    TestSingleCorner();
    TestCreaseConflict();
    TestNonManifold();
    TestSeamConsistency();
    TestDiffReport();

    std::printf("=== %d checks, %d failures ===\n", g_checks, g_failures);
    if (g_failures == 0) {
        std::printf("All boundary alignment tests passed.\n");
        return 0;
    }
    std::printf("boundary alignment tests FAILED.\n");
    return 1;
}
