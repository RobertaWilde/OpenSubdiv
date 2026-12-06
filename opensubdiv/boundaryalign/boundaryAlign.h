#ifndef OPENSUBDIV3_BOUNDARY_ALIGN_H
#define OPENSUBDIV3_BOUNDARY_ALIGN_H

#include "../version.h"

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace OpenSubdiv {
namespace OPENSUBDIV_VERSION {

///
/// \brief Boundary/corner rule alignment with mainstream DCC subdivision behavior.
///
/// The *boundaryalign* module provides an explicit, table-driven treatment of the
/// Catmull-Clark boundary rules that differ between OpenSubdiv's default boundary
/// handling and the conventions used by mainstream DCC applications (Maya, Blender,
/// 3ds Max):
///
///   - boundary interpolation (smooth cubic boundary curve vs. corner-interpolating
///     / pinned boundaries vs. linear boundary refinement);
///   - corner weights (explicit vertex sharpness / corner pinning, including
///     semi-sharp blending);
///   - crease marking and conflict resolution (duplicate/contradictory marks,
///     corner-vs-crease precedence, boundary/non-manifold implied sharpness).
///
/// The central data structure is \ref VertexRuleTable -- the mandatory
/// "vertex / type / weight / adjacency" table.  Every vertex is classified into a
/// \ref VertexKind *before* any evaluation takes place, and the evaluator consumes
/// only the classified table (together with the control-point positions).  This
/// makes the rule selection auditable, deterministic and independent of the order
/// in which marks are supplied.
///
/// The module is intentionally dependency-free (standard C++17 only) so it can be
/// used standalone.  The regression suite additionally cross-validates the
/// OpenSubdiv-compatible profiles against the real \c Far::TopologyRefiner /
/// \c Far::PrimvarRefiner implementation and provides a difference comparison
/// (\ref BoundaryDiff) between rule profiles and reference evaluations.
///
namespace BoundaryAlign {

/// Hard sharpness threshold, matching \c Sdc::Crease::SHARPNESS_INFINITE (10.0).
constexpr double kHardSharpness = 10.0;

/// Normalized weight used for a fully active (hard) feature.
constexpr double kHardWeight = 1.0;

/// \brief Classification of a control vertex performed before evaluation.
enum class VertexKind : int {
    Unknown = 0,        ///< Not classified (should never appear in a built table).
    Interior = 1,       ///< Manifold interior vertex governed by the smooth CC mask.
    Boundary = 2,       ///< Manifold boundary vertex on a smooth constrained boundary span.
    BoundaryCorner = 3, ///< Topological boundary corner pinned by the alignment policy.
    Crease = 4,         ///< Vertex governed by a (semi-)sharp crease edge pair.
    Corner = 5,         ///< Explicit corner weight or >2 sharp incident edges (hard corner).
    NonManifold = 6     ///< Non-manifold adjacency (edge with >2 faces or split vertex fan).
};

/// Human-readable name of a \ref VertexKind (used by the CSV table and reports).
char const * VertexKindName(VertexKind kind);

/// \brief Concrete refinement rule selected for a classified vertex.
///
/// The evaluator switches on this per-row rule, so classification is the single
/// phase that decides how a vertex is evaluated.
enum class VertexRule : int {
    Smooth = 0,              ///< Standard Catmull-Clark smooth vertex mask.
    CreasePair = 1,          ///< Crease mask on the two governing feature edges.
    CornerBlend = 2,         ///< Blend between the base rule and the pinned corner position.
    LinearPin = 3,           ///< Linear boundary: the control vertex stays fixed.
    NonManifoldFallback = 4  ///< Conservative pin/pair rule for non-manifold adjacency.
};

/// \brief Boundary interpolation rule selecting how the boundary span is refined.
enum class BoundaryInterpolation : int {
    /// Smooth cubic boundary curve: boundary edges are hard creases and boundary
    /// vertices use the 3/4, 1/8, 1/8 crease mask.  Matches OpenSubdiv
    /// \c Sdc::Options::VTX_BOUNDARY_EDGE_ONLY (the common Far/Bfr default).
    SmoothCurve = 0,

    /// Corner-interpolating boundary: like \ref SmoothCurve but topological corners
    /// (vertices with exactly one incident face and two boundary edges) are pinned
    /// to their control position.  Matches OpenSubdiv
    /// \c Sdc::Options::VTX_BOUNDARY_EDGE_AND_CORNER and the "keep corner"
    /// convention of mainstream DCC tools.
    CornerInterpolating = 1,

    /// Linear boundary refinement: boundary parent vertices stay fixed and boundary
    /// edge children are midpoints (bilinear-style boundary).
    Linear = 2
};

/// \brief Bit flags describing detected crease/corner marking conflicts.
enum ConflictKind : uint32_t {
    ConflictNone = 0,

    /// The same unordered edge was declared as a crease more than once with
    /// different sharpness values.  Resolved by the strongest (maximum) weight.
    DuplicateCreaseMismatch = (1u << 0),

    /// A vertex carries an explicit corner weight while two (or more) incident
    /// edges are sharp creases; both rules claim the vertex.  Corner precedence
    /// matches \c Sdc::Crease::DetermineVertexVertexRule.
    CornerAndCrease = (1u << 1),

    /// A boundary edge was given a user sharpness softer than the implied hard
    /// boundary constraint.  Boundary continuity is authoritative (OpenSubdiv also
    /// forces boundary edges to infinite sharpness).
    BoundaryCreaseOverride = (1u << 2),

    /// A non-manifold edge (>2 incident faces) was given a finite crease weight;
    /// non-manifold features are resolved hard for deterministic evaluation.
    NonManifoldFeature = (1u << 3),

    /// The same vertex was declared as a corner more than once with different
    /// weights.  Resolved by the strongest (maximum) weight.
    DuplicateCornerMismatch = (1u << 4)
};

/// \brief Policy driving classification and rule alignment.
///
/// Use the preset factories for the three profiles relevant to the comparison:
/// \ref AlignmentPolicy::OsdEdgeOnly, \ref AlignmentPolicy::OsdEdgeAndCorner and
/// \ref AlignmentPolicy::DccAligned.
struct AlignmentPolicy {
    /// Boundary interpolation rule.
    BoundaryInterpolation boundary = BoundaryInterpolation::CornerInterpolating;

    /// Weight assigned to auto-detected topological corners when
    /// \ref boundary is \ref BoundaryInterpolation::CornerInterpolating.
    /// 1.0 pins the corner exactly; smaller values blend towards the smooth curve.
    double autoCornerWeight = kHardWeight;

    /// Honor explicit per-vertex corner weights (descriptor \c cornerWeights).
    bool honorCornerMarks = true;

    /// Force every boundary edge to a hard crease so shared boundary spans evaluate
    /// identically from either side (seam continuity).
    bool forceBoundaryHard = true;

    /// Force non-manifold edges/vertices to the conservative hard fallback.
    bool forceNonManifoldHard = true;

    /// Resolve contradictory duplicate marks by the strongest weight (deterministic).
    bool strongestWins = true;

    /// OpenSubdiv-compatible \c VTX_BOUNDARY_EDGE_ONLY profile.
    static AlignmentPolicy OsdEdgeOnly();

    /// OpenSubdiv-compatible \c VTX_BOUNDARY_EDGE_AND_CORNER profile.
    static AlignmentPolicy OsdEdgeAndCorner();

    /// DCC-aligned profile: corner-interpolating boundaries, weighted corner
    /// support and conflict-resolved markings with seam-consistent constraints.
    static AlignmentPolicy DccAligned();
};

/// \brief Non-owning view of the raw control mesh and its feature marks.
///
/// Topology is expressed as a face list with per-face vertex counts (the same
/// convention as \c Far::TopologyDescriptor).  Crease marks reference unordered
/// vertex pairs; corner marks reference vertex ids.
struct MeshInput {
    int numVertices = 0;
    int numFaces = 0;

    /// Length \ref numFaces; number of vertices per face (>= 3 typically).
    int const * numVertsPerFace = nullptr;

    /// Concatenated face corner vertex indices, length sum(numVertsPerFace).
    int const * faceVertexIndices = nullptr;

    /// Control positions as float triples, length 3*numVertices (optional when
    /// only the table is of interest).
    float const * positionsFloat = nullptr;

    /// Control positions as double triples, length 3*numVertices (takes precedence
    /// over \ref positionsFloat when both are set).
    double const * positionsDouble = nullptr;

    /// Number of edge crease marks.
    int numCreaseMarks = 0;

    /// Crease vertex pairs, length 2*numCreaseMarks (unordered pairs).
    int const * creasePairs = nullptr;

    /// Crease sharpness per mark, length numCreaseMarks.  >=1 is a hard crease
    /// (10 matches OpenSubdiv's infinite sharpness).
    double const * creaseWeights = nullptr;

    /// Number of explicit corner (vertex sharpness) marks.
    int numCornerMarks = 0;

    /// Corner vertex ids, length numCornerMarks.
    int const * cornerVertices = nullptr;

    /// Corner weights per mark, length numCornerMarks.  Any positive value activates
    /// the corner rule; the evaluation blend uses clamp(weight, 0, 1).
    double const * cornerWeights = nullptr;

    /// Number of seam correspondences (pairs of coincident boundary vertices from
    /// separately authored mesh pieces that form a seam).
    int numSeamPairs = 0;

    /// Seam vertex pairs, length 2*numSeamPairs.
    int const * seamPairs = nullptr;

    /// Winding orientation flag (mirrors TopologyDescriptor; the masks used here
    /// are symmetric so it only affects reporting).
    bool isLeftHanded = false;
};

/// \brief One row of the vertex rule table: vertex / type / weight / adjacency.
struct VertexRow {
    int vertex = -1;                  ///< Control vertex id (row index).
    VertexKind kind = VertexKind::Unknown; ///< Classified rule type.
    VertexRule rule = VertexRule::Smooth;   ///< Concrete evaluation rule.
    double weight = 0.0;             ///< Effective rule weight normalized to [0,1].

    int faceCount = 0;               ///< Number of incident faces.
    int edgeCount = 0;               ///< Number of incident edges (== adjacency count).
    int boundaryEdgeCount = 0;       ///< Incident edges with exactly one face.
    int sharpEdgeCount = 0;         ///< Incident edges with positive resolved sharpness.

    int creaseEdge0 = -1;            ///< Governing feature pair: first edge id.
    int creaseEdge1 = -1;            ///< Governing feature pair: second edge id (-1 if none).

    int adjacencyOffset = 0;         ///< Offset into VertexRuleTable::NeighborData().
    int adjacencyCount = 0;          ///< Number of adjacent vertex ids.

    uint32_t conflictFlags = ConflictNone; ///< \ref ConflictKind bits on this vertex.
};

/// \brief A detected marking/topology conflict with its resolution.
struct ConflictRecord {
    int vertex = -1;          ///< Related vertex (-1 if edge-only).
    int edge = -1;            ///< Related edge id (-1 if vertex-only).
    uint32_t kind = ConflictNone; ///< \ref ConflictKind bits.
    double resolvedWeight = 0.0; ///< Weight after deterministic resolution.
    std::string message;      ///< Human-readable description.
};

/// \brief Result of the classification phase.
struct ClassificationReport {
    bool ok = true;                       ///< False if the input topology is unusable.
    std::vector<std::string> errors;      ///< Fatal input validation errors.
    std::vector<ConflictRecord> conflicts;///< Detected and resolved conflicts.

    int kindCounts[7] = {0, 0, 0, 0, 0, 0, 0}; ///< Counts per VertexKind ordinal.
    int numEdges = 0;
    int numFaces = 0;
    int nonManifoldEdges = 0;
    int duplicateCreaseMarks = 0;
    int duplicateCornerMarks = 0;
    int seamPairs = 0;

    bool HasConflicts() const { return !conflicts.empty(); }

    /// One-line summary such as "vertices=81 interior=49 boundary=28 corner=4".
    std::string Summary() const;

    /// All conflict kind bits combined.
    uint32_t CombinedConflictFlags() const;
};

/// \brief The mandatory pre-evaluation "vertex-type-weight-adjacency" table.
///
/// Instances are created only through \ref Classify.  The table owns a compact
/// CSR adjacency representation and the resolved per-edge sharpness used by the
/// evaluator.  It is the single source of truth for rule selection: evaluation
/// never re-derives types from raw marks.
class VertexRuleTable {
public:
    /// Classify \p mesh under \p policy.  Returns nullptr only for fatal input
    /// errors (details in \p report when provided).  Classification is complete
    /// and deterministic on return; the table is ready for evaluation.
    static std::unique_ptr<VertexRuleTable> Classify(MeshInput const & mesh,
                                                    AlignmentPolicy const & policy,
                                                    ClassificationReport * report = nullptr);

    bool IsClassified() const { return _classified; }

    int NumVertices() const { return _numVertices; }
    int NumEdges() const { return (int) _edgeVerts.size() / 2; }
    int NumFaces() const { return _numFaces; }

    /// Row for vertex \p v (indexed by control vertex id).
    VertexRow const & Row(int vertex) const { return _rows[vertex]; }
    std::vector<VertexRow> const & Rows() const { return _rows; }

    /// Flattened neighbor-vertex ids (CSR); use Row(v).adjacencyOffset/Count.
    std::vector<int> const & NeighborData() const { return _neighbors; }

    /// Neighbor ids of vertex \p v.
    int const * Neighbors(int vertex) const {
        return _neighbors.data() + _rows[vertex].adjacencyOffset;
    }

    /// Incident edge ids of vertex \p v (CSR, order is topology order).
    int const * VertexEdges(int vertex) const {
        return _vertexEdges.data() + _vertexEdgeOffset[vertex];
    }
    int NumVertexEdges(int vertex) const {
        return _vertexEdgeOffset[vertex + 1] - _vertexEdgeOffset[vertex];
    }

    /// Incident face ids of vertex \p v (CSR).
    int const * VertexFaces(int vertex) const {
        return _vertexFaces.data() + _vertexFaceOffset[vertex];
    }
    int NumVertexFaces(int vertex) const {
        return _vertexFaceOffset[vertex + 1] - _vertexFaceOffset[vertex];
    }

    /// Number of corners (vertices) of face \p f.
    int NumFaceVertices(int face) const {
        return _faceVertexOffset[face + 1] - _faceVertexOffset[face];
    }

    /// Vertex ids of face \p f (CSR, in input winding order).
    int const * FaceVertices(int face) const {
        return _faceVertices.data() + _faceVertexOffset[face];
    }

    /// Endpoint vertex ids of edge \p e (canonical, ordered ascending).
    int const * EdgeVertices(int edge) const { return _edgeVerts.data() + 2 * edge; }

    /// Number of faces incident to edge \p e.
    int NumEdgeFaces(int edge) const { return _edgeFaceOffset[edge + 1] - _edgeFaceOffset[edge]; }

    /// Face ids incident to edge \p e (CSR).
    int const * EdgeFaces(int edge) const { return _edgeFaces.data() + _edgeFaceOffset[edge]; }

    /// Resolved effective sharpness of edge \p e on the raw scale (hard = 10).
    double EdgeSharpness(int edge) const { return _edgeSharpness[edge]; }

    /// True for edges with exactly one incident face.
    bool EdgeIsBoundary(int edge) const { return NumEdgeFaces(edge) == 1; }

    /// True for edges with more than two incident faces.
    bool EdgeIsNonManifold(int edge) const { return NumEdgeFaces(edge) > 2; }

    ClassificationReport const & Report() const { return _report; }

    /// Render the table as CSV with columns
    /// `vertex,type,weight,adjacency` (adjacency is `[n0;n1;...]`).
    std::string ToCsv() const;

    /// Write the CSV rendering to \p path; returns false on I/O failure.
    bool WriteCsv(std::string const & path) const;

private:
    VertexRuleTable() = default;

    bool _classified = false;
    int _numVertices = 0;
    int _numFaces = 0;

    std::vector<VertexRow> _rows;
    std::vector<int> _neighbors;          // CSR over vertices
    std::vector<int> _vertexEdgeOffset;   // numVertices + 1
    std::vector<int> _vertexEdges;        // CSR over vertices
    std::vector<int> _vertexFaceOffset;   // numVertices + 1
    std::vector<int> _vertexFaces;        // CSR over vertices
    std::vector<int> _faceVertexOffset;   // numFaces + 1
    std::vector<int> _faceVertices;       // CSR over faces
    std::vector<int> _edgeVerts;          // 2 * numEdges
    std::vector<int> _edgeFaceOffset;     // numEdges + 1
    std::vector<int> _edgeFaces;          // CSR over edges
    std::vector<double> _edgeSharpness;   // numEdges, resolved

    ClassificationReport _report;
};

/// \brief One refinement level of positions produced from a classified table.
///
/// The three arrays correspond to the three kinds of child vertices created by a
/// Catmull-Clark refinement step.  \ref Ordered concatenates them in the same
/// block order used by OpenSubdiv's default level ordering
/// (vertex-derived, then face-derived, then edge-derived), which allows direct
/// comparison with \c Far::PrimvarRefiner output for level 1.
struct RefinedPositions {
    std::vector<double> vertex; ///< V*3: refined point for each control vertex.
    std::vector<double> face;   ///< F*3: face (centroid) points.
    std::vector<double> edge;   ///< E*3: edge points.

    /// Concatenate [vertex | face | edge] triples.
    std::vector<double> Ordered() const;

    int NumVertexPoints() const { return (int) vertex.size() / 3; }
    int NumFacePoints() const { return (int) face.size() / 3; }
    int NumEdgePoints() const { return (int) edge.size() / 3; }
};

/// \brief Table-driven Catmull-Clark boundary-aligned evaluator.
///
/// Evaluation is a single refinement step from the control positions using the
/// rules encoded in the classified \ref VertexRuleTable.  All outputs are written
/// to separate arrays and computed from the original positions (no in-place
/// dependencies), so the pass is cache-friendly and order-independent.
class BoundaryEvaluator {
public:
    /// Evaluate using float control positions (length 3*table.NumVertices()).
    static bool Evaluate(VertexRuleTable const & table,
                        float const * positions,
                        RefinedPositions & output,
                        std::string * error = nullptr);

    /// Evaluate using double control positions.
    static bool EvaluateDouble(VertexRuleTable const & table,
                               double const * positions,
                               RefinedPositions & output,
                               std::string * error = nullptr);
};

/// \brief Metrics and worst entries of a point-wise difference comparison.
struct DiffReport {
    int pointCount = 0;
    double tolerance = 1e-5;
    double maxAbs = 0.0;     ///< Maximum per-component? No: maximum point distance.
    double meanAbs = 0.0;   ///< Mean point distance.
    double rms = 0.0;       ///< Root-mean-square point distance.
    int exceedTolerance = 0;///< Number of points whose distance exceeds tolerance.

    /// Largest individual point distances (up to \c maxEntries).
    struct Entry {
        int index = 0;
        double reference[3] = {0, 0, 0};
        double actual[3] = {0, 0, 0};
        double distance = 0.0;
    };
    std::vector<Entry> worst;

    bool Passed() const { return exceedTolerance == 0; }
    std::string ToText() const;
};

/// \brief Difference comparison between evaluations and seam consistency checks.
class BoundaryDiff {
public:
    /// Compare two equally sized triple arrays (point count = count/3).
    static DiffReport ComparePositions(double const * reference,
                                      double const * actual,
                                      int tripleCount,
                                      double tolerance = 1e-5,
                                      int maxWorstEntries = 16);

    /// Compare the vertex-derived blocks of two refined evaluations
    /// (the control-vertex rules are the focus of boundary/corner alignment).
    static DiffReport CompareVertexPoints(RefinedPositions const & reference,
                                          RefinedPositions const & actual,
                                          double tolerance = 1e-5,
                                          int maxWorstEntries = 16);

    /// Compare the full ordered [vertex|face|edge] blocks.
    static DiffReport CompareOrdered(RefinedPositions const & reference,
                                     RefinedPositions const & actual,
                                     double tolerance = 1e-5,
                                     int maxWorstEntries = 16);

    /// Maximum distance between evaluated vertex points at the given seam
    /// correspondences (pairs of vertex ids).  A seam shared by two identically
    /// classified boundary spans must evaluate to identical positions.
    static double SeamMaxGap(RefinedPositions const & evaluated,
                             int numSeamPairs,
                             int const * seamPairs);
};

/// \brief Convenience one-shot classification + evaluation (used by tools/tests).
///
/// The classification phase still runs first and its table is returned via
/// \p tableOut so callers can inspect the mandatory table before/after evaluation.
bool AlignAndEvaluate(MeshInput const & mesh,
                      AlignmentPolicy const & policy,
                      RefinedPositions & output,
                      VertexRuleTable * * tableOut = nullptr,
                      ClassificationReport * report = nullptr,
                      std::string * error = nullptr);

} // end namespace BoundaryAlign

} // end namespace OPENSUBDIV_VERSION
using namespace OPENSUBDIV_VERSION;
} // end namespace OpenSubdiv

#endif /* OPENSUBDIV3_BOUNDARY_ALIGN_H */
