#include "boundaryAlign.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <unordered_map>
#include <utility>

namespace OpenSubdiv {
namespace OPENSUBDIV_VERSION {

namespace BoundaryAlign {

char const *
VertexKindName(VertexKind kind) {
    switch (kind) {
    case VertexKind::Unknown:        return "unknown";
    case VertexKind::Interior:       return "interior";
    case VertexKind::Boundary:       return "boundary";
    case VertexKind::BoundaryCorner: return "boundary_corner";
    case VertexKind::Crease:         return "crease";
    case VertexKind::Corner:         return "corner";
    case VertexKind::NonManifold:    return "non_manifold";
    }
    return "unknown";
}

AlignmentPolicy
AlignmentPolicy::OsdEdgeOnly() {
    AlignmentPolicy policy;
    policy.boundary = BoundaryInterpolation::SmoothCurve;
    policy.autoCornerWeight = 0.0;
    policy.honorCornerMarks = true;
    policy.forceBoundaryHard = true;
    policy.forceNonManifoldHard = true;
    policy.strongestWins = true;
    return policy;
}

AlignmentPolicy
AlignmentPolicy::OsdEdgeAndCorner() {
    AlignmentPolicy policy;
    policy.boundary = BoundaryInterpolation::CornerInterpolating;
    policy.autoCornerWeight = kHardWeight;
    policy.honorCornerMarks = true;
    policy.forceBoundaryHard = true;
    policy.forceNonManifoldHard = true;
    policy.strongestWins = true;
    return policy;
}

AlignmentPolicy
AlignmentPolicy::DccAligned() {
    // The DCC-aligned profile is the corner-interpolating policy with explicit
    // weighted corner support and deterministic conflict resolution.
    return OsdEdgeAndCorner();
}

std::string
ClassificationReport::Summary() const {
    char buffer[512];
    std::snprintf(buffer, sizeof(buffer),
        "vertices=%d edges=%d faces=%d | interior=%d boundary=%d boundary_corner=%d "
        "crease=%d corner=%d non_manifold=%d | conflicts=%zu (nm_edges=%d, "
        "dup_crease=%d, dup_corner=%d, seam_pairs=%d)",
        kindCounts[static_cast<int>(VertexKind::Interior)] +
            kindCounts[static_cast<int>(VertexKind::Boundary)] +
            kindCounts[static_cast<int>(VertexKind::BoundaryCorner)] +
            kindCounts[static_cast<int>(VertexKind::Crease)] +
            kindCounts[static_cast<int>(VertexKind::Corner)] +
            kindCounts[static_cast<int>(VertexKind::NonManifold)],
        numEdges, numFaces,
        kindCounts[static_cast<int>(VertexKind::Interior)],
        kindCounts[static_cast<int>(VertexKind::Boundary)],
        kindCounts[static_cast<int>(VertexKind::BoundaryCorner)],
        kindCounts[static_cast<int>(VertexKind::Crease)],
        kindCounts[static_cast<int>(VertexKind::Corner)],
        kindCounts[static_cast<int>(VertexKind::NonManifold)],
        conflicts.size(), nonManifoldEdges, duplicateCreaseMarks,
        duplicateCornerMarks, seamPairs);
    return std::string(buffer);
}

uint32_t
ClassificationReport::CombinedConflictFlags() const {
    uint32_t flags = ConflictNone;
    for (ConflictRecord const & record : conflicts) {
        flags |= record.kind;
    }
    return flags;
}

namespace {

uint64_t
MakeEdgeKey(int vertexA, int vertexB) {
    if (vertexA > vertexB) {
        std::swap(vertexA, vertexB);
    }
    return (static_cast<uint64_t>(static_cast<uint32_t>(vertexA)) << 32) |
           static_cast<uint32_t>(vertexB);
}

void
DecodeEdgeKey(uint64_t key, int & vertexA, int & vertexB) {
    vertexA = static_cast<int>(static_cast<uint32_t>(key >> 32));
    vertexB = static_cast<int>(static_cast<uint32_t>(key & 0xffffffffu));
}

double
ClampWeight(double value) {
    return std::max(0.0, std::min(kHardWeight, value));
}

int
FindLocalIndex(std::vector<int> const & faces, int faceId) {
    for (int i = 0; i < static_cast<int>(faces.size()); ++i) {
        if (faces[i] == faceId) {
            return i;
        }
    }
    return -1;
}

struct EdgeOccurrence {
    uint64_t key;
    int face;
};

} // namespace

std::unique_ptr<VertexRuleTable>
VertexRuleTable::Classify(MeshInput const & mesh,
                          AlignmentPolicy const & policy,
                          ClassificationReport * reportOut) {

    ClassificationReport report;
    report.seamPairs = mesh.numSeamPairs;

    if (mesh.numVertices <= 0 || mesh.numFaces <= 0 ||
        mesh.numVertsPerFace == nullptr || mesh.faceVertexIndices == nullptr) {
        report.ok = false;
        report.errors.emplace_back(
            "MeshInput requires positive numVertices/numFaces and face topology arrays");
        if (reportOut) {
            *reportOut = report;
        }
        return nullptr;
    }

    int const numVertices = mesh.numVertices;
    int const numFaces = mesh.numFaces;

    auto table = std::unique_ptr<VertexRuleTable>(new VertexRuleTable());
    table->_numVertices = numVertices;
    table->_numFaces = numFaces;

    //
    //  Validate and flatten face topology, and collect every directed face-edge
    //  occurrence.  Edges are canonical unordered vertex pairs; sorting the
    //  occurrences groups all face incidences of the same edge and gives a
    //  deterministic edge ordering without a large hash table on the hot path.
    //
    table->_faceVertexOffset.assign(numFaces + 1, 0);
    int totalFaceCorners = 0;
    for (int face = 0; face < numFaces; ++face) {
        int count = mesh.numVertsPerFace[face];
        if (count < 3) {
            report.ok = false;
            report.errors.emplace_back("face " + std::to_string(face) +
                                        " has fewer than 3 vertices");
        }
        table->_faceVertexOffset[face] = totalFaceCorners;
        totalFaceCorners += count;
    }
    table->_faceVertexOffset[numFaces] = totalFaceCorners;
    table->_faceVertices.resize(totalFaceCorners);

    std::vector<EdgeOccurrence> occurrences;
    occurrences.reserve(static_cast<size_t>(totalFaceCorners));

    int cornerCursor = 0;
    for (int face = 0; face < numFaces; ++face) {
        int count = mesh.numVertsPerFace[face];
        for (int i = 0; i < count; ++i) {
            int vertex = mesh.faceVertexIndices[cornerCursor + i];
            if (vertex < 0 || vertex >= numVertices) {
                report.ok = false;
                report.errors.emplace_back("face " + std::to_string(face) +
                                           " references vertex " + std::to_string(vertex) +
                                           " out of range [0," +
                                           std::to_string(numVertices) + ")");
            }
            table->_faceVertices[cornerCursor + i] = vertex;

            int nextVertex = mesh.faceVertexIndices[cornerCursor + (i + 1) % count];
            if (vertex >= 0 && vertex < numVertices &&
                nextVertex >= 0 && nextVertex < numVertices) {
                occurrences.push_back({MakeEdgeKey(vertex, nextVertex), face});
            }
        }
        cornerCursor += count;
    }

    if (!report.ok) {
        if (reportOut) {
            *reportOut = report;
        }
        return nullptr;
    }

    std::sort(occurrences.begin(), occurrences.end(),
              [](EdgeOccurrence const & lhs, EdgeOccurrence const & rhs) {
                  if (lhs.key != rhs.key) {
                      return lhs.key < rhs.key;
                  }
                  return lhs.face < rhs.face;
              });

    //
    //  Group occurrences into canonical edges and build the edge->face CSR.
    //
    std::vector<uint64_t> edgeKeys;
    table->_edgeVerts.reserve(2 * occurrences.size());
    table->_edgeFaceOffset.push_back(0);

    for (size_t i = 0; i < occurrences.size();) {
        uint64_t key = occurrences[i].key;
        int edgeId = static_cast<int>(edgeKeys.size());
        edgeKeys.push_back(key);

        int vertexA, vertexB;
        DecodeEdgeKey(key, vertexA, vertexB);
        table->_edgeVerts.push_back(vertexA);
        table->_edgeVerts.push_back(vertexB);

        size_t j = i;
        while (j < occurrences.size() && occurrences[j].key == key) {
            table->_edgeFaces.push_back(occurrences[j].face);
            ++j;
        }
        table->_edgeFaceOffset.push_back(static_cast<int>(table->_edgeFaces.size()));
        i = j;
        (void) edgeId;
    }

    int const numEdges = static_cast<int>(edgeKeys.size());
    table->_edgeSharpness.assign(numEdges, 0.0);
    report.numEdges = numEdges;
    report.numFaces = numFaces;

    auto findEdge = [&](int vertexA, int vertexB) -> int {
        uint64_t key = MakeEdgeKey(vertexA, vertexB);
        auto it = std::lower_bound(edgeKeys.begin(), edgeKeys.end(), key);
        if (it != edgeKeys.end() && *it == key) {
            return static_cast<int>(it - edgeKeys.begin());
        }
        return -1;
    };

    //
    //  Ingest edge crease marks, detecting contradictory duplicate declarations.
    //
    std::unordered_map<uint64_t, int> creaseMarkFirst;
    creaseMarkFirst.reserve(static_cast<size_t>(mesh.numCreaseMarks) * 2 + 1);

    for (int mark = 0; mark < mesh.numCreaseMarks; ++mark) {
        int vertexA = mesh.creasePairs[2 * mark];
        int vertexB = mesh.creasePairs[2 * mark + 1];
        double weight = mesh.creaseWeights ? mesh.creaseWeights[mark] : 0.0;

        int edgeId = findEdge(vertexA, vertexB);
        if (edgeId < 0) {
            report.errors.emplace_back("crease mark " + std::to_string(mark) +
                                       " references edge (" + std::to_string(vertexA) +
                                       "," + std::to_string(vertexB) + ") that does not exist");
            continue;
        }

        uint64_t key = MakeEdgeKey(vertexA, vertexB);
        auto seen = creaseMarkFirst.find(key);
        if (seen != creaseMarkFirst.end()) {
            int firstMark = seen->second;
            double firstWeight = mesh.creaseWeights ? mesh.creaseWeights[firstMark] : 0.0;
            if (std::abs(firstWeight - weight) > 1e-12) {
                double resolved = policy.strongestWins
                    ? std::max(firstWeight, weight) : weight;
                report.conflicts.push_back(ConflictRecord{
                    -1, edgeId, ConflictKind::DuplicateCreaseMismatch, resolved,
                    "edge (" + std::to_string(vertexA) + "," + std::to_string(vertexB) +
                        ") declared as crease with weights " +
                        std::to_string(firstWeight) + " and " + std::to_string(weight) +
                        "; resolved to " + std::to_string(resolved)});
                report.duplicateCreaseMarks += 1;
                table->_edgeSharpness[edgeId] =
                    std::max(table->_edgeSharpness[edgeId], resolved);
            }
        } else {
            creaseMarkFirst.emplace(key, mark);
            table->_edgeSharpness[edgeId] =
                std::max(table->_edgeSharpness[edgeId], weight);
        }
    }

    //
    //  Boundary and non-manifold edges carry an implied hard constraint, matching
    //  OpenSubdiv's prepareComponentTagsAndSharpness() (boundary edges are always
    //  sharpened; non-manifold features are sharpened by default).  Softer user
    //  marks on top of the implied constraint are recorded as conflicts.
    //
    for (int edge = 0; edge < numEdges; ++edge) {
        int faceCount = table->NumEdgeFaces(edge);
        double userWeight = table->_edgeSharpness[edge];

        if (faceCount == 1 && policy.forceBoundaryHard) {
            if (userWeight > 0.0 && userWeight < kHardWeight - 1e-12) {
                int const * endpoints = table->EdgeVertices(edge);
                report.conflicts.push_back(ConflictRecord{
                    -1, edge, ConflictKind::BoundaryCreaseOverride, kHardSharpness,
                    "boundary edge (" + std::to_string(endpoints[0]) + "," +
                        std::to_string(endpoints[1]) + ") has soft crease weight " +
                        std::to_string(userWeight) +
                        "; boundary continuity overrides to hard"});
            }
            table->_edgeSharpness[edge] = kHardSharpness;
        } else if (faceCount > 2 && policy.forceNonManifoldHard) {
            report.nonManifoldEdges += 1;
            if (userWeight > 0.0 && userWeight < kHardSharpness - 1e-12) {
                int const * endpoints = table->EdgeVertices(edge);
                report.conflicts.push_back(ConflictRecord{
                    -1, edge, ConflictKind::NonManifoldFeature, kHardSharpness,
                    "non-manifold edge (" + std::to_string(endpoints[0]) + "," +
                        std::to_string(endpoints[1]) + ") with " +
                        std::to_string(faceCount) + " incident faces and crease weight " +
                        std::to_string(userWeight) + "; resolved hard"});
            }
            table->_edgeSharpness[edge] = kHardSharpness;
        }
    }

    //
    //  Ingest explicit corner (vertex sharpness) marks with duplicate detection.
    //
    std::vector<double> cornerWeight(numVertices, 0.0);
    std::unordered_map<int, int> cornerMarkFirst;
    cornerMarkFirst.reserve(static_cast<size_t>(mesh.numCornerMarks) * 2 + 1);

    for (int mark = 0; mark < mesh.numCornerMarks; ++mark) {
        int vertex = mesh.cornerVertices[mark];
        double weight = mesh.cornerWeights ? mesh.cornerWeights[mark] : 1.0;
        if (vertex < 0 || vertex >= numVertices) {
            report.errors.emplace_back("corner mark " + std::to_string(mark) +
                                       " references vertex " + std::to_string(vertex));
            continue;
        }
        auto seen = cornerMarkFirst.find(vertex);
        if (seen != cornerMarkFirst.end()) {
            int firstMark = seen->second;
            double firstWeight = mesh.cornerWeights ? mesh.cornerWeights[firstMark] : 1.0;
            if (std::abs(firstWeight - weight) > 1e-12) {
                double resolved = policy.strongestWins
                    ? std::max(firstWeight, weight) : weight;
                report.conflicts.push_back(ConflictRecord{
                    vertex, -1, ConflictKind::DuplicateCornerMismatch, resolved,
                    "vertex " + std::to_string(vertex) + " declared as corner with weights " +
                        std::to_string(firstWeight) + " and " + std::to_string(weight) +
                        "; resolved to " + std::to_string(resolved)});
                report.duplicateCornerMarks += 1;
                cornerWeight[vertex] = std::max(cornerWeight[vertex], resolved);
            }
        } else {
            cornerMarkFirst.emplace(vertex, mark);
            cornerWeight[vertex] = std::max(cornerWeight[vertex], weight);
        }
    }

    //
    //  Build per-vertex CSR incidence (edges, faces) and the neighbor adjacency.
    //
    std::vector<int> vertexEdgeCount(numVertices, 0);
    std::vector<int> vertexFaceCount(numVertices, 0);
    for (int edge = 0; edge < numEdges; ++edge) {
        int const * endpoints = table->EdgeVertices(edge);
        vertexEdgeCount[endpoints[0]] += 1;
        vertexEdgeCount[endpoints[1]] += 1;
    }
    for (int face = 0; face < numFaces; ++face) {
        for (int i = 0; i < table->NumFaceVertices(face); ++i) {
            vertexFaceCount[table->FaceVertices(face)[i]] += 1;
        }
    }

    table->_vertexEdgeOffset.assign(numVertices + 1, 0);
    table->_vertexFaceOffset.assign(numVertices + 1, 0);
    for (int v = 0; v < numVertices; ++v) {
        table->_vertexEdgeOffset[v + 1] =
            table->_vertexEdgeOffset[v] + vertexEdgeCount[v];
        table->_vertexFaceOffset[v + 1] =
            table->_vertexFaceOffset[v] + vertexFaceCount[v];
    }
    table->_vertexEdges.resize(table->_vertexEdgeOffset[numVertices]);
    table->_vertexFaces.resize(table->_vertexFaceOffset[numVertices]);
    table->_neighbors.resize(table->_vertexEdgeOffset[numVertices]);

    std::vector<int> edgeCursor = table->_vertexEdgeOffset;
    std::vector<int> faceCursor = table->_vertexFaceOffset;
    for (int edge = 0; edge < numEdges; ++edge) {
        int const * endpoints = table->EdgeVertices(edge);
        for (int end = 0; end < 2; ++end) {
            int v = endpoints[end];
            int slot = edgeCursor[v]++;
            table->_vertexEdges[slot] = edge;
            table->_neighbors[slot] = endpoints[1 - end];
        }
    }
    for (int face = 0; face < numFaces; ++face) {
        for (int i = 0; i < table->NumFaceVertices(face); ++i) {
            int v = table->FaceVertices(face)[i];
            table->_vertexFaces[faceCursor[v]++] = face;
        }
    }

    //
    //  Classify every vertex into its rule type.  This is the explicit
    //  "classify before evaluation" phase: after this loop the table is complete
    //  and the evaluator only reads rows + topology.
    //
    table->_rows.assign(numVertices, VertexRow());
    for (int v = 0; v < numVertices; ++v) {
        VertexRow & row = table->_rows[v];
        row.vertex = v;
        row.adjacencyOffset = table->_vertexEdgeOffset[v];
        row.adjacencyCount = vertexEdgeCount[v];
        row.edgeCount = vertexEdgeCount[v];
        row.faceCount = vertexFaceCount[v];

        std::vector<int> sharpEdges;
        for (int i = 0; i < row.edgeCount; ++i) {
            int edge = table->_vertexEdges[row.adjacencyOffset + i];
            if (table->EdgeIsBoundary(edge)) {
                row.boundaryEdgeCount += 1;
            }
            if (table->_edgeSharpness[edge] > 0.0) {
                row.sharpEdgeCount += 1;
                sharpEdges.push_back(edge);
            }
        }

        //
        //  Non-manifold detection at the vertex: an incident edge with >2 faces,
        //  or an incident face fan that splits into multiple components (bow-tie
        //  / two shells sharing only the vertex).  Faces are connected when they
        //  share an incident edge containing the vertex; a small union-find over
        //  the local fan is enough because valences are small.
        //
        bool vertexNonManifold = false;
        for (int i = 0; i < row.edgeCount; ++i) {
            if (table->EdgeIsNonManifold(table->_vertexEdges[row.adjacencyOffset + i])) {
                vertexNonManifold = true;
                break;
            }
        }
        if (!vertexNonManifold && row.faceCount > 0) {
            std::vector<int> fanFaces(table->VertexFaces(v),
                                      table->VertexFaces(v) + row.faceCount);
            std::vector<int> parent(fanFaces.size());
            for (size_t i = 0; i < parent.size(); ++i) {
                parent[i] = static_cast<int>(i);
            }
            auto findRoot = [&](int x) {
                while (parent[x] != x) {
                    parent[x] = parent[parent[x]];
                    x = parent[x];
                }
                return x;
            };
            auto unite = [&](int x, int y) {
                int rx = findRoot(x);
                int ry = findRoot(y);
                if (rx != ry) {
                    parent[ry] = rx;
                }
            };
            for (int i = 0; i < row.edgeCount; ++i) {
                int edge = table->_vertexEdges[row.adjacencyOffset + i];
                int faceCountOnEdge = table->NumEdgeFaces(edge);
                int firstLocal = -1;
                for (int f = 0; f < faceCountOnEdge; ++f) {
                    int faceId = table->EdgeFaces(edge)[f];
                    int local = FindLocalIndex(fanFaces, faceId);
                    if (local < 0) {
                        continue;
                    }
                    if (firstLocal < 0) {
                        firstLocal = local;
                    } else {
                        unite(firstLocal, local);
                    }
                }
            }
            int components = 0;
            for (size_t i = 0; i < parent.size(); ++i) {
                if (findRoot(static_cast<int>(i)) == static_cast<int>(i)) {
                    components += 1;
                }
            }
            if (components > 1) {
                vertexNonManifold = true;
            }
        } else if (row.faceCount == 0) {
            vertexNonManifold = true;
        }

        double explicitCorner = policy.honorCornerMarks ? cornerWeight[v] : 0.0;
        bool hasExplicitCorner = explicitCorner > 0.0;
        bool topologicalCorner =
            (row.faceCount == 1) && (row.edgeCount == 2) &&
            (row.boundaryEdgeCount == 2);

        if (hasExplicitCorner && row.sharpEdgeCount >= 2) {
            row.conflictFlags |= ConflictKind::CornerAndCrease;
            report.conflicts.push_back(ConflictRecord{
                v, -1, ConflictKind::CornerAndCrease, ClampWeight(explicitCorner),
                "vertex " + std::to_string(v) + " has corner weight " +
                    std::to_string(explicitCorner) + " and " +
                    std::to_string(row.sharpEdgeCount) +
                    " sharp incident edges; corner rule takes precedence"});
        }
        if (vertexNonManifold) {
            row.conflictFlags |= ConflictKind::NonManifoldFeature;
        }
        if (cornerWeight[v] > 0.0 && report.duplicateCornerMarks > 0) {
            // Duplicate-corner flag is attached per vertex only when that vertex
            // was itself duplicated; the global record carries the detail.
            for (ConflictRecord const & conflict : report.conflicts) {
                if (conflict.kind == ConflictKind::DuplicateCornerMismatch &&
                    conflict.vertex == v) {
                    row.conflictFlags |= ConflictKind::DuplicateCornerMismatch;
                }
            }
        }
        for (ConflictRecord const & conflict : report.conflicts) {
            if (conflict.edge >= 0) {
                int const * ev = table->EdgeVertices(conflict.edge);
                if (ev[0] == v || ev[1] == v) {
                    row.conflictFlags |= conflict.kind;
                }
            }
        }

        auto pairStrength = [&]() {
            double sum = 0.0;
            for (int edge : sharpEdges) {
                sum += ClampWeight(table->_edgeSharpness[edge]);
            }
            return ClampWeight(sum / static_cast<double>(sharpEdges.size()));
        };

        if (vertexNonManifold) {
            row.kind = VertexKind::NonManifold;
            row.rule = VertexRule::NonManifoldFallback;
            row.weight = kHardWeight;
            if (sharpEdges.size() == 2) {
                row.creaseEdge0 = sharpEdges[0];
                row.creaseEdge1 = sharpEdges[1];
                row.weight = pairStrength();
            }
        } else if (hasExplicitCorner) {
            row.kind = VertexKind::Corner;
            row.rule = VertexRule::CornerBlend;
            row.weight = ClampWeight(explicitCorner);
            if (sharpEdges.size() == 2) {
                row.creaseEdge0 = sharpEdges[0];
                row.creaseEdge1 = sharpEdges[1];
            }
        } else if (policy.boundary == BoundaryInterpolation::CornerInterpolating &&
                   topologicalCorner) {
            row.kind = VertexKind::BoundaryCorner;
            row.rule = VertexRule::CornerBlend;
            row.weight = ClampWeight(policy.autoCornerWeight);
            if (sharpEdges.size() == 2) {
                row.creaseEdge0 = sharpEdges[0];
                row.creaseEdge1 = sharpEdges[1];
            }
        } else if (policy.boundary == BoundaryInterpolation::Linear &&
                   row.boundaryEdgeCount > 0) {
            row.kind = VertexKind::Boundary;
            row.rule = VertexRule::LinearPin;
            row.weight = kHardWeight;
            if (sharpEdges.size() == 2) {
                row.creaseEdge0 = sharpEdges[0];
                row.creaseEdge1 = sharpEdges[1];
            }
        } else if (row.sharpEdgeCount >= 2) {
            if (row.sharpEdgeCount > 2) {
                // More than two sharp edges => OpenSubdiv classifies the vertex as
                // a corner (RULE_CORNER) and applies the identity corner mask.
                row.kind = VertexKind::Corner;
                row.rule = VertexRule::CornerBlend;
                row.weight = kHardWeight;
            } else {
                row.creaseEdge0 = sharpEdges[0];
                row.creaseEdge1 = sharpEdges[1];
                row.weight = pairStrength();
                row.rule = VertexRule::CreasePair;
                row.kind = (row.boundaryEdgeCount > 0)
                    ? VertexKind::Boundary : VertexKind::Crease;
            }
        } else if (row.sharpEdgeCount == 1) {
            // A single sharp incident edge is a dart in OpenSubdiv's rule model;
            // the vertex-vertex mask remains the smooth mask.
            row.kind = (row.boundaryEdgeCount > 0)
                ? VertexKind::Boundary : VertexKind::Interior;
            row.rule = VertexRule::Smooth;
            row.weight = ClampWeight(table->_edgeSharpness[sharpEdges[0]]);
        } else {
            row.kind = (row.boundaryEdgeCount > 0)
                ? VertexKind::Boundary : VertexKind::Interior;
            row.rule = VertexRule::Smooth;
            row.weight = 0.0;
        }

        report.kindCounts[static_cast<int>(row.kind)] += 1;
    }

    table->_report = report;
    table->_classified = true;

    if (reportOut) {
        *reportOut = report;
    }
    return table;
}

std::string
VertexRuleTable::ToCsv() const {
    std::ostringstream out;
    out << "vertex,type,weight,adjacency\n";
    for (VertexRow const & row : _rows) {
        out << row.vertex << ',' << VertexKindName(row.kind) << ','
            << row.weight << ',';
        out << '[';
        for (int i = 0; i < row.adjacencyCount; ++i) {
            if (i > 0) {
                out << ';';
            }
            out << _neighbors[row.adjacencyOffset + i];
        }
        out << "]\n";
    }
    return out.str();
}

bool
VertexRuleTable::WriteCsv(std::string const & path) const {
    std::ofstream file(path.c_str(), std::ios::out | std::ios::trunc);
    if (!file.is_open()) {
        return false;
    }
    file << ToCsv();
    return file.good();
}

} // end namespace BoundaryAlign

} // end namespace OPENSUBDIV_VERSION
using namespace OPENSUBDIV_VERSION;
} // end namespace OpenSubdiv
