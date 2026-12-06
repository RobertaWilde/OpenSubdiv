#include "boundaryAlign.h"

#include <algorithm>
#include <cmath>
#include <vector>

namespace OpenSubdiv {
namespace OPENSUBDIV_VERSION {

namespace BoundaryAlign {

std::vector<double>
RefinedPositions::Ordered() const {
    std::vector<double> ordered;
    ordered.reserve(vertex.size() + face.size() + edge.size());
    ordered.insert(ordered.end(), vertex.begin(), vertex.end());
    ordered.insert(ordered.end(), face.begin(), face.end());
    ordered.insert(ordered.end(), edge.begin(), edge.end());
    return ordered;
}

namespace {

double
Clamp01(double value) {
    return std::max(0.0, std::min(kHardWeight, value));
}

void
CopyPosition(double const * positions, int vertex, double out[3]) {
    out[0] = positions[3 * vertex + 0];
    out[1] = positions[3 * vertex + 1];
    out[2] = positions[3 * vertex + 2];
}

int
OppositeVertex(VertexRuleTable const & table, int edge, int vertex) {
    int const * endpoints = table.EdgeVertices(edge);
    return (endpoints[0] == vertex) ? endpoints[1] : endpoints[0];
}

//
//  Standard Catmull-Clark smooth vertex mask as applied by
//  Far::PrimvarRefiner::interpFromVerts(): the self weight and the weights on
//  incident *opposite control vertices* come from assignSmoothMaskForVertex,
//  while the face weights multiply the already-computed face child points
//  (face centroids).  With valence n = number of incident faces:
//      self   = (n - 2) / n
//      edge   = 1 / n^2   (per incident edge, on the opposite parent vertex)
//      face   = 1 / n^2   (per incident face center)
//
void
EvalSmoothVertex(VertexRuleTable const & table, double const * positions,
                 int vertex, VertexRow const & row,
                 RefinedPositions const & refined, double out[3]) {
    int valence = row.faceCount;
    if (valence <= 0) {
        CopyPosition(positions, vertex, out);
        return;
    }

    double selfWeight = static_cast<double>(valence - 2) / valence;
    double neighborWeight = 1.0 / (static_cast<double>(valence) * valence);
    double faceWeight = neighborWeight;

    for (int c = 0; c < 3; ++c) {
        double value = selfWeight * positions[3 * vertex + c];

        for (int i = 0; i < row.edgeCount; ++i) {
            int edge = table.VertexEdges(vertex)[i];
            int neighbor = OppositeVertex(table, edge, vertex);
            value += neighborWeight * positions[3 * neighbor + c];
        }
        for (int i = 0; i < row.faceCount; ++i) {
            int face = table.VertexFaces(vertex)[i];
            value += faceWeight * refined.face[3 * face + c];
        }
        out[c] = value;
    }
}

//
//  Crease-pair vertex mask.  At full strength this is exactly the OpenSubdiv
//  crease vertex mask: 0.75 self + 0.125 on each of the two governing edge
//  neighbors.  For a semi-sharp pair (strength in (0,1)) the hard crease mask
//  is blended with the smooth mask by the normalized crease strength.
//
void
EvalCreasePairVertex(VertexRuleTable const & table, double const * positions,
                     int vertex, VertexRow const & row,
                     RefinedPositions const & refined, double out[3]) {
    double hard[3];
    int edge0 = row.creaseEdge0;
    int edge1 = row.creaseEdge1;
    int neighbor0 = OppositeVertex(table, edge0, vertex);
    int neighbor1 = OppositeVertex(table, edge1, vertex);

    for (int c = 0; c < 3; ++c) {
        hard[c] = 0.75 * positions[3 * vertex + c] +
                  0.125 * positions[3 * neighbor0 + c] +
                  0.125 * positions[3 * neighbor1 + c];
    }

    double strength = Clamp01(row.weight);
    if (strength >= 1.0 - 1e-12) {
        for (int c = 0; c < 3; ++c) {
            out[c] = hard[c];
        }
        return;
    }

    double smooth[3];
    EvalSmoothVertex(table, positions, vertex, row, refined, smooth);
    for (int c = 0; c < 3; ++c) {
        out[c] = (1.0 - strength) * smooth[c] + strength * hard[c];
    }
}

bool
EvaluateDoubleImpl(VertexRuleTable const & table, double const * positions,
                   RefinedPositions & output, std::string * error) {
    if (!table.IsClassified()) {
        if (error) {
            *error = "VertexRuleTable must be classified before evaluation";
        }
        return false;
    }
    if (positions == nullptr) {
        if (error) {
            *error = "null control positions";
        }
        return false;
    }

    int const numVertices = table.NumVertices();
    int const numEdges = table.NumEdges();
    int const numFaces = table.NumFaces();

    output.vertex.assign(static_cast<size_t>(3) * numVertices, 0.0);
    output.face.assign(static_cast<size_t>(3) * numFaces, 0.0);
    output.edge.assign(static_cast<size_t>(3) * numEdges, 0.0);

    //
    //  Pass 1: face points -- uniform centroids of the parent face vertices,
    //  matching the Catmull-Clark face mask.
    //
    for (int face = 0; face < numFaces; ++face) {
        int count = table.NumFaceVertices(face);
        int const * faceVertices = table.FaceVertices(face);
        double const invCount = 1.0 / static_cast<double>(count);
        for (int c = 0; c < 3; ++c) {
            double sum = 0.0;
            for (int i = 0; i < count; ++i) {
                sum += positions[3 * faceVertices[i] + c];
            }
            output.face[3 * face + c] = sum * invCount;
        }
    }

    //
    //  Pass 2: edge points.  Hard feature edges are midpoints (the hard crease
    //  edge mask).  Smooth edges use the Catmull-Clark edge mask with vertex
    //  weights 0.25/0.25 and face-center weights 0.5/k per incident face.
    //  Semi-sharp edges blend the smooth result with the midpoint.
    //
    for (int edge = 0; edge < numEdges; ++edge) {
        int const * endpoints = table.EdgeVertices(edge);
        int vertexA = endpoints[0];
        int vertexB = endpoints[1];
        int faceCount = table.NumEdgeFaces(edge);
        double strength = Clamp01(table.EdgeSharpness(edge));

        double midpoint[3];
        for (int c = 0; c < 3; ++c) {
            midpoint[c] = 0.5 * (positions[3 * vertexA + c] +
                                  positions[3 * vertexB + c]);
        }

        if (strength >= 1.0 - 1e-12) {
            for (int c = 0; c < 3; ++c) {
                output.edge[3 * edge + c] = midpoint[c];
            }
            continue;
        }

        double faceWeight = 0.5 / static_cast<double>(faceCount);
        int const * edgeFaces = table.EdgeFaces(edge);
        for (int c = 0; c < 3; ++c) {
            double smooth = 0.25 * (positions[3 * vertexA + c] +
                                     positions[3 * vertexB + c]);
            for (int i = 0; i < faceCount; ++i) {
                smooth += faceWeight * output.face[3 * edgeFaces[i] + c];
            }
            output.edge[3 * edge + c] =
                (1.0 - strength) * smooth + strength * midpoint[c];
        }
    }

    //
    //  Pass 3: vertex points -- one refined control-vertex position per input
    //  vertex, selected from the classified row's rule.
    //
    for (int vertex = 0; vertex < numVertices; ++vertex) {
        VertexRow const & row = table.Row(vertex);
        double result[3] = {0.0, 0.0, 0.0};

        switch (row.rule) {
        case VertexRule::Smooth:
            EvalSmoothVertex(table, positions, vertex, row, output, result);
            break;

        case VertexRule::CreasePair:
            EvalCreasePairVertex(table, positions, vertex, row, output, result);
            break;

        case VertexRule::CornerBlend: {
            double base[3];
            if (row.creaseEdge0 >= 0 && row.creaseEdge1 >= 0) {
                VertexRow pairRow = row;
                pairRow.weight = kHardWeight;
                EvalCreasePairVertex(table, positions, vertex, pairRow, output, base);
            } else {
                EvalSmoothVertex(table, positions, vertex, row, output, base);
            }
            double pin = Clamp01(row.weight);
            for (int c = 0; c < 3; ++c) {
                result[c] = (1.0 - pin) * base[c] +
                            pin * positions[3 * vertex + c];
            }
            break;
        }

        case VertexRule::LinearPin:
            CopyPosition(positions, vertex, result);
            break;

        case VertexRule::NonManifoldFallback:
            if (row.creaseEdge0 >= 0 && row.creaseEdge1 >= 0) {
                EvalCreasePairVertex(table, positions, vertex, row, output, result);
            } else {
                // Conservative deterministic fallback: keep the vertex fixed so
                // non-manifold fans cannot be smoothed across disconnected shells.
                CopyPosition(positions, vertex, result);
            }
            break;
        }

        for (int c = 0; c < 3; ++c) {
            output.vertex[3 * vertex + c] = result[c];
        }
    }

    return true;
}

} // namespace

bool
BoundaryEvaluator::Evaluate(VertexRuleTable const & table,
                             float const * positions,
                             RefinedPositions & output,
                             std::string * error) {
    if (positions == nullptr) {
        if (error) {
            *error = "null float positions";
        }
        return false;
    }
    std::vector<double> doubled(static_cast<size_t>(3) * table.NumVertices());
    for (size_t i = 0; i < doubled.size(); ++i) {
        doubled[i] = static_cast<double>(positions[i]);
    }
    return EvaluateDoubleImpl(table, doubled.data(), output, error);
}

bool
BoundaryEvaluator::EvaluateDouble(VertexRuleTable const & table,
                                   double const * positions,
                                   RefinedPositions & output,
                                   std::string * error) {
    return EvaluateDoubleImpl(table, positions, output, error);
}

bool
AlignAndEvaluate(MeshInput const & mesh,
                 AlignmentPolicy const & policy,
                 RefinedPositions & output,
                 VertexRuleTable * * tableOut,
                 ClassificationReport * report,
                 std::string * error) {
    ClassificationReport localReport;
    ClassificationReport * reportPtr = report ? report : &localReport;

    std::unique_ptr<VertexRuleTable> table =
        VertexRuleTable::Classify(mesh, policy, reportPtr);
    if (!table) {
        if (error) {
            *error = "classification failed";
            for (std::string const & message : reportPtr->errors) {
                *error += ": " + message;
            }
        }
        return false;
    }

    bool evaluated = false;
    if (mesh.positionsDouble != nullptr) {
        evaluated = BoundaryEvaluator::EvaluateDouble(
            *table, mesh.positionsDouble, output, error);
    } else if (mesh.positionsFloat != nullptr) {
        evaluated = BoundaryEvaluator::Evaluate(
            *table, mesh.positionsFloat, output, error);
    } else {
        if (error) {
            *error = "MeshInput carries no positions";
        }
        evaluated = false;
    }

    if (tableOut != nullptr) {
        *tableOut = table.release();
    }
    return evaluated;
}

} // end namespace BoundaryAlign

} // end namespace OPENSUBDIV_VERSION
using namespace OPENSUBDIV_VERSION;
} // end namespace OpenSubdiv
