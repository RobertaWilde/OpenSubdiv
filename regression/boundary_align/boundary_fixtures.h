//  Owned mesh fixtures for the boundary-alignment regression suite and CLI tool.
//  Each factory covers one of the mandated boundary cases:
//    - full boundary grid      : MakeFullBoundaryGrid()
//    - single corner point     : MakeSingleCornerPatch() / MakeSingleQuad()
//    - crease mark conflict    : MakeCreaseConflict()
//    - non-manifold adjacency  : MakeNonManifold()
//  plus a duplicated-vertex seam mesh and the 1M-control-point perf grid.
//
#ifndef BOUNDARY_ALIGN_FIXTURES_H
#define BOUNDARY_ALIGN_FIXTURES_H

#include <opensubdiv/boundaryalign/boundaryAlign.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <initializer_list>
#include <vector>

namespace boundary_align_test {

using OpenSubdiv::BoundaryAlign::MeshInput;

constexpr double kFixturePi = 3.14159265358979323846;

/// Owning builder that keeps all arrays alive for the lifetime of the fixture.
struct MeshBuilder {
    std::vector<double> positions;
    std::vector<int> numVertsPerFace;
    std::vector<int> faceVertexIndices;

    std::vector<int> creasePairs;
    std::vector<double> creaseWeights;

    std::vector<int> cornerVertices;
    std::vector<double> cornerWeights;

    std::vector<int> seamPairs;

    int AddVertex(double x, double y, double z = 0.0) {
        int id = static_cast<int>(positions.size() / 3);
        positions.push_back(x);
        positions.push_back(y);
        positions.push_back(z);
        return id;
    }

    void AddFace(std::initializer_list<int> vertices) {
        numVertsPerFace.push_back(static_cast<int>(vertices.size()));
        for (int id : vertices) {
            faceVertexIndices.push_back(id);
        }
    }

    void AddCrease(int vertexA, int vertexB, double weight) {
        if (vertexA > vertexB) {
            std::swap(vertexA, vertexB);
        }
        creasePairs.push_back(vertexA);
        creasePairs.push_back(vertexB);
        creaseWeights.push_back(weight);
    }

    void AddCorner(int vertex, double weight) {
        cornerVertices.push_back(vertex);
        cornerWeights.push_back(weight);
    }

    void AddSeam(int vertexA, int vertexB) {
        seamPairs.push_back(vertexA);
        seamPairs.push_back(vertexB);
    }

    /// Build a non-owning MeshInput view bound to this builder's storage.
    MeshInput Input() const {
        MeshInput mesh;
        mesh.numVertices = static_cast<int>(positions.size() / 3);
        mesh.numFaces = static_cast<int>(numVertsPerFace.size());
        mesh.numVertsPerFace = numVertsPerFace.data();
        mesh.faceVertexIndices = faceVertexIndices.data();
        mesh.positionsDouble = positions.data();

        mesh.numCreaseMarks = static_cast<int>(creaseWeights.size());
        mesh.creasePairs = creasePairs.data();
        mesh.creaseWeights = creaseWeights.data();

        mesh.numCornerMarks = static_cast<int>(cornerWeights.size());
        mesh.cornerVertices = cornerVertices.data();
        mesh.cornerWeights = cornerWeights.data();

        mesh.numSeamPairs = static_cast<int>(seamPairs.size() / 2);
        mesh.seamPairs = seamPairs.data();
        return mesh;
    }
};

/// Unit square as a single quad: the atomic boundary/corner reference case.
MeshBuilder MakeSingleQuad() {
    MeshBuilder mesh;
    mesh.AddVertex(0.0, 0.0, 0.0); // 0
    mesh.AddVertex(1.0, 0.0, 0.0); // 1
    mesh.AddVertex(1.0, 1.0, 0.0); // 2
    mesh.AddVertex(0.0, 1.0, 0.0); // 3
    mesh.AddFace({0, 1, 2, 3});
    return mesh;
}

/// Regular quad grid with (nx+1)*(ny+1) vertices and nx*ny quads.
/// Vertex id = j*(nx+1) + i at coordinate (i/nx*size, j/ny*size, z).
MeshBuilder MakeGrid(int nx, int ny, double size = 1.0, double z = 0.0) {
    MeshBuilder mesh;
    int stride = nx + 1;
    for (int j = 0; j <= ny; ++j) {
        for (int i = 0; i <= nx; ++i) {
            double x = size * static_cast<double>(i) / nx;
            double y = size * static_cast<double>(j) / ny;
            mesh.AddVertex(x, y, z);
        }
    }
    for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
            int v00 = j * stride + i;
            int v10 = j * stride + (i + 1);
            int v11 = (j + 1) * stride + (i + 1);
            int v01 = (j + 1) * stride + i;
            mesh.AddFace({v00, v10, v11, v01});
        }
    }
    return mesh;
}

/// Case 1: a complete grid with all four boundary sides and a closed boundary
/// loop (8x8 quads, 81 control vertices, 32 boundary vertices, 4 corners).
MeshBuilder MakeFullBoundaryGrid() {
    return MakeGrid(8, 8, 1.0);
}

/// Case 2: a 2x2 patch with exactly ONE explicitly weighted corner (vertex 0).
/// Under the OpenSubdiv EDGE_ONLY profile only that vertex is a hard corner; the
/// other three topological corners stay on the smooth boundary curve.
MeshBuilder MakeSingleCornerPatch() {
    MeshBuilder mesh = MakeGrid(2, 2, 1.0);
    mesh.AddCorner(0, 1.0);
    return mesh;
}

/// Case 3: contradictory crease/corner markings:
///   - edge (0,1) declared twice with weights 0.3 and 1.0 (duplicate mismatch);
///   - boundary edge (1,2) carries a soft 0.5 mark (boundary override conflict);
///   - corner vertex 2 has a weight while its two boundary edges are sharp
///     (corner-vs-crease precedence);
///   - corner vertex 6 is declared twice with weights 0.4 and 1.0.
MeshBuilder MakeCreaseConflict() {
    MeshBuilder mesh = MakeGrid(2, 2, 1.0);

    mesh.AddCrease(0, 1, 0.3);
    mesh.AddCrease(0, 1, 1.0);

    mesh.AddCrease(1, 2, 0.5);

    mesh.AddCorner(2, 1.0);

    mesh.AddCorner(6, 0.4);
    mesh.AddCorner(6, 1.0);

    return mesh;
}

/// Case 4: non-manifold adjacency:
///   - three quad fins sharing the edge (0,1) (an edge with 3 incident faces),
///     with a conflicting soft crease mark on that shared edge;
///   - a bow-tie pair of quads sharing exactly vertex 8 (split face fan).
MeshBuilder MakeNonManifold() {
    MeshBuilder mesh;

    int sharedA = mesh.AddVertex(0.0, 0.0, 0.0); // 0
    int sharedB = mesh.AddVertex(0.0, 0.0, 1.0); // 1

    double angles[3] = {0.0, 2.0 * kFixturePi / 3.0, 4.0 * kFixturePi / 3.0};
    for (int i = 0; i < 3; ++i) {
        double ux = std::cos(angles[i]);
        double uy = std::sin(angles[i]);
        int bottomOuter = mesh.AddVertex(ux, uy, 0.0); // Q_i: 3 + 2i
        int topOuter = mesh.AddVertex(ux, uy, 1.0);    // P_i: 2 + 2i
        mesh.AddFace({sharedA, sharedB, topOuter, bottomOuter});
    }

    // Soft mark on the non-manifold shared edge: must resolve to hard.
    mesh.AddCrease(sharedA, sharedB, 0.5);

    // Bow-tie: two squares in perpendicular planes sharing only vertex 8.
    int bowCenter = mesh.AddVertex(5.0, 5.0, 0.0); // 8
    int a1 = mesh.AddVertex(6.0, 5.0, 0.0);        // 9
    int a2 = mesh.AddVertex(6.0, 6.0, 0.0);        // 10
    int a3 = mesh.AddVertex(5.0, 6.0, 0.0);        // 11
    mesh.AddFace({bowCenter, a1, a2, a3});

    int b1 = mesh.AddVertex(5.0, 5.0, 1.0);        // 12
    int b2 = mesh.AddVertex(4.0, 5.0, 1.0);        // 13
    int b3 = mesh.AddVertex(4.0, 5.0, 0.0);        // 14
    mesh.AddFace({bowCenter, b1, b2, b3});

    return mesh;
}

/// Seam fixture: two 2x2 patches placed side by side with a coincident boundary
/// column represented by distinct (duplicated) vertices -- the typical DCC seam
/// between separately authored pieces.  Seam pairs link the matching ids.
MeshBuilder MakeSeamGrid() {
    MeshBuilder mesh;

    // Patch A: x in [0,1], y in [0,1], 3x3 vertices, ids 0..8.
    for (int j = 0; j <= 2; ++j) {
        for (int i = 0; i <= 2; ++i) {
            mesh.AddVertex(static_cast<double>(i) * 0.5,
                           static_cast<double>(j) * 0.5, 0.0);
        }
    }
    for (int j = 0; j < 2; ++j) {
        for (int i = 0; i < 2; ++i) {
            int v00 = j * 3 + i;
            mesh.AddFace({v00, v00 + 1, v00 + 4, v00 + 3});
        }
    }

    // Patch B: x in [1,2], y in [0,1], 3x3 vertices, ids 9..17.
    int baseB = static_cast<int>(mesh.positions.size() / 3); // 9
    for (int j = 0; j <= 2; ++j) {
        for (int i = 0; i <= 2; ++i) {
            mesh.AddVertex(1.0 + static_cast<double>(i) * 0.5,
                           static_cast<double>(j) * 0.5, 0.0);
        }
    }
    for (int j = 0; j < 2; ++j) {
        for (int i = 0; i < 2; ++i) {
            int v00 = baseB + j * 3 + i;
            mesh.AddFace({v00, v00 + 1, v00 + 4, v00 + 3});
        }
    }

    // Right column of A: ids 2, 5, 8 (i=2).  Left column of B: baseB+0, +3, +6.
    mesh.AddSeam(2, baseB + 0);
    mesh.AddSeam(5, baseB + 3);
    mesh.AddSeam(8, baseB + 6);
    return mesh;
}

/// Performance grid with (side+1)^2 control vertices.  side=999 gives exactly
/// 1,000,000 control points and ~2M edges / ~1M quads.
MeshBuilder MakePerfGrid(int side = 999) {
    return MakeGrid(side, side, 100.0);
}

/// Find an edge id by its unordered endpoint pair in a classified table (-1 if
/// absent).
inline int FindEdge(OpenSubdiv::BoundaryAlign::VertexRuleTable const & table,
                    int vertexA, int vertexB) {
    if (vertexA > vertexB) {
        std::swap(vertexA, vertexB);
    }
    for (int edge = 0; edge < table.NumEdges(); ++edge) {
        int const * endpoints = table.EdgeVertices(edge);
        int a = endpoints[0];
        int b = endpoints[1];
        if (a > b) {
            std::swap(a, b);
        }
        if (a == vertexA && b == vertexB) {
            return edge;
        }
    }
    return -1;
}

} // namespace boundary_align_test

#endif // BOUNDARY_ALIGN_FIXTURES_H
