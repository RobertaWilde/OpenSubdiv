//  Bridge to the real OpenSubdiv Far evaluation, used as the reference side of
//  the boundary rule difference comparison.  It converts a boundary_align
//  MeshInput into a Far::TopologyDescriptor, refines one uniform level and runs
//  Far::PrimvarRefiner.  With the default vertex ordering the first NumVertices
//  output triples are the refined positions of the control vertices in base id
//  order -- exactly the block produced by BoundaryEvaluator::vertex.
//
#ifndef BOUNDARY_ALIGN_OSD_REFERENCE_H
#define BOUNDARY_ALIGN_OSD_REFERENCE_H

#include <opensubdiv/far/primvarRefiner.h>
#include <opensubdiv/far/topologyDescriptor.h>
#include <opensubdiv/far/topologyRefinerFactory.h>
#include <opensubdiv/sdc/options.h>

#include "boundary_fixtures.h"

#include <vector>

namespace boundary_align_test {

struct OsdVec3 {
    float value[3];

    OsdVec3() { value[0] = value[1] = value[2] = 0.0f; }
    OsdVec3(float x, float y, float z) {
        value[0] = x;
        value[1] = y;
        value[2] = z;
    }

    void Clear() { value[0] = value[1] = value[2] = 0.0f; }

    void AddWithWeight(OsdVec3 const & source, float weight) {
        for (int c = 0; c < 3; ++c) {
            value[c] += weight * source.value[c];
        }
    }
};

struct OsdLevel1Reference {
    int numVertices = 0;   // base control vertices
    int numFacePoints = 0;
    int numEdgePoints = 0;

    /// Refined control-vertex positions, length 3*numVertices (base id order).
    std::vector<double> vertexPoints;

    /// Full PrimvarRefiner output in [vertex | face | edge] block order.
    std::vector<double> orderedPoints;
};

/// Evaluate \p mesh with the real Far pipeline using the given vertex boundary
/// interpolation mode.  Returns false if the refiner could not be created.
inline bool EvaluateWithOpenSubdiv(
    OpenSubdiv::BoundaryAlign::MeshInput const & mesh,
    OpenSubdiv::Sdc::Options::VtxBoundaryInterpolation boundaryMode,
    OsdLevel1Reference & reference) {

    int const numVertices = mesh.numVertices;
    int const numFaces = mesh.numFaces;

    std::vector<float> creaseWeights;
    creaseWeights.reserve(mesh.numCreaseMarks);
    for (int i = 0; i < mesh.numCreaseMarks; ++i) {
        creaseWeights.push_back(static_cast<float>(mesh.creaseWeights[i]));
    }
    std::vector<float> cornerWeights;
    cornerWeights.reserve(mesh.numCornerMarks);
    for (int i = 0; i < mesh.numCornerMarks; ++i) {
        cornerWeights.push_back(static_cast<float>(mesh.cornerWeights[i]));
    }

    OpenSubdiv::Far::TopologyDescriptor descriptor;
    descriptor.numVertices = numVertices;
    descriptor.numFaces = numFaces;
    descriptor.numVertsPerFace = mesh.numVertsPerFace;
    descriptor.vertIndicesPerFace =
        reinterpret_cast<OpenSubdiv::Far::Index const *>(mesh.faceVertexIndices);

    descriptor.numCreases = mesh.numCreaseMarks;
    descriptor.creaseVertexIndexPairs =
        reinterpret_cast<OpenSubdiv::Far::Index const *>(mesh.creasePairs);
    descriptor.creaseWeights = creaseWeights.data();

    descriptor.numCorners = mesh.numCornerMarks;
    descriptor.cornerVertexIndices =
        reinterpret_cast<OpenSubdiv::Far::Index const *>(mesh.cornerVertices);
    descriptor.cornerWeights = cornerWeights.data();

    descriptor.numHoles = 0;
    descriptor.holeIndices = nullptr;
    descriptor.isLeftHanded = mesh.isLeftHanded;
    descriptor.numFVarChannels = 0;
    descriptor.fvarChannels = nullptr;

    OpenSubdiv::Sdc::Options options;
    options.SetVtxBoundaryInterpolation(boundaryMode);

    OpenSubdiv::Far::TopologyRefinerFactory<OpenSubdiv::Far::TopologyDescriptor>::Options
        factoryOptions(OpenSubdiv::Sdc::SCHEME_CATMARK, options);

    OpenSubdiv::Far::TopologyRefiner * refiner =
        OpenSubdiv::Far::TopologyRefinerFactory<OpenSubdiv::Far::TopologyDescriptor>::
            Create(descriptor, factoryOptions);
    if (refiner == nullptr) {
        return false;
    }

    OpenSubdiv::Far::TopologyRefiner::UniformOptions refineOptions(1);
    refineOptions.fullTopologyInLastLevel = true;
    refiner->RefineUniform(refineOptions);

    int const level1Vertices = refiner->GetLevel(1).GetNumVertices();
    reference.numVertices = numVertices;
    reference.numFacePoints = refiner->GetLevel(1).GetNumFaces();
    reference.numEdgePoints = refiner->GetLevel(1).GetNumEdges();

    std::vector<OsdVec3> source(numVertices);
    for (int v = 0; v < numVertices; ++v) {
        double x = mesh.positionsDouble ? mesh.positionsDouble[3 * v + 0]
                                        : mesh.positionsFloat[3 * v + 0];
        double y = mesh.positionsDouble ? mesh.positionsDouble[3 * v + 1]
                                        : mesh.positionsFloat[3 * v + 1];
        double z = mesh.positionsDouble ? mesh.positionsDouble[3 * v + 2]
                                        : mesh.positionsFloat[3 * v + 2];
        source[v] = OsdVec3(static_cast<float>(x), static_cast<float>(y),
                            static_cast<float>(z));
    }

    std::vector<OsdVec3> refined(level1Vertices);
    OpenSubdiv::Far::PrimvarRefiner primvarRefiner(*refiner);
    primvarRefiner.Interpolate(1, source, refined);

    reference.orderedPoints.resize(static_cast<size_t>(3) * level1Vertices);
    reference.vertexPoints.resize(static_cast<size_t>(3) * numVertices);
    for (int i = 0; i < level1Vertices; ++i) {
        for (int c = 0; c < 3; ++c) {
            reference.orderedPoints[3 * i + c] =
                static_cast<double>(refined[i].value[c]);
        }
    }
    for (int v = 0; v < numVertices; ++v) {
        for (int c = 0; c < 3; ++c) {
            reference.vertexPoints[3 * v + c] =
                static_cast<double>(refined[v].value[c]);
        }
    }

    delete refiner;
    return true;
}

} // namespace boundary_align_test

#endif // BOUNDARY_ALIGN_OSD_REFERENCE_H
