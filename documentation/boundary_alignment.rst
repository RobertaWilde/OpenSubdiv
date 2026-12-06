Boundary and Corner Rule Alignment
==================================

.. contents::
   :local:

Overview
--------

Catmull-Clark subdivision at mesh boundaries is governed by a small set of rules
that differ between OpenSubdiv's default boundary handling and the conventions
used by mainstream DCC applications (Maya, Blender, 3ds Max).  The most
visible symptom is a seam or a rounded/pinched boundary corner when an
OpenSubdiv evaluation is compared with a DCC-authored result, or when two mesh
pieces sharing a boundary are evaluated with inconsistent markings.

The ``opensubdiv/boundaryalign`` module adds an explicit, auditable alignment
layer on top of the existing subdivision machinery:

* a mandatory **vertex / type / weight / adjacency table**
  (``BoundaryAlign::VertexRuleTable``) that classifies every control vertex
  *before* evaluation;
* aligned boundary interpolation profiles (smooth cubic boundary curve,
  corner-interpolating / pinned corners, and linear boundary refinement);
* first-class **corner weights** (explicit vertex sharpness with continuous
  semi-sharp blending and hard pinning);
* **crease marking conflict** detection and deterministic resolution
  (duplicate/contradictory crease declarations, corner-vs-crease precedence,
  boundary and non-manifold implied sharpness);
* a **difference comparison** API and CLI (``osd_boundary_diff``) that
  cross-validates the table-driven evaluator against the real
  ``Far::TopologyRefiner`` / ``Far::PrimvarRefiner`` pipeline and reports the
  alignment delta between profiles;
* a performance gate (``boundary_perf``): one evaluation of a mesh with
  1,000,000 control points completes well under the 3 s limit.

The core module is standard C++17 with no dependencies on the rest of
OpenSubdiv; the regression suite and CLI additionally link the Far/Sdc
libraries for reference comparison.

The Vertex-Rule Table
---------------------

``VertexRuleTable::Classify(mesh, policy, report)`` is the single classification
phase.  It builds the canonical edge topology (edges are unordered vertex
pairs), the edge/face and vertex/edge/face CSR adjacency, resolves all feature
weights, and emits one ``VertexRow`` per control vertex:

.. code-block:: cpp

    struct VertexRow {
        int vertex;                       // 顶点 (control vertex id / row key)
        VertexKind kind;                  // 类型
        VertexRule rule;                  // concrete evaluation mask
        double weight;                    // 权重 (normalized effective weight)
        int faceCount, edgeCount;
        int boundaryEdgeCount, sharpEdgeCount;
        int creaseEdge0, creaseEdge1;     // governing feature edge pair
        int adjacencyOffset, adjacencyCount;
        uint32_t conflictFlags;
    };

The flattened neighbor ids are available through ``VertexRuleTable::Neighbors``
and the table can be exported as CSV with columns
``vertex,type,weight,adjacency`` (``VertexRuleTable::ToCsv`` / ``WriteCsv``).

The classified types are:

* ``interior`` -- manifold interior vertex using the smooth Catmull-Clark mask;
* ``boundary`` -- manifold boundary vertex on a constrained smooth boundary
  span (the two boundary edges form the governing crease pair);
* ``boundary_corner`` -- topological corner (exactly one incident face and two
  boundary edges) pinned by the corner-interpolating policy;
* ``crease`` -- vertex governed by a (semi-)sharp interior crease edge pair;
* ``corner`` -- explicit corner weight, or more than two sharp incident edges
  (OpenSubdiv's ``RULE_CORNER``);
* ``non_manifold`` -- an edge with more than two incident faces, or a vertex
  whose incident face fan splits into multiple components (bow-tie / shells
  sharing only a vertex).

Evaluation never re-derives types from raw marks: ``BoundaryEvaluator`` consumes
only a classified table, which enforces the "classify before evaluate"
structure.

Rule Profiles
-------------

``AlignmentPolicy`` provides three presets that map directly onto OpenSubdiv's
``Sdc::Options::VtxBoundaryInterpolation`` modes:

``OsdEdgeOnly()``
    Boundary edges are forced to hard creases and boundary vertices use the
    ``0.75`` self / ``0.125`` / ``0.125`` crease mask, i.e. the boundary is a
    uniform cubic B-spline (Catmull-Clark crease) curve.  Topological corners
    are rounded unless they carry an explicit corner weight.  This is the
    common Far/Bfr and regression default (``VTX_BOUNDARY_EDGE_ONLY``).

``OsdEdgeAndCorner()``
    The same smooth boundary curve, but topological corner vertices are
    sharpened and pinned to their control positions
    (``VTX_BOUNDARY_EDGE_AND_CORNER``).

``DccAligned()``
    The mainstream-DCC alignment profile: corner-interpolating boundaries with
    weighted corner support, deterministic conflict resolution and
    seam-consistent hard boundary constraints.  For hard marks it is numerically
    identical to ``OsdEdgeAndCorner`` and to the corresponding Far evaluation.

The evaluator reproduces the exact mask composition used by
``Far::PrimvarRefiner`` for one uniform refinement level: face points are face
centroids; edge points use the Catmull-Clark edge mask (``0.25``/``0.25`` on the
endpoints and ``0.5/k`` per incident face center, or the midpoint for hard
creases); vertex points use the smooth mask
``(n-2)/n`` self, ``1/n^2`` on each opposite parent neighbor and ``1/n^2`` on
each incident face center, or the crease pair mask / identity corner mask.
Semi-sharp weights blend continuously between the smooth and hard masks.

Conflict Handling
-----------------

``ClassificationReport::conflicts`` records every detected marking conflict with
its resolution:

* ``DuplicateCreaseMismatch`` -- the same edge is declared as a crease more than
  once with different sharpness; resolved by the strongest (maximum) weight.
* ``DuplicateCornerMismatch`` -- the same vertex is declared as a corner with
  different weights; resolved by the maximum.
* ``BoundaryCreaseOverride`` -- a soft user mark on a boundary edge is
  overridden by the implied hard boundary constraint (boundary continuity is
  authoritative, matching OpenSubdiv forcing boundary edges to infinite
  sharpness).
* ``CornerAndCrease`` -- an explicit corner weight coexists with a sharp crease
  pair; corner precedence applies (matching
  ``Sdc::Crease::DetermineVertexVertexRule``).
* ``NonManifoldFeature`` -- a finite mark on an edge with more than two faces is
  resolved hard; non-manifold vertices use a conservative pair/pin fallback so
  evaluation stays finite and deterministic.

Boundary Coverage
-----------------

The regression suite ``regression/boundary_align/boundary_align_test.cpp`` covers
the required boundary cases one by one:

* **Full boundary grid** -- an 8x8 quad grid (81 vertices, 144 edges, 32
  boundary edges, 32 boundary vertices, 4 corners).  Asserts the table counts,
  the closed boundary loop adjacency, analytic straight-boundary values and
  exact agreement with Far for both ``EDGE_ONLY`` and ``EDGE_AND_CORNER``.
* **Single corner point** -- a 2x2 patch with exactly one explicitly weighted
  corner; asserts exactly one ``corner`` row, the pinned value, the rounded
  behavior of the other three topological corners and the three-point alignment
  delta versus the DCC profile.  The atomic single-quad case additionally checks
  the hand-derived ``(0.125, 0.125)`` corner refinement and weighted-corner
  blending (``w=0.5`` -> ``(0.0625, 0.0625)``).
* **Crease mark conflict** -- duplicate crease weights, a soft boundary mark,
  corner-vs-crease and duplicate corner declarations; asserts every conflict
  kind is reported, the resolved weights are hard, evaluation is finite and
  bit-reproducible across runs, and the result matches Far fed the same marks.
* **Non-manifold adjacency** -- three quad fins sharing one edge (3 incident
  faces, with a conflicting soft crease) plus a bow-tie pair of quads sharing
  one vertex; asserts ``non_manifold`` rows/edges, the shared edge midpoint,
  pinned fallback positions and agreement with Far to float precision.
* **Seam consistency** -- two grid patches sharing a coincident boundary column
  through duplicated vertex ids; the evaluated seam gap is exactly ``0``.

Difference Comparison and Tools
-------------------------------

``BoundaryDiff`` compares two equally sized evaluations and reports max / mean /
RMS distance, the number of points over a tolerance and the largest entries;
``BoundaryDiff::SeamMaxGap`` checks correspondence pairs.  The CLI
``osd_boundary_diff`` runs all scenarios, prints the classified table summary
and conflicts, cross-checks the table engine against the real Far pipeline and
prints the DCC-aligned minus OpenSubdiv-``EDGE_ONLY`` alignment delta.  It can
also export the grid table with ``--csv PATH``.

Build and run:

.. code-block:: bash

    # One-command verification (CPU-only Release build + all checks):
    regression/boundary_align/verify_boundary_checks.sh

    # Or drive CMake/CTest manually:
    cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
    cmake --build build --parallel
    ctest --test-dir build -R boundary --output-on-failure
    build/bin/osd_boundary_diff
    build/bin/boundary_perf

In minimal containers without the GLFW/Xxf86vm development packages, configure
with ``-DNO_OPENGL=ON`` (or ``-DNO_GLFW=ON``); the boundary module and its
tests are CPU-only and do not depend on OpenGL.

Measured Performance
--------------------

On a 16-core Linux container (g++ 15, Release, ``-O3``), the
``boundary_perf`` fixture (a 1000x1000-vertex grid with exactly 1,000,000
control points, 1,998,000 edges and 998,001 faces) reports:

* classification into the table: about ``0.32 s``;
* one full evaluation (all vertex/face/edge child positions, including output
  allocation): about ``0.06-0.07 s`` -- roughly 45x inside the ``3 s`` gate;
* throughput above ``14`` million control points per second for the evaluation
  pass.

The gate is asserted by the ``boundary_perf`` executable (exit code non-zero if
the single evaluation exceeds ``--threshold`` seconds, default 3.0) and
registered as a CTest test.

API Example
-----------

.. code-block:: cpp

    using namespace OpenSubdiv::BoundaryAlign;

    MeshInput mesh;                 // fill topology / positions / marks
    mesh.numVertices = V;
    mesh.numVertsPerFace = faceSizes.data();
    mesh.faceVertexIndices = faceVerts.data();
    mesh.positionsDouble = positions.data();
    // ... creasePairs/creaseWeights, cornerVertices/cornerWeights ...

    ClassificationReport report;
    auto table = VertexRuleTable::Classify(mesh, AlignmentPolicy::DccAligned(),
                                          &report);

    RefinedPositions refined;
    BoundaryEvaluator::EvaluateDouble(*table, mesh.positionsDouble, refined);

    DiffReport diff = BoundaryDiff::ComparePositions(
        referencePositions.data(), refined.vertex.data(), V, 1e-5);

    std::string csv = table->ToCsv(); // vertex,type,weight,adjacency table

See ``opensubdiv/boundaryalign/boundaryAlign.h`` for the complete API and
``regression/boundary_align/`` for the fixtures, tests, performance gate and
CLI.
