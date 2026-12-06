# OpenSubdiv Boundary Alignment (`boundaryalign`)

Table-driven alignment of Catmull-Clark boundary/corner rules with mainstream
DCC conventions, plus difference comparison against the real Far evaluation.

The feature request behind this module (Chinese):

> 细分曲面在边界处的规则与主流 DCC 不一致，接缝明显。为 OpenSubdiv 增加边界与角点的
> 规则对齐（边界插值、角点权重、锐边标记）与差异比对；结构上必须有
> 「顶点-类型-权重-邻接」表并在评估前分类；100 万控制点一次评估不超过 3 s；
> 边界逐条覆盖全边界网格、单角点、锐边标记冲突、非流形邻接。

Mapping to the implementation:

| Requirement | Implementation |
| --- | --- |
| 顶点-类型-权重-邻接 table, classified before evaluation | `BoundaryAlign::VertexRuleTable` / `VertexRow` (`boundaryAlign.h`), `VertexRuleTable::Classify` in `boundaryTable.cpp`; CSV columns `vertex,type,weight,adjacency` |
| Boundary interpolation alignment | `BoundaryInterpolation::{SmoothCurve, CornerInterpolating, Linear}` with presets `AlignmentPolicy::OsdEdgeOnly`, `OsdEdgeAndCorner`, `DccAligned` |
| Corner weights | `MeshInput::cornerVertices/cornerWeights`, `VertexKind::Corner` / `BoundaryCorner`, continuous `CornerBlend` mask |
| Crease marking + conflicts | duplicate crease/corner detection, boundary/non-manifold implied hardening, corner-vs-crease precedence; `ClassificationReport::conflicts` |
| Difference comparison | `BoundaryDiff` (metrics + worst entries + seam gap); CLI `osd_boundary_diff` cross-checks against `Far::PrimvarRefiner` |
| 1M control points <= 3 s | `regression/boundary_align/boundary_perf` (measured ~0.07 s evaluation on the reference container) |
| Four boundary cases | `regression/boundary_align/boundary_align_test.cpp`: full grid, single corner, crease conflict, non-manifold (+ seam) |

Build and test from the repository root:

```bash
# One-command clean verification (configure + build + 277 checks + perf + diff):
regression/boundary_align/verify_boundary_checks.sh

# Or with an existing CMake build:
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build -R boundary --output-on-failure
build/bin/osd_boundary_diff --csv boundary_table.csv
build/bin/boundary_perf
```

The core library (`boundaryTable.cpp`, `boundaryEvaluator.cpp`,
`boundaryDiff.cpp`) is standard C++17 and has no OpenSubdiv dependencies; the
test and CLI link the existing `sdc`/`vtr`/`far` object libraries for the
reference cross-validation. See `documentation/boundary_alignment.rst` for the
full design and numerical notes.
