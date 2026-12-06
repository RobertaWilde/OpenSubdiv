#include "boundaryAlign.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <cstdio>
#include <sstream>

namespace OpenSubdiv {
namespace OPENSUBDIV_VERSION {

namespace BoundaryAlign {

DiffReport
BoundaryDiff::ComparePositions(double const * reference,
                               double const * actual,
                               int pointCount,
                               double tolerance,
                               int maxWorstEntries) {
    DiffReport report;
    report.pointCount = pointCount;
    report.tolerance = tolerance;

    if (reference == nullptr || actual == nullptr || pointCount <= 0) {
        return report;
    }

    double sumDistance = 0.0;
    double sumSquared = 0.0;

    // Keep the largest distances in a small descending-sorted list.
    std::vector<DiffReport::Entry> worst;
    worst.reserve(static_cast<size_t>(std::max(1, maxWorstEntries)));

    for (int i = 0; i < pointCount; ++i) {
        double dx = actual[3 * i + 0] - reference[3 * i + 0];
        double dy = actual[3 * i + 1] - reference[3 * i + 1];
        double dz = actual[3 * i + 2] - reference[3 * i + 2];
        double distance = std::sqrt(dx * dx + dy * dy + dz * dz);

        report.maxAbs = std::max(report.maxAbs, distance);
        sumDistance += distance;
        sumSquared += distance * distance;
        if (distance > tolerance) {
            report.exceedTolerance += 1;
        }

        DiffReport::Entry entry;
        entry.index = i;
        entry.reference[0] = reference[3 * i + 0];
        entry.reference[1] = reference[3 * i + 1];
        entry.reference[2] = reference[3 * i + 2];
        entry.actual[0] = actual[3 * i + 0];
        entry.actual[1] = actual[3 * i + 1];
        entry.actual[2] = actual[3 * i + 2];
        entry.distance = distance;

        if (maxWorstEntries > 0) {
            auto position = std::lower_bound(
                worst.begin(), worst.end(), entry.distance,
                [](DiffReport::Entry const & existing, double value) {
                    return existing.distance > value;
                });
            size_t insertAt = static_cast<size_t>(position - worst.begin());
            if (worst.size() < static_cast<size_t>(maxWorstEntries)) {
                worst.insert(worst.begin() + insertAt, entry);
            } else if (insertAt < worst.size()) {
                worst.insert(worst.begin() + insertAt, entry);
                worst.pop_back();
            }
        }
    }

    report.meanAbs = sumDistance / static_cast<double>(pointCount);
    report.rms = std::sqrt(sumSquared / static_cast<double>(pointCount));
    report.worst = std::move(worst);
    return report;
}

DiffReport
BoundaryDiff::CompareVertexPoints(RefinedPositions const & reference,
                                  RefinedPositions const & actual,
                                  double tolerance,
                                  int maxWorstEntries) {
    int count = reference.NumVertexPoints();
    if (actual.NumVertexPoints() != count) {
        DiffReport mismatched;
        mismatched.pointCount = count;
        mismatched.tolerance = tolerance;
        mismatched.exceedTolerance = count;
        mismatched.maxAbs = std::numeric_limits<double>::infinity();
        return mismatched;
    }
    return ComparePositions(reference.vertex.data(), actual.vertex.data(),
                            count, tolerance, maxWorstEntries);
}

DiffReport
BoundaryDiff::CompareOrdered(RefinedPositions const & reference,
                             RefinedPositions const & actual,
                             double tolerance,
                             int maxWorstEntries) {
    std::vector<double> refOrdered = reference.Ordered();
    std::vector<double> actOrdered = actual.Ordered();
    int count = static_cast<int>(refOrdered.size() / 3);
    if (actOrdered.size() != refOrdered.size()) {
        DiffReport mismatched;
        mismatched.pointCount = count;
        mismatched.tolerance = tolerance;
        mismatched.exceedTolerance = count;
        mismatched.maxAbs = std::numeric_limits<double>::infinity();
        return mismatched;
    }
    return ComparePositions(refOrdered.data(), actOrdered.data(),
                            count, tolerance, maxWorstEntries);
}

double
BoundaryDiff::SeamMaxGap(RefinedPositions const & evaluated,
                         int numSeamPairs,
                         int const * seamPairs) {
    double maxGap = 0.0;
    for (int i = 0; i < numSeamPairs; ++i) {
        int vertexA = seamPairs[2 * i + 0];
        int vertexB = seamPairs[2 * i + 1];
        double dx = evaluated.vertex[3 * vertexB + 0] -
                    evaluated.vertex[3 * vertexA + 0];
        double dy = evaluated.vertex[3 * vertexB + 1] -
                    evaluated.vertex[3 * vertexA + 1];
        double dz = evaluated.vertex[3 * vertexB + 2] -
                    evaluated.vertex[3 * vertexA + 2];
        maxGap = std::max(maxGap, std::sqrt(dx * dx + dy * dy + dz * dz));
    }
    return maxGap;
}

std::string
DiffReport::ToText() const {
    std::ostringstream out;
    char line[256];
    std::snprintf(line, sizeof(line),
        "diff points=%d tolerance=%.3g max=%.6g mean=%.6g rms=%.6g "
        "exceed_tol=%d passed=%s\n",
        pointCount, tolerance, maxAbs, meanAbs, rms, exceedTolerance,
        Passed() ? "yes" : "NO");
    out << line;
    int shown = 0;
    for (Entry const & entry : worst) {
        if (shown++ >= 8) {
            break;
        }
        std::snprintf(line, sizeof(line),
            "  #%d d=%.6g ref=(%.6g,%.6g,%.6g) act=(%.6g,%.6g,%.6g)\n",
            entry.index, entry.distance,
            entry.reference[0], entry.reference[1], entry.reference[2],
            entry.actual[0], entry.actual[1], entry.actual[2]);
        out << line;
    }
    return out.str();
}

} // end namespace BoundaryAlign

} // end namespace OPENSUBDIV_VERSION
using namespace OPENSUBDIV_VERSION;
} // end namespace OpenSubdiv
