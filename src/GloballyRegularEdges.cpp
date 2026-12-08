#include "./CGALTypedefs.h"

#include "./GloballyRegularEdges.h"
#include "./Fiber.h"
#include "./SeedSet.h"

#include <cmath>
#include <cstdio>
#include <unordered_set>

namespace
{
    // Definite (0) and indefinite (2) edges, regular (1) and pseudo-singular (-1) edges are crossed as regular
    bool isSingularType(const int edgeType)
    {
        return edgeType == 0 || edgeType == 2;
    }
}

std::optional<bool> globalregularity::isEdgeGloballyRegular(TetMesh &tetMesh, Arrangement &singularArrangement, ReebSpace2 &reebSpace, const int edgeId)
{
    const std::array<int, 2> &edge = tetMesh.edges[edgeId];
    const Point_2 &pa = singularArrangement.arrangementPoints[edge[0]];
    const Point_2 &pb = singularArrangement.arrangementPoints[edge[1]];

    if (pa == pb) { return std::nullopt; }

    const Segment_2 segment(pa, pb);

    // Intersect the image of the edge with the images of all other edges, sorted along the edge
    const auto allHits = singularArrangement.getIntersectedSegments2(tetMesh, segment, true);

    std::vector<std::tuple<K::FT, int, int>> hits;
    hits.reserve(allHits.size());

    for (const auto &hit : allHits)
    {
        const auto &[alpha, otherEdgeId, otherEdgeType] = hit;

        // Edges that share a vertex with us meet the image at its endpoints
        const std::array<int, 2> &other = tetMesh.edges[otherEdgeId];
        if (otherEdgeId == edgeId || other[0] == edge[0] || other[0] == edge[1] || other[1] == edge[0] || other[1] == edge[1])
        {
            continue;
        }

        const double alphaDouble = CGAL::to_double(alpha);

        // Parallel overlapping segments, we cannot order the crossings
        if (false == std::isfinite(alphaDouble)) { return std::nullopt; }

        if (alphaDouble <= 0.0 || alphaDouble >= 1.0) { continue; }

        hits.push_back(hit);
    }

    // Label the fiber a bit after f(a), before the first crossing, and a bit off the line.
    // Points exactly on f(ab) are on the boundary of the triangles incident to ab, so they are not active.
    const double startAlpha = hits.empty() ? 0.5 : CGAL::to_double(std::get<0>(hits.front())) / 2.0;

    const double ax = CGAL::to_double(pa.x());
    const double ay = CGAL::to_double(pa.y());
    const double bx = CGAL::to_double(pb.x());
    const double by = CGAL::to_double(pb.y());

    const double dx = bx - ax;
    const double dy = by - ay;
    const double offset = 1e-6;

    // The component of the fiber that goes through the edge, as a set of triangles
    std::unordered_set<int> component;

    for (const double side : {1.0, -1.0})
    {
        const std::array<double, 2> startPoint = {
            ax + startAlpha * dx - side * offset * dy,
            ay + startAlpha * dy + side * offset * dx};

        seeds::SeedSet seedSet;
        try
        {
            seedSet = seeds::computeFiberSeedSet(tetMesh, singularArrangement, reebSpace, startPoint, {});
        }
        catch (const std::runtime_error &)
        {
            continue;
        }

        for (const auto &[seedTriangleId, componentId] : seedSet)
        {
            const FiberComponent fiberComponent = FiberComponent::growFiberComponentFromSeedPair(tetMesh, startPoint, seedTriangleId, componentId);

            bool containsEdge = false;
            for (const auto &[triangleId, coordinates] : fiberComponent.trianglePointCoordinates)
            {
                const std::set<int> &vertices = tetMesh.triangles[triangleId];
                if (vertices.contains(edge[0]) && vertices.contains(edge[1]))
                {
                    containsEdge = true;
                    break;
                }
            }

            if (containsEdge)
            {
                for (const auto &[triangleId, coordinates] : fiberComponent.trianglePointCoordinates)
                {
                    component.insert(triangleId);
                }
                break;
            }
        }

        if (false == component.empty()) { break; }
    }

    if (component.empty()) { return std::nullopt; }

    // Walk along the image of the edge towards f(b), updating the component
    for (size_t groupStart = 0 ; groupStart < hits.size() ; )
    {
        size_t groupEnd = groupStart;
        while (groupEnd < hits.size() && std::get<0>(hits[groupEnd]) == std::get<0>(hits[groupStart]))
        {
            groupEnd++;
        }

        // Check all singular crossings first, in case several segments cross at the same point
        for (size_t i = groupStart ; i < groupEnd ; i++)
        {
            const auto &[alpha, otherEdgeId, otherEdgeType] = hits[i];

            if (false == isSingularType(otherEdgeType)) { continue; }

            for (const int triangleId : tetMesh.upperStarTrianglesNew[otherEdgeId])
            {
                if (component.contains(triangleId)) { return false; }
            }

            for (const int triangleId : tetMesh.lowerStarTrianglesNew[otherEdgeId])
            {
                if (component.contains(triangleId)) { return false; }
            }
        }

        for (size_t i = groupStart ; i < groupEnd ; i++)
        {
            const auto &[alpha, otherEdgeId, otherEdgeType] = hits[i];

            if (isSingularType(otherEdgeType)) { continue; }

            // We travel from f(a) to f(b), the edge is typically oriented if its first vertex is on the left
            const Point_2 &c = singularArrangement.arrangementPoints[tetMesh.edges[otherEdgeId][0]];
            const bool isDirectionLowerToUpper = CGAL::orientation(pa, pb, c) != CGAL::RIGHT_TURN;

            const std::vector<int> &minusTriangles = tetMesh.getMinusTriangles(otherEdgeId, isDirectionLowerToUpper);
            const std::vector<int> &plusTriangles = tetMesh.getPlusTriangles(otherEdgeId, isDirectionLowerToUpper);

            // The crossing happens in a different component of the fiber
            if (minusTriangles.empty() || false == component.contains(minusTriangles[0])) { continue; }

            for (const int triangleId : minusTriangles)
            {
                component.erase(triangleId);
            }

            for (const int triangleId : plusTriangles)
            {
                component.insert(triangleId);
            }
        }

        groupStart = groupEnd;
    }

    return true;
}

globalregularity::Result globalregularity::countGloballyRegularEdges(TetMesh &tetMesh, Arrangement &singularArrangement, ReebSpace2 &reebSpace)
{
    Result result;

    for (int edgeId = 0 ; edgeId < tetMesh.edges.size() ; edgeId++)
    {
        const int edgeType = tetMesh.edgeSingularTypes.at(tetMesh.edges[edgeId]);

        // Only regular edges can be globally regular, pseudo-singular edges are regular as well
        if (edgeType != 1 && edgeType != -1) { continue; }

        result.candidateEdges++;

        const std::optional<bool> isGloballyRegular = isEdgeGloballyRegular(tetMesh, singularArrangement, reebSpace, edgeId);

        if (false == isGloballyRegular.has_value())
        {
            result.undeterminedEdges++;
        }
        else if (true == isGloballyRegular.value())
        {
            result.globallyRegularEdges++;
        }
    }

    printf("There are %d globally regular edges out of %d regular edges (%d undetermined) and %ld edges in total.\n",
            result.globallyRegularEdges, result.candidateEdges, result.undeterminedEdges, tetMesh.edges.size());

    return result;
}
