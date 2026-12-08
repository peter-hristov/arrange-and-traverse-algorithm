#pragma once

#include <optional>

#include "./TetMesh.h"
#include "./Arrangement.h"
#include "./ReebSpace2.h"

namespace globalregularity
{
    struct Result
    {
        int candidateEdges = 0;
        int globallyRegularEdges = 0;
        int undeterminedEdges = 0;
    };

    // An edge is globally regular if the fiber component through every point of its interior never touches a singular edge.
    // Returns nullopt if the edge is degenerate and the answer could not be determined.
    std::optional<bool> isEdgeGloballyRegular(TetMesh &tetMesh, Arrangement &singularArrangement, ReebSpace2 &reebSpace, const int edgeId);

    // Counts the globally regular edges over the whole mesh, requires the AABB trees of the singular arrangement.
    Result countGloballyRegularEdges(TetMesh &tetMesh, Arrangement &singularArrangement, ReebSpace2 &reebSpace);
}
