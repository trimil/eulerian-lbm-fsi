#pragma once
// =============================================================================
//  obstacle_types.hpp — Types communs aux policies d'obstacle
// =============================================================================

#include "globals.hpp"

// Un lien (fluide → solide) : nœud fluide c, direction k pointant vers le solide.
// Pour Bouzidi, q est la distance fractionnaire ∈ (0,1).
struct BoundaryLink {
    int    c;
    int    k;
    double q;
};
