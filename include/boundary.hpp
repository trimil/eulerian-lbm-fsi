#pragma once
// =============================================================================
//  boundary.hpp — Conditions aux limites Zou-He (non templaté)
// =============================================================================

#include "globals.hpp"

// rho_next : densité au temps n+1 pour la reconstruction de sortie.
void apply_bc(int iter, const double* rho_next = nullptr);
