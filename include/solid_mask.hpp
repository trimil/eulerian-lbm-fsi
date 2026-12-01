#pragma once
// =============================================================================
//  solid_mask.hpp — Masque statique des nœuds solides à exclure
//
//  Précalcule UNE fois au boot un tableau solid_mask[c] ∈ {0,1} qui vaut 1
//  pour tous les nœuds strictement à l'intérieur de l'obstacle.
//
//  Le masque n'est ACTIF que pour solid_method ∈ {BOUNCEBACK, BOUZIDI},
//  i.e. les méthodes à frontière nette.
//
//  Brinkman (solid_method = 0) garde la dynamique partout car la pénalisation
//  volumique a besoin de u à l'intérieur du solide pour calculer la force.
//
//  Utilisation :
//    1) Appeler solid_mask_init() une fois après load_cfg
//    2) Utiliser solid_skip(c) dans tous les hot-paths :
//         if (solid_skip(c)) continue;
//
//  Avantages :
//    - is_inside_cylinder() est sqrt + double comparaison → coûteux
//    - solid_skip() est un simple load + compare → ~1 cycle
//    - Quand solid_mask_active = false, solid_skip() retourne toujours false
//      et le compilateur peut potentiellement éliminer la branche (via PGO)
// =============================================================================

#include "globals.hpp"
#include <vector>
#include <cstdint>

extern std::vector<uint8_t> solid_mask;
extern bool                 solid_mask_active;

// Initialise le masque (à appeler après load_cfg)
void solid_mask_init();

// Helper inline pour les hot-paths
inline bool solid_skip(int c) noexcept {
    return solid_mask_active && (solid_mask[c] != 0);
}

inline bool solid_skip_ij(int i, int j) noexcept {
    return solid_skip(j * NX + i);
}
