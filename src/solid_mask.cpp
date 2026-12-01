// =============================================================================
//  solid_mask.cpp
// =============================================================================
#include "solid_mask.hpp"
#include <cstdio>

std::vector<uint8_t> solid_mask;
bool solid_mask_active = false;

void solid_mask_init()
{
    solid_mask.assign(NUM, 0);

    if (!is_obstacle || solid_method == SolidMethod::NONE) {
        solid_mask_active = false;
        std::printf("[SolidMask] DÉSACTIVÉ (pas d'obstacle)\n");
        return;
    }

    if (solid_method == SolidMethod::BRINKMAN) {
        solid_mask_active = false;
        std::printf("[SolidMask] DÉSACTIVÉ (pénalisation volumique Brinkman : "
                    "collision + streaming conservés dans l'obstacle)\n");
        return;
    }

    // BOUNCEBACK / BOUZIDI : frontière nette, dynamique gelée dans l'obstacle
    int n_solid = 0;
    for (int j = 0; j < NY; ++j)
    for (int i = 0; i < NX; ++i) {
        if (is_solid_geom(i, j)) {           // disque ∪ pied rigide étendu
            solid_mask[j * NX + i] = 1;
            ++n_solid;
        }
    }

    // Gel des nœuds solides à l'état de repos : macro forcés et populations
    // à l'équilibre. collide/stream les sautent ensuite (cf. lbm_core.hpp),
    // donc ces valeurs restent figées ; elles ne sont jamais lues par
    // apply_after_stream (BB/Bouzidi ne lisent f2 que côté fluide).
    for (int c = 0; c < NUM; ++c) {
        if (!solid_mask[c]) continue;
        ux[c] = 0.0;  uy[c] = 0.0;
        rho[c] = rho_f;  pressure[c] = rho_f * cs2;
        for (int k = 0; k < NPOP; ++k) {
            const double fk = feq_d2q9(k, rho_f, 0.0, 0.0);
            f[c*NPOP+k] = fk;  f2[c*NPOP+k] = fk;
        }
    }

    solid_mask_active = true;
    std::printf("[SolidMask] ACTIF — %d nœuds gelés sur %d (%.2f%% du domaine, D_lat ≈ %.1f)\n",
                n_solid, NUM, 100.0 * n_solid / NUM,
                2.0 * obstacle_radius / dx);
    std::printf("[SolidMask]   - collide  : skipped à l'intérieur du cylindre\n"
                "[SolidMask]   - stream   : skipped à l'intérieur du cylindre\n"
                "[SolidMask]   - macro    : u=0, rho/p de repos forcés à l'intérieur\n"
                "[SolidMask]   - elastic  : forces F zérotées à l'intérieur\n");
}
