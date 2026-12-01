#pragma once
// ═════════════════════════════════════════════════════════════════════════
//  muscl.h — MUSCL 2D pour le tenseur B (et version scalaire optionnelle)
//
//  Version refondue (boostée) :
//    - Buffers de travail permanents (zéro malloc en boucle)
//    - Limiteur templatisé → choix à la compilation (pas de switch chaud)
//    - Limiteurs branchless
//    - Une seule passe par étage RK2 (fusion L + flux X + flux Y + update)
//    - Vectorisation SIMD explicite
//
//  Layout : grilles plates de taille NUM = (nx+1)*(ny+1).
//           Pour ton main.cpp (sans ghost), appeler avec (nx=NX-1, ny=NY-1)
//           → taille = NX*NY = NUM. ✓
// ═════════════════════════════════════════════════════════════════════════

#include <vector>

// ── Choix du limiteur de pente ───────────────────────────────────────────
enum LimiterType { MINMOD = 0, VAN_LEER = 1, SUPERBEE = 2, MC = 3 };
enum GradMethod { GRAD_YOUNGS, GRAD_CD2, GRAD_CD4, GRAD_ISO_E4 };
extern GradMethod g_grad_method;
void muscl_set_grad_method(GradMethod m);
// Limiteur global (modifiable avant init de la simu). Reste pour compat
// avec l'ancien API : si tu changes ce flag, il faut **relancer** car
// la dispatch est faite à l'init.
extern LimiterType g_muscl_limiter;

// Indexation row-major j-first identique à l'ancien code
static inline int idx_j_first(int i, int j, int nx) noexcept {
    return j * (nx + 1) + i;
}

void MUSCL_AB2_update_B(int nx, int ny, double dx, double dt,
                        std::vector<double>& Bxx,
                        std::vector<double>& Bxy,
                        std::vector<double>& Byy,
                        const std::vector<double>& ux,
                        const std::vector<double>& uy);
void muscl_ab2_reset();
// [ARNOLDI] historique AB2 (R^{n−1} de B) et compteur de démarrage
std::vector<std::vector<double>*> muscl_state_vectors();
int& muscl_ab2_counter();


void muscl_compute_L(int nx, int ny, double dx,
                     const double* ux, const double* uy,
                     double* Lxx, double* Lxy, double* Lyx, double* Lyy,
                     int gi0 = -1, int gi1 = -1, int gj0 = -1, int gj1 = -1);

// ── BC Dirichlet (gardée pour compat scalaire) ───────────────────────────
void muscl_apply_dirichlet_bc(std::vector<double>& phi, int nx, int ny);


