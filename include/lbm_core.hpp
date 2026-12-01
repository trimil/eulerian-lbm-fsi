#pragma once
// =============================================================================
//  lbm_core.hpp — Briques LBM D2Q9 partagées : ρ(φ), initialisation, streaming.
//  Le pas de temps complet (collision TRT + fermeture) est dans
//  liang_consistent_mthinc.hpp.

#include "globals.hpp"
#include "solid_mask.hpp"
#include <omp.h>

// ρ = ρ(φ) ; rho_prev garde ρ^n (diagnostic R_mm). ρ n'est JAMAIS lue dans g_i.
inline void liang_density_from_phi()
{
    const double dr = rho_2 - rho_1;
    #pragma omp parallel for schedule(static)
    for (int c = 0; c < NUM; ++c) {
        rho_prev[c] = rho[c];
        rho[c]      = rho_1 + dr*phi[c];
    }
}

// État initial : ρ = ρ(φ0) ; u et p déjà posés par init_hydro.
inline void liang_init_fields()
{
    qx_lbm.assign(NUM, 0.0);  qy_lbm.assign(NUM, 0.0);
    qx_prev.assign(NUM, 0.0); qy_prev.assign(NUM, 0.0);
    rho_prev.assign(NUM, 0.0);
    grad_rho_x.assign(NUM, 0.0); grad_rho_y.assign(NUM, 0.0);

    liang_density_from_phi();
    const double* __restrict__ pr = rho.data();
    #pragma omp parallel for schedule(static)
    for (int j = 0; j < NY; ++j)
    for (int i = 0; i < NX; ++i) {
        const int c = j*NX + i;
        rho_prev[c] = pr[c];
        grad_iso_d2q9_periodic(pr, i, j, grad_rho_x[c], grad_rho_y[c]);
        qx_lbm[c] = pr[c]*ux[c];  qy_lbm[c] = pr[c]*uy[c];
        qx_prev[c] = qx_lbm[c];   qy_prev[c] = qy_lbm[c];
    }
}

// ─────────────────────────────────────────────────────────────────────────────
//  init_lbm : g_i(x,0) = g_i^eq[ρ(φ0), u0, p0] (+ champs élastiques au repos)
// ─────────────────────────────────────────────────────────────────────────────
inline void init_lbm()
{
    f.assign(NUM * NPOP, 0.0);
    f2.assign(NUM * NPOP, 0.0);

    T.assign(NUM * 3, 0.0);
    Bxx.assign(NUM, 1.0); Bxy.assign(NUM, 0.0); Byy.assign(NUM, 1.0);
    Bxx_old.assign(NUM, 1.0); Bxy_old.assign(NUM, 0.0); Byy_old.assign(NUM, 1.0);
    sigma_s_xx.assign(NUM, 0.0); sigma_s_xy.assign(NUM, 0.0);
    sigma_s_yy.assign(NUM, 0.0);
    det_B.assign(NUM, 1.0);
    psi.assign(NUM, 0.0);
    vof_nx.assign(NUM, 0.0); vof_ny.assign(NUM, 0.0); vof_kappa.assign(NUM, 0.0);

    liang_init_fields();
    #pragma omp parallel for schedule(static)
    for (int c = 0; c < NUM; ++c) {
        for (int k = 0; k < NPOP; ++k) {
            const double fk = feq_liang(k, pressure[c], rho[c], ux[c], uy[c]);
            f[c*NPOP+k] = fk;  f2[c*NPOP+k] = fk;
        }
    }
}

// ─────────────────────────────────────────────────────────────────────────────
//  Streaming fusionné à la collision (push) : f2(x + c_i) ← post_i(x).
//  Les populations entrantes par une paroi ne sont pas écrites : elles sont
//  toutes réécrites par apply_bc (Zou-He, sortie, coins), comme en pull.
//  Pas de masque solide : solid_skip n'est actif qu'hors Brinkman, refusé
//  par la validation avec le modèle Liang-LC.
// ─────────────────────────────────────────────────────────────────────────────
inline void stream_push(int i, int j, const double* post)
{
    const bool px = (bc == BCType::TAYLOR_GREEN || bc == BCType::SHEAR
                  || bc == BCType::PERIODIC);
    const bool py = (bc == BCType::TAYLOR_GREEN || bc == BCType::PERIODIC);
    for (int k = 0; k < NPOP; ++k) {
        int ni = i + cx[k], nj = j + cy[k];
        if (ni < 0 || ni >= NX) { if (!px) continue;  ni = (ni + NX) % NX; }
        if (nj < 0 || nj >= NY) { if (!py) continue;  nj = (nj + NY) % NY; }
        f2[(nj*NX + ni)*NPOP + k] = post[k];
    }
}

// ─────────────────────────────────────────────────────────────────────────────
//  stream (pull) : f(x) ← f2(x − c_i)   (tests ; le pas complet utilise
//  stream_push dans la collision)
// ─────────────────────────────────────────────────────────────────────────────
inline void stream()
{
    const bool periodic_x = (bc == BCType::TAYLOR_GREEN || bc == BCType::SHEAR
                          || bc == BCType::PERIODIC);
    const bool periodic_y = (bc == BCType::TAYLOR_GREEN || bc == BCType::PERIODIC);

    #pragma omp parallel for schedule(static)
    for (int j = 0; j < NY; ++j)
    for (int i = 0; i < NX; ++i) {
        const int c = j*NX + i;
        if (solid_skip(c)) continue;

        for (int k = 0; k < NPOP; ++k) {
            int ni = i - cx[k];
            int nj = j - cy[k];
            if (periodic_x) ni = (ni + NX) % NX;
            if (periodic_y) nj = (nj + NY) % NY;
            // Hors domaine en y (paroi) → population inconnue, réécrite par Zou-He.
            if (ni >= 0 && ni < NX && nj >= 0 && nj < NY)
                f[c*NPOP+k] = f2[(nj*NX + ni)*NPOP + k];
        }
    }
}
