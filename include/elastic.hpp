#pragma once
// =============================================================================
//  elastic.hpp — Solveur élastique (VOF MTHINC + B MUSCL + sigma)

#include "globals.hpp"
#include "profiler.hpp"
#include "solid_mask.hpp"
// Dépendances externes
#include "muscl.h"
#include <cmath>
#include <omp.h>
#include "thinc_mthinc_POLY.hpp"
namespace elastic {

inline void refresh_active_box()
{
    if (!el_box_enabled) {
        el_i0 = 0; el_i1 = NX-1; el_j0 = 0; el_j1 = NY-1; return;
    }
    constexpr double EPS = 1e-8;
    int i0 = NX, i1 = -1, j0 = NY, j1 = -1;
    const bool has_clamp = !clamp_mask.empty();
    #pragma omp parallel for schedule(static) reduction(min:i0,j0) reduction(max:i1,j1)
    for (int j = 0; j < NY; ++j)
    for (int i = 0; i < NX; ++i) {
        const int c = j*NX + i;
        if (phi[c] > EPS || (has_clamp && clamp_mask[c])) {
            i0 = (i < i0) ? i : i0;  i1 = (i > i1) ? i : i1;
            j0 = (j < j0) ? j : j0;  j1 = (j > j1) ? j : j1;
        }
    }
    if (i1 < 0) { el_i0 = 1; el_i1 = 0; el_j0 = 1; el_j1 = 0; return; }  // vide
    const int H = el_box_halo;
    el_i0 = std::max(0, i0 - H);  el_i1 = std::min(NX-1, i1 + H);
    el_j0 = std::max(0, j0 - H);  el_j1 = std::min(NY-1, j1 + H);
}

// bc 3 (couches parallèles) : x est périodique pour la LBM et MTHINC, mais pas
// pour les stencils de B et de F, qui n'actualisent que les colonnes 1..NX−2.
// Les colonnes 0 et NX−1 sont recopiées des colonnes intérieures voisines :
// exact pour des champs invariants en x, seul cas accepté par load_cfg.
inline void copy_edge_columns(std::vector<double>& a)
{
    if (bc != BCType::SHEAR) return;
    for (int j = 0; j < NY; ++j) {
        a[j*NX]          = a[j*NX + 1];
        a[j*NX + NX - 1] = a[j*NX + NX - 2];
    }
}

inline void update_phi(int step)
{
   
    update_phi_thinc_poly(phi, ux, uy, NX, NY,/*dx=*/1.0, /*dt=*/1.0, step % 2);
}
 


inline void update_B()
{
    // AB2 : Adams-Bashforth 2 démarrage Euler.
    MUSCL_AB2_update_B(NX-1, NY-1, 1.0, 1.0, Bxx, Bxy, Byy, ux, uy);

    if (phi_seuil_B > 0.0) {
        
        const int bi0 = el_box_enabled ? el_i0 : 0, bi1 = el_box_enabled ? el_i1 : NX-1;
        const int bj0 = el_box_enabled ? el_j0 : 0, bj1 = el_box_enabled ? el_j1 : NY-1;
        if (reset_flag.size() != static_cast<size_t>(NX*NY)) reset_flag.assign(NX*NY, 0);
        double e_reset = 0.0;
        long long n_reset = 0, n_reenter = 0;
        #pragma omp parallel for schedule(static) reduction(+:e_reset,n_reset,n_reenter)
        for (int j = bj0; j <= bj1; ++j)
        for (int i = bi0; i <= bi1; ++i) {
            const int idx = j*NX + i;
            if (phi[idx] < phi_seuil_B) {
                // énergie néo-hookéenne ½ φ G (tr B − 2 − ln det B) ≥ 0 détruite
                const double d = Bxx[idx]*Byy[idx] - Bxy[idx]*Bxy[idx];
                if (d > 0.0) e_reset += 0.5*phi[idx]*mu_lattice*(Bxx[idx] + Byy[idx] - 2.0 - std::log(d));
                ++n_reset;
                reset_flag[idx] = 1;
                Bxx[idx] = 1.0; Bxy[idx] = 0.0; Byy[idx] = 1.0;
            } else if (reset_flag[idx]) {
                ++n_reenter;
                reset_flag[idx] = 0;
            }
        }
        reset_energy_cum  += e_reset;
        reset_count_cum   += n_reset;
        reset_reenter_cum += n_reenter;
    }
    copy_edge_columns(Bxx); copy_edge_columns(Bxy); copy_edge_columns(Byy);

}
inline void advect(int counter)
{
    
    update_phi(counter);
    update_B();
   
}



inline void update_sigma()
{
   
    const int bi0 = el_box_enabled ? el_i0 : 0, bi1 = el_box_enabled ? el_i1 : NX-1;
    const int bj0 = el_box_enabled ? el_j0 : 0, bj1 = el_box_enabled ? el_j1 : NY-1;
    #pragma omp parallel for schedule(static)
    for (int j = bj0; j <= bj1; ++j)
    for (int i = bi0; i <= bi1; ++i) {
        const int idx = j*NX + i;
        const double phi_loc = phi[idx];
        const double bxx = Bxx[idx], bxy = Bxy[idx], byy = Byy[idx];
        det_B[idx]       = bxx*byy - bxy*bxy;
        const double trB = bxx + byy;
        const double pm  = phi_loc * mu_lattice;
        if (elastic_model == 1) {
            // Saint-Venant-Kirchhoff incompressible 
            const double mxx = bxx*bxx + bxy*bxy - bxx;
            const double mxy = bxy*(bxx + byy) - bxy;
            const double myy = byy*byy + bxy*bxy - byy;
            const double half_trM = 0.5*(mxx + myy);
            sigma_s_xx[idx] = pm * (mxx - half_trM);
            sigma_s_xy[idx] = pm *  mxy;
            sigma_s_yy[idx] = pm * (myy - half_trM);
        } else {
            
            // sigma_model : 0 = dev(B) ; 1 = B − I ; 2 = dev(B̄), B̄ = B/√det B
            // (en 2D det B̄ = 1, donc dev(B̄) = dev(B)/J)
            const double iso = (sigma_model == 1) ? 1.0 : 0.5*trB;
            const double g   = (sigma_model == 2 && det_B[idx] > 1e-12)
                             ? pm / std::sqrt(det_B[idx]) : pm;
            sigma_s_xx[idx] = g * (bxx - iso);
            sigma_s_xy[idx] = g *  bxy;
            sigma_s_yy[idx] = g * (byy - iso);
        }
    }
}

inline void calculate_force()
{
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < NX; ++i) {
        Fx[idX(i, 0     )] = 0.0; Fy[idX(i, 0     )] = 0.0;
        Fx[idX(i, NY - 1)] = 0.0; Fy[idX(i, NY - 1)] = 0.0;
    }
    #pragma omp parallel for schedule(static)
    for (int j = 1; j < NY - 1; ++j) {
        Fx[idX(0,    j)] = 0.0; Fy[idX(0,    j)] = 0.0;
        Fx[idX(NX-1, j)] = 0.0; Fy[idX(NX-1, j)] = 0.0;
    }
    
    const int fi0 = el_box_enabled ? std::max(1, el_i0) : 1;
    const int fi1 = el_box_enabled ? std::min(NX-2, el_i1) : NX-2;
    const int fj0 = el_box_enabled ? std::max(1, el_j0) : 1;
    const int fj1 = el_box_enabled ? std::min(NY-2, el_j1) : NY-2;
    #pragma omp parallel for schedule(static)
    for (int j = fj0; j <= fj1; ++j)
    for (int i = fi0; i <= fi1; ++i) {
        const int idx = j*NX + i;
        
        if (solid_skip(idx) || in_clamp(idx)) {
            Fx[idx] = 0.0;
            Fy[idx] = 0.0;
            continue;
        }

        const int ip = idx + 1, im = idx - 1, jp = idx + NX, jm = idx - NX;
        if (force_iso) {
           
            const int ne = jp + 1, nw = jp - 1, se = jm + 1, sw = jm - 1;
            const double c = 1.0 / 12.0;
           
            Fx[idx] = c*( 4.0*(sigma_s_xx[ip] - sigma_s_xx[im])
                        + (sigma_s_xx[ne] + sigma_s_xx[se] - sigma_s_xx[nw] - sigma_s_xx[sw]) )
                    + c*( 4.0*(sigma_s_xy[jp] - sigma_s_xy[jm])
                        + (sigma_s_xy[ne] + sigma_s_xy[nw] - sigma_s_xy[se] - sigma_s_xy[sw]) );
            
            Fy[idx] = c*( 4.0*(sigma_s_xy[ip] - sigma_s_xy[im])
                        + (sigma_s_xy[ne] + sigma_s_xy[se] - sigma_s_xy[nw] - sigma_s_xy[sw]) )
                    + c*( 4.0*(sigma_s_yy[jp] - sigma_s_yy[jm])
                        + (sigma_s_yy[ne] + sigma_s_yy[nw] - sigma_s_yy[se] - sigma_s_yy[sw]) );
        } else {
            Fx[idx] = 0.5*(sigma_s_xx[ip] - sigma_s_xx[im])
                    + 0.5*(sigma_s_xy[jp] - sigma_s_xy[jm]);
            Fy[idx] = 0.5*(sigma_s_xy[ip] - sigma_s_xy[im])
                    + 0.5*(sigma_s_yy[jp] - sigma_s_yy[jm]);
        }
       //  Fx[idx] *= phi[idx];Fy[idx] *= phi[idx];
        //Fy[idx] -= (1.0 - rho_f/rho_s) * mask(phi[idx]) * gravity;
    }
    copy_edge_columns(Fx); copy_edge_columns(Fy);

   
}

// ─── Un pas élastique complet, avec profilage ──────────────────────────────
inline void step(int counter,int fr,Profiler* prof = nullptr)
{
    if (prof) {
        const double t0 = omp_get_wtime();
        refresh_active_box();          // boîte englobant le solide (+halo) ce pas
        update_phi(counter);
        const double t1 = omp_get_wtime(); prof->el_phi += t1 - t0;
        update_B();
        const double t2 = omp_get_wtime(); prof->el_B += t2 - t1;
     
        update_sigma();
        calculate_force();
        const double t3 = omp_get_wtime(); prof->el_sf += t3 - t2;
        //elastic_diagnostics(counter);
        prof->elastic += t3 - t0;
    } else {
        refresh_active_box();
        advect(counter);
        
        update_sigma();
        calculate_force();
    }
}

}  // namespace elastic
