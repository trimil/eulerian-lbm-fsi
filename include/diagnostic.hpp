#pragma once
// =============================================================================
//  diagnostic.hpp — Diagnostics templatés sur Obstacle
//
//  Trois fichiers de sortie produits dans <OUTPUT_DIR>/diag/ :
//    outlet_profile.dat  — profil ux(j) en sortie + comparaison Poiseuille
//    pressure.dat        — Δp global + sondes Turek (xA, xE)
//    drag_cylinder.dat   — Cd, Cl + forces lattice/phys
// =============================================================================

#include "globals.hpp"
#include "force_calc.hpp"
#include <cstdio>
#include <cmath>
#include <string>
#include <filesystem>
#include <algorithm>

namespace diag_detail {
    inline FILE* fp_outlet   = nullptr;
    inline FILE* fp_pressure = nullptr;
    inline FILE* fp_drag     = nullptr;
    inline std::string DIAG_DIR;
}

// ─────────────────────────────────────────────────────────────────────────────
inline void diag_init()
{
    namespace fs = std::filesystem;
    diag_detail::DIAG_DIR = OUTPUT_DIR + "/diag";
    fs::create_directories(diag_detail::DIAG_DIR);

    diag_detail::fp_outlet = std::fopen(
        (diag_detail::DIAG_DIR + "/outlet_profile.dat").c_str(), "w");
    if (diag_detail::fp_outlet)
        std::fprintf(diag_detail::fp_outlet,
            "# step  t[s]  j  y[m]  ux[lu/ts]  uy[lu/ts]"
            "  ux_poiseuille[lu/ts]  err_rel\n");

    diag_detail::fp_pressure = std::fopen(
        (diag_detail::DIAG_DIR + "/pressure.dat").c_str(), "w");
    if (diag_detail::fp_pressure)
        std::fprintf(diag_detail::fp_pressure,
            "# step  t[s]  p_mean[lu]  p_in[lu]  p_out[lu]"
            "  dp_global[lu]  dp_pois[lu]"
            "  pA[lu]  pE[lu]  dP_turek[lu]  dP_turek[Pa]\n");

    diag_detail::fp_drag = std::fopen(
        (diag_detail::DIAG_DIR + "/drag_cylinder.dat").c_str(), "w");
    if (diag_detail::fp_drag)
        std::fprintf(diag_detail::fp_drag,
            "# step  t[s]  Fx_lat[lu]  Fy_lat[lu]"
            "  Fx_phys[N/m]  Fy_phys[N/m]  Cd  Cl  method\n");
}

// ─────────────────────────────────────────────────────────────────────────────
inline void diag_outlet_profile(int step, double t_phys)
{
    if (!diag_detail::fp_outlet) return;
    const int i_out = NX - 1;
    for (int j = 0; j < NY; ++j) {
        const int    c   = idX(i_out, j);
        const double yj  = y_phys(j);
        const double uxj = ux[c];
        const double uyj = uy[c];
        const double ux_ana = poiseuille_profile(j, umax_lbm, t_phys);
        const double err = (std::abs(ux_ana) > 1e-12)
                         ? std::abs(uxj - ux_ana) / std::abs(ux_ana)
                         : 0.0;
        std::fprintf(diag_detail::fp_outlet,
            "%d  %.6e  %d  %.6e  %.6e  %.6e  %.6e  %.6e\n",
            step, t_phys, j, yj, uxj, uyj, ux_ana, err);
    }
    std::fprintf(diag_detail::fp_outlet, "\n");
    std::fflush(diag_detail::fp_outlet);
}

// ─────────────────────────────────────────────────────────────────────────────
template<class Obstacle>
inline void diag_pressure(int step, double t_phys)
{
    if (!diag_detail::fp_pressure) return;

    // Moyennes globales (hors solide)
    double p_sum = 0.0;
    int    n_int = 0;
    for (int j = 1; j < NY - 1; ++j)
    for (int i = 1; i < NX - 1; ++i) {
        const int c = idX(i, j);
        if (Obstacle::is_solid(c)) continue;
        p_sum += pressure[c];
        ++n_int;
    }
    const double p_mean = (n_int > 0) ? p_sum / n_int : 0.0;

    double p_inlet = 0.0, p_outlet = 0.0;
    for (int j = 1; j < NY - 1; ++j) {
        p_inlet  += pressure[idX(0,      j)];
        p_outlet += pressure[idX(NX - 1, j)];
    }
    p_inlet  /= (NY - 2);
    p_outlet /= (NY - 2);
    const double dp_global = p_inlet - p_outlet;

    const double l_lat       = static_cast<double>(NX - 1);
    const double h_lat       = static_cast<double>(NY - 1);
    const double U_mean_lbm  = (2.0/3.0) * umax_lbm;
    const double dp_pois     = 12.0 * nu_fluid * U_mean_lbm * l_lat
                              / (h_lat * h_lat);

    // Sondes Turek
    double x_A = 0.15, y_A = 0.20;
    double x_E = 0.25, y_E = 0.20;
    if (is_obstacle) {
        auto shift_out = [&](double& xs, double& ys) {
            const double rx = xs - center_obstacle_x;
            const double ry = ys - center_obstacle_y;
            const double rn = std::sqrt(rx*rx + ry*ry);
            if (rn > 1e-12) {
                xs += (rx / rn) * dx;
                ys += (ry / rn) * dx;
            }
        };
        shift_out(x_A, y_A);
        shift_out(x_E, y_E);
    }

    double iA_lat, jA_lat, iE_lat, jE_lat;
    phys_to_lat(x_A, y_A, iA_lat, jA_lat);
    phys_to_lat(x_E, y_E, iE_lat, jE_lat);
    auto clamp_lat = [](double& il, double& jl) {
        il = std::max(0.0, std::min(static_cast<double>(NX - 1), il));
        jl = std::max(0.0, std::min(static_cast<double>(NY - 1), jl));
    };
    clamp_lat(iA_lat, jA_lat);
    clamp_lat(iE_lat, jE_lat);

    const double pA_lat = interp_bilinear(pressure, iA_lat, jA_lat);
    const double pE_lat = interp_bilinear(pressure, iE_lat, jE_lat);
    const double dP_turek_lat  = pA_lat - pE_lat;
    const double dP_turek_phys = dP_turek_lat * Cp;

    std::fprintf(diag_detail::fp_pressure,
        "%d  %.6e  %.6e  %.6e  %.6e  %.6e  %.6e"
        "  %.6e  %.6e  %.6e  %.6e\n",
        step, t_phys,
        p_mean, p_inlet, p_outlet, dp_global, dp_pois,
        pA_lat, pE_lat, dP_turek_lat, dP_turek_phys);
    std::fflush(diag_detail::fp_pressure);
}

// ─────────────────────────────────────────────────────────────────────────────
template<class Obstacle>
inline void diag_drag_cylinder(int step, double t_phys)
{
    if (!diag_detail::fp_drag || !is_obstacle) return;
    const DragLiftResult res = compute_drag_lift<Obstacle>();
    const char* meth = "BRINKMAN";
    std::fprintf(diag_detail::fp_drag,
        "%d  %.6e  %.6e  %.6e  %.6e  %.6e  %.6e  %.6e  %s\n",
        step, t_phys,
        res.Fx_lat, res.Fy_lat,
        res.Fx_phys, res.Fy_phys,
        res.Cd, res.Cl, meth);
    std::fflush(diag_detail::fp_drag);
}
#include <cstdint>   // (si pas déjà inclus)

void elastic_diagnostics(int step)
{
    static bool inited = false;
    static std::vector<uint8_t> mask_prev;                 // phi>seuil au pas n-1
    static std::vector<double>  Bxx_p, Bxy_p, Byy_p;       // B au pas n-1
    static std::vector<double>  Fx_p, Fy_p;                // F au pas n-1
    static FILE* fp = nullptr;

    if (!inited) {
        mask_prev.assign(NUM, 0);
        Bxx_p.assign(NUM,1.0); Bxy_p.assign(NUM,0.0); Byy_p.assign(NUM,1.0);
        Fx_p.assign(NUM,0.0);  Fy_p.assign(NUM,0.0);
        fp = std::fopen((OUTPUT_DIR + "/diag_oscillations.dat").c_str(), "w");
        if (fp) std::fprintf(fp,
            "# step n_reset n_flip reset_jump mismatch F_L2 F_checker dF_L2 Ep"
            " F_checker_corner F_diag F_diag_corner\n");
        inited = true;
    }

    const double epsB = 1.0e-3;   // seuil "B s'écarte de l'identité"
    long   n_reset = 0, n_flip = 0, mismatch = 0;
    double reset_jump = 0.0, F_L2_2 = 0.0, dF_2 = 0.0, checker = 0.0, Ep = 0.0;
 
    const double CORNER_FRAC = 0.40;
    const int ci0 = (int)((1.0 - CORNER_FRAC) * NX);
    const int cj0 = (int)((1.0 - CORNER_FRAC) * NY);
    double checker_c = 0.0, F_L2_2_c = 0.0;   // passe-haut générique, fenêtré coin
    double E_diag = 0.0, E_diag_c = 0.0;       // énergie Nyquist DIAGONAL (-1)^(i+j)

    #pragma omp parallel for reduction(+:n_reset,n_flip,mismatch,reset_jump,\
            F_L2_2,dF_2,checker,Ep,checker_c,F_L2_2_c,E_diag,E_diag_c) schedule(static)
    for (int j = 1; j < NY-1; ++j)
    for (int i = 1; i < NX-1; ++i) {
        const int k = j*NX + i;

        const double phi_loc  = std::fabs(phi[k]);
        const uint8_t solid_phi = (phi_loc > phi_seuil) ? 1 : 0;

        if (!solid_phi)                       ++n_reset;
        if (solid_phi != mask_prev[k])        ++n_flip;
        // nœud qui vient de passer SOUS le seuil : B vient d'être effacé,
        // on lit la déviation qu'il avait au pas précédent (Bxx_p…)
        if (solid_phi == 0 && mask_prev[k] == 1)
            reset_jump += std::fabs(Bxx_p[k]-1.0) + 2.0*std::fabs(Bxy_p[k])
                        + std::fabs(Byy_p[k]-1.0);

        const double devB = std::fabs(Bxx[k]-1.0) + std::fabs(Bxy[k])
                          + std::fabs(Byy[k]-1.0);
        if (solid_phi != ((devB > epsB) ? 1 : 0)) ++mismatch;

        Ep += phi_loc * (Bxx[k] + Byy[k] - 2.0);

        const double fx = Fx[k], fy = Fy[k];
        const double f2 = fx*fx + fy*fy;
        F_L2_2 += f2;
        const double dfx = fx - Fx_p[k], dfy = fy - Fy_p[k];
        dF_2   += dfx*dfx + dfy*dfy;

        // (1) passe-haut GÉNÉRIQUE : résidu vs moyenne des 4 voisins (invisible
        //     au stencil 2·dx). Capte TOUTE la haute fréquence, y compris la
        //     traction légitimement raide → conflate, d'où (2).
        const double rx = fx - 0.25*(Fx[k+1]+Fx[k-1]+Fx[k+NX]+Fx[k-NX]);
        const double ry = fy - 0.25*(Fy[k+1]+Fy[k-1]+Fy[k+NX]+Fy[k-NX]);
        const double rc = rx*rx + ry*ry;
        checker += rc;

        // (2) mode Nyquist DIAGONAL PUR (-1)^(i+j) via Hadamard du bloc 2×2 :
        //     c_xy = ¼(F[k] − F[k+1] − F[k+NX] + F[k+1+NX]).
        //     = F pour un damier diagonal pur, = 0 pour un champ lisse ET pour
        //     des rayures 1D (-1)^i / (-1)^j → isole le VRAI artefact 2Δx.
        const double cdx = 0.25*(fx - Fx[k+1] - Fx[k+NX] + Fx[k+1+NX]);
        const double cdy = 0.25*(fy - Fy[k+1] - Fy[k+NX] + Fy[k+1+NX]);
        const double ed  = cdx*cdx + cdy*cdy;
        E_diag += ed;

        // (3) restrictions à la fenêtre "coin" haut-droit
        if (i >= ci0 && j >= cj0) {
            F_L2_2_c  += f2;
            checker_c += rc;
            E_diag_c  += ed;
        }
    }

    Ep *= 0.5 * mu_lattice;
    const double F_L2      = std::sqrt(F_L2_2);
    const double dF_L2     = std::sqrt(dF_2);
    const double F_checker = (F_L2_2 > 1e-30) ? std::sqrt(checker / F_L2_2) : 0.0;
    // passe-haut générique fenêtré au coin (enlève le fond diluant)
    const double F_checker_c = (F_L2_2_c > 1e-30) ? std::sqrt(checker_c / F_L2_2_c) : 0.0;
    // fraction Nyquist DIAGONALE PURE ∈ [0,1] (0=lisse/rayures, 1=damier pur)
    const double F_diag   = (F_L2_2   > 1e-30) ? std::sqrt(E_diag   / F_L2_2)   : 0.0;
    const double F_diag_c = (F_L2_2_c > 1e-30) ? std::sqrt(E_diag_c / F_L2_2_c) : 0.0;

    if (fp) {
        std::fprintf(fp, "%d %ld %ld %.6e %ld %.6e %.6e %.6e %.6e %.6e %.6e %.6e\n",
                     step, n_reset, n_flip, reset_jump, mismatch,
                     F_L2, F_checker, dF_L2, Ep,
                     F_checker_c, F_diag, F_diag_c);
        std::fflush(fp);
    }

    #pragma omp parallel for schedule(static)
    for (int k = 0; k < NUM; ++k) {
        mask_prev[k] = (std::fabs(phi[k]) > phi_seuil) ? 1 : 0;
        Bxx_p[k]=Bxx[k]; Bxy_p[k]=Bxy[k]; Byy_p[k]=Byy[k];
        Fx_p[k]=Fx[k];   Fy_p[k]=Fy[k];
    }
}
// ─────────────────────────────────────────────────────────────────────────────
inline void diag_close()
{
    if (diag_detail::fp_outlet)   { std::fclose(diag_detail::fp_outlet);   diag_detail::fp_outlet   = nullptr; }
    if (diag_detail::fp_pressure) { std::fclose(diag_detail::fp_pressure); diag_detail::fp_pressure = nullptr; }
    if (diag_detail::fp_drag)     { std::fclose(diag_detail::fp_drag);     diag_detail::fp_drag     = nullptr; }
}
