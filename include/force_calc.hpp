#pragma once
// =============================================================================
//  force_calc.hpp — Calcul Cd, Cl (templaté sur Obstacle)
//
//  Tout est en lattice direct → Cd sans dimension, pas de conversion physique.
//
//  Convention (BRINKMAN_VOLUME, force_method=0) :
//    F_lat = force exercée par le fluide SUR le solide (intégrale volumique)
//    Cd = +2·Fx_lat / (ρ·D·U_mean²)
//
//  U_ref = U_mean = (2/3)·U_max (Turek-style)
//  L_ref = D_lat  = 2·R/dx
// =============================================================================

#include "globals.hpp"

struct DragLiftResult {
    double Fx_lat;
    double Fy_lat;
    double Fx_phys;
    double Fy_phys;
    double Cd;
    double Cl;
};

template<class Obstacle>
inline DragLiftResult compute_drag_lift()
{
    DragLiftResult res{};
    if (!is_obstacle) return res;

    // Force lattice depuis la policy
    Obstacle::get_force(res.Fx_lat, res.Fy_lat);

    // Conversion physique : Brinkman volume — intégrale discrète sur cellules
    // d'aire dx² → × Cp · dx.
    res.Fx_phys = res.Fx_lat * Cp * dx;
    res.Fy_phys = res.Fy_lat * Cp * dx;

    const double D_lat      = 2.0 * obstacle_radius / dx;
    const double U_mean_lat = (2.0 / 3.0) * umax_lbm;
    const double denom_lat  = rho_f * D_lat * U_mean_lat * U_mean_lat;

    if (denom_lat > 1.0e-30) {
        res.Cd = 2.0 * res.Fx_lat / denom_lat;
        res.Cl = 2.0 * res.Fy_lat / denom_lat;
    }
    return res;
}
