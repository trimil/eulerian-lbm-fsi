// =============================================================================
//  boundary.cpp — Conditions aux limites (cavité entraînée, canal de Poiseuille)
//
//  D2Q9 : 0=rest 1=E 2=N 3=W 4=S 5=NE 6=NW 7=SW 8=SE ; opp = {0,3,4,1,2,7,8,5,6}
//  Parois et entrée : Zou-He (vitesse imposée). Sortie du canal : Neumann
//  ou reconstruction de (3.14), p=0 et extrapolation linéaire de la vitesse.
// =============================================================================
#include "boundary.hpp"
#include <omp.h>

// Modèle Liang : ρ = ρ(φ) est imposée par MTHINC (Σg ≠ ρ). Les BC prennent donc
// ρ = rho[c] au lieu de la reconstruire depuis Σf, et n'écrivent jamais rho.
// La différence g^eq_i − g^eq_ī = 6 w_i ρ c_i·u ne dépend pas de p : les
// formules de rebond hors-équilibre sont celles du D2Q9 standard. Coins à
// l'équilibre de Liang. La fermeture (liang_consistent_pressure) recalcule
// ensuite u et p à partir de g.

// ─────────────────────────────────────────────────────────────────────────────
//  Zou-He (parois Sud, Nord, entrée)
// ─────────────────────────────────────────────────────────────────────────────
static inline void zh_south(int i, double uxw, double uyw) {
    const int c = idX(i, 0); double* fc = &f[c*NPOP];
    const double R = rho[c];
    fc[2] = fc[4] + (2.0/3.0)*R*uyw;
    fc[5] = fc[7] - 0.5*(fc[1]-fc[3]) + 0.5*R*uxw + (1.0/6.0)*R*uyw;
    fc[6] = fc[8] + 0.5*(fc[1]-fc[3]) - 0.5*R*uxw + (1.0/6.0)*R*uyw;
    ux[c] = uxw; uy[c] = uyw;
}

static inline void zh_north(int i, double uxw, double uyw) {
    const int c = idX(i, NY-1); double* fc = &f[c*NPOP];
    const double R = rho[c];
    fc[4] = fc[2] - (2.0/3.0)*R*uyw;
    fc[7] = fc[5] + 0.5*(fc[1]-fc[3]) - 0.5*R*uxw - (1.0/6.0)*R*uyw;
    fc[8] = fc[6] - 0.5*(fc[1]-fc[3]) + 0.5*R*uxw - (1.0/6.0)*R*uyw;
    ux[c] = uxw; uy[c] = uyw;
}

static inline void zh_inlet(int j, double ux_w) {
    const int c = idX(0, j); double* fc = &f[c*NPOP];
    const double R = rho[c];
    fc[1] = fc[3] + (2.0/3.0)*R*ux_w;
    fc[5] = fc[7] - 0.5*(fc[2]-fc[4]) + (1.0/6.0)*R*ux_w;
    fc[8] = fc[6] + 0.5*(fc[2]-fc[4]) + (1.0/6.0)*R*ux_w;
    ux[c] = ux_w; uy[c] = 0.0;
}

// Coin à l'équilibre de Liang : p du voisin diagonal intérieur, ρ(φ) local.
static inline void corner_eq_liang(int i, int j, int ii, int jj, double uw, double vw) {
    const int c = idX(i,j);
    const double p = pressure[idX(ii,jj)];
    double* fc = &f[c*NPOP];
    for (int k = 0; k < NPOP; ++k) fc[k] = feq_liang(k, p, rho[c], uw, vw);
    ux[c] = uw; uy[c] = vw;
}

static inline void zh_west_noslip(int j) {
    const int c = idX(0, j); double* fc = &f[c*NPOP];
    fc[1] = fc[3];
    fc[5] = fc[7] - 0.5*(fc[2]-fc[4]);
    fc[8] = fc[6] + 0.5*(fc[2]-fc[4]);
    ux[c] = 0.0; uy[c] = 0.0;
}

static inline void zh_east_noslip(int j) {
    const int c = idX(NX-1, j); double* fc = &f[c*NPOP];
    fc[3] = fc[1];
    fc[7] = fc[5] + 0.5*(fc[2]-fc[4]);
    fc[6] = fc[8] - 0.5*(fc[2]-fc[4]);
    ux[c] = 0.0; uy[c] = 0.0;
}

// ─────────────────────────────────────────────────────────────────────────────
//  Sortie EST (Neumann)
// ─────────────────────────────────────────────────────────────────────────────
static inline void outlet_neumann(int j) {
    const int c = idX(NX-1, j), cm = idX(NX-2, j);
    f[c*NPOP+3] = f[cm*NPOP+3];
    f[c*NPOP+6] = f[cm*NPOP+6];
    f[c*NPOP+7] = f[cm*NPOP+7];
}

// ─────────────────────────────────────────────────────────────────────────────
//  Sortie EST : (3.14), p=0 et d²u/dn²=0, en moments de Liang.
//  La copie littérale de (3.13) (normale retardée + diagonales extrapolées)
//  admet un mode de bord croissant avec la fermeture pression de Liang à
//  faible viscosité. Reconstruire les NEUF populations au temps n+1 :
//    u_b = 2 u_1 - u_2, p_b = 0,
//    g_b = geq(0,rho_b,u_b) + h_1 - S_b/2,
//    h_1 = g_1 - geq(p_1,rho_1,u_1) + S_1/2.
//  h_1 a des moments mobiles et un momentum nuls : les contraintes sont
//  exactes, sans écrêtage ni modification de viscosité. Le hors-équilibre
//  intérieur est conservé, sans extrapoler ses modes cinétiques.
// ─────────────────────────────────────────────────────────────────────────────
struct OutletMoments { double u, v, p; };

static inline OutletMoments outlet_moments(int c, double r) {
    double mx = 0., my = 0., moving = 0.;
    for (int k = 1; k < NPOP; ++k) {
        const double g = f[c*NPOP+k];
        mx += cx[k]*g; my += cy[k]*g; moving += g;
    }
    const double u = (mx + .5*Fx[c])/r, v = (my + .5*Fy[c])/r;
    const double kF = (force_term_guo_order == 2) ? .4 : 0.;
    return {u, v, .6*moving - .4*r*(u*u+v*v) + kF*(u*Fx[c]+v*Fy[c])};
}

static inline double outlet_source(int k, double u, double v, int c) {
    const double cu = cx[k]*u + cy[k]*v, cf = cx[k]*Fx[c] + cy[k]*Fy[c];
    const double g2 = (force_term_guo_order == 2) ? 1. : 0.;
    return weights[k]*(cf/cs2 + g2*(cu*cf/(cs2*cs2) - (u*Fx[c]+v*Fy[c])/cs2));
}

static inline void outlet_mod_extrap(int j, const double* rn) {
    const int c0 = idX(NX-1,j), c1 = c0-1, c2 = c0-2;
    // Lire les moments APRÈS streaming ; ux/pressure sont encore au temps n.
    const auto m1 = outlet_moments(c1, rn[c1]);
    const auto m2 = outlet_moments(c2, rn[c2]);
    const double u = 2.*m1.u-m2.u, v = 2.*m1.v-m2.v;
    for (int k = 0; k < NPOP; ++k) {
        const double h1 = f[c1*NPOP+k] - feq_liang(k,m1.p,rn[c1],m1.u,m1.v)
                       + .5*outlet_source(k,m1.u,m1.v,c1);
        f[c0*NPOP+k] = feq_liang(k,0.,rn[c0],u,v) + h1
                      - .5*outlet_source(k,u,v,c0);
    }
}


// ─────────────────────────────────────────────────────────────────────────────
//  Dispatch principal
// ─────────────────────────────────────────────────────────────────────────────
void apply_bc(int iter, const double* rho_next)
{
    const double t_phys = static_cast<double>(iter) * dt;
    if (bc == BCType::TAYLOR_GREEN || bc == BCType::PERIODIC) return;

    if (bc == BCType::LID_DRIVEN) {
        // parois fixes
        #pragma omp parallel for schedule(static)
        for (int i = 1; i <= NX-2; ++i) zh_south(i, 0.0, 0.0);
        #pragma omp parallel for schedule(static)
        for (int j = 1; j <= NY-2; ++j) { zh_west_noslip(j); zh_east_noslip(j); }

       
        const double mod = 1.0; // (t_phys < 2.0) ? 0.5*(1.0 - std::cos(M_PI*t_phys/2.0)) : 1.0;
        #pragma omp parallel for schedule(static)
        for (int i = 1; i <= NX-2; ++i) zh_north(i, mod*umax_lbm, 0.0);

        // coins (au repos)
        corner_eq_liang(0,0,       1,1,       0.0, 0.0);
        corner_eq_liang(NX-1,0,    NX-2,1,    0.0, 0.0);
        corner_eq_liang(0,NY-1,    1,NY-2,    0.0, 0.0);
        corner_eq_liang(NX-1,NY-1, NX-2,NY-2, 0.0, 0.0);
        return;
    }

    if (bc == BCType::SHEAR) {
        
        // shear_omega > 0 : parois oscillantes ±U_max sin(ωt), t = état après le pas.
        const double Vw = (shear_omega > 0.0) ? umax_lbm * std::sin(shear_omega * t_phys)
                        : (t_phys < shear_t_stop) ? umax_lbm : 0.0;

        #pragma omp parallel for schedule(static)
        for (int i = 0; i <= NX-1; ++i) {
            zh_south(i, -Vw, 0.0);
            zh_north(i, +Vw, 0.0);
        }
        return;
    }

    if (bc == BCType::POISEUILLE) {
        // Parois Sud/Nord no-slip
        #pragma omp parallel for schedule(static)
        for (int i = 1; i <= NX-2; ++i) {
            zh_south(i, 0.0, 0.0);
            zh_north(i, 0.0, 0.0);
        }
        // Inlet Poiseuille
        #pragma omp parallel for schedule(static)
        for (int j = 1; j <= NY-2; ++j)
            zh_inlet(j, poiseuille_profile(j, umax_lbm, t_phys));

        // Sortie : extrapolation à p = 0 (outlet_bc 3) ou Neumann (1). Avec
        // Neumann, rien ne fixe le niveau de p : il dérive sous la rampe
        // d'entrée, et la compressibilité artificielle (∇·u ≈ −Dp/Dt/(ρcs²))
        // retire de la masse φ via la dilatation phi_corr 3.
        const bool extrap = (outlet_bc == OutletBC::MODE_EXTRAP);
        #pragma omp parallel for schedule(static)
        for (int j = 1; j <= NY-2; ++j) {
            if (extrap) outlet_mod_extrap(j, rho_next ? rho_next : rho.data());
            else        outlet_neumann(j);
        }

        // coins du canal = points de paroi -> equilibre no-slip depuis le voisin diagonal
        corner_eq_liang(0,      0,      1,      1,      0.0, 0.0);  // inlet bas
        corner_eq_liang(0,      NY-1,   1,      NY-2,   0.0, 0.0);  // inlet haut
        corner_eq_liang(NX-1,   0,      NX-2,   1,      0.0, 0.0);  // outlet bas
        corner_eq_liang(NX-1,   NY-1,   NX-2,   NY-2,   0.0, 0.0);  // outlet haut
        return;
    }
}