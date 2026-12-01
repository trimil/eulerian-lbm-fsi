#pragma once
// =============================================================================
//  globals.hpp — Paramètres globaux et conversions lattice/physique
//
//  Convention nœud-sur-paroi (Zou-He NEBB) :
//    NX × NY nœuds, i ∈ [0,NX-1], j ∈ [0,NY-1]
//    x(i) = x_min + i·dx,  y(j) = y_min + j·dx
//    NX = round(l/dx)+1, NY = round(h/dx)+1, dx = l/(NX-1) (recalculé exact)
//
//  Conversions :
//    Cx = dx, Ct = dt, Cr = ρ_phys
//    Cu = Cx/Ct, Cn = Cx²/Ct, Cf = Cr·Cx/Ct², Cp = Cr·Cu²
// =============================================================================

#include <vector>
#include <string>
#include <cmath>
#include <algorithm>
#include <cstddef>

// ─── D2Q9 ────────────────────────────────────────────────────────────────────
constexpr double LAMBDA_MAGIC = 1.0 / 12.0;
constexpr double cs2          = 1.0 / 3.0;
constexpr double cs4          = cs2 * cs2;
constexpr int    NPOP         = 9;

// constexpr : valeurs connues du compilateur (dépliage des boucles en k,
// termes cx[k]=0 éliminés) et pas d'aliasing possible avec les écritures
// dans les champs double (sinon `weights` est relu après chaque store).
inline constexpr double weights[9] = { 4.0/9.0, 1.0/9.0, 1.0/9.0, 1.0/9.0, 1.0/9.0,
                                       1.0/36.0, 1.0/36.0, 1.0/36.0, 1.0/36.0 };
inline constexpr int    cx[9]  = { 0,  1,  0, -1,  0,  1, -1, -1,  1 };
inline constexpr int    cy[9]  = { 0,  0,  1,  0, -1,  1,  1, -1, -1 };
inline constexpr int    opp[9] = { 0,  3,  4,  1,  2,  7,  8,  5,  6 };
// ─── Géométrie & temps ───────────────────────────────────────────────────────
extern double x_min, x_max, y_min, y_max;
extern double l, h;
extern double dx, dx_x, dx_y;
extern double dt;
extern int    NX, NY, NUM;
extern int    lx, ly;

extern double Cx, Ct, Cr, Cu, Cn, Cf, Cp, C_v;

extern double t;
extern int    N;
extern int    NOUTPUT;
extern int    NDIAG;    // clé `ndiag` : nb d'échantillons des diagnostics
extern double t_out0;   // clé `t_out0` [s] : images 1..nout−1 réparties sur [t_out0, t] (défaut 0)
extern int    skip_out;

// ─── Fluide ──────────────────────────────────────────────────────────────────
extern double rho_f;
extern double nu_phys, nu_fluid;
extern double tau_p, tau_m;
extern double lambda_p, lambda_m;
extern double umax_phys, umax_lbm;
extern double Re, Ma;

// ─── Énumérations ────────────────────────────────────────────────────────────
enum class SolidMethod : int {
    NONE         = -1,
    BRINKMAN     = 0,
    BOUNCEBACK   = 1,
    BOUZIDI      = 2
};

enum class ForceMethod : int {
    NONE              = -1,
    BRINKMAN_VOLUME   = 0,
    MOMENTUM_EXCHANGE = 1
};

enum class BCType : int {
    TAYLOR_GREEN  = 0,
    LID_DRIVEN    = 1,
    POISEUILLE    = 2,
    SHEAR         = 3,   // Couette : périodique en x, parois Nord/Sud à ±Vw
    PERIODIC      = 4,   // entièrement périodique en x ET y (LBM + MTHINC), aucune paroi
};

enum class OutletBC : int {
    PRESSURE      = 0,
    NEUMANN       = 1,
    ORLANSKI      = 2,
    MODE_EXTRAP   = 3,
    DO_NOTHING    = 4,
};

extern SolidMethod solid_method;
extern ForceMethod force_method;
extern BCType      bc;
extern OutletBC    outlet_bc;
extern std::string bc_type;

// SHEAR (Couette) : instant physique d'arrêt des parois (test de réversibilité).
// Pour t ≥ shear_t_stop les parois deviennent no-slip (Vw = 0). Clé cfg `shear_t_stop`.
extern double shear_t_stop;
// SHEAR oscillant (couches parallèles, Sugiyama 2011 §4.1) : si shear_omega > 0,
// parois Nord/Sud à ±U_max sin(ω t), shear_t_stop ignoré. Clé cfg `shear_omega` [rad/s].
extern double shear_omega;

// Périodicité par direction : x périodique en TG, PERIODIC et SHEAR ; y en TG, PERIODIC.
inline bool per_x() { return bc == BCType::TAYLOR_GREEN || bc == BCType::PERIODIC
                          || bc == BCType::SHEAR; }
inline bool per_y() { return bc == BCType::TAYLOR_GREEN || bc == BCType::PERIODIC; }

// ─── Modèle hydrodynamique (unique) ──────────────────────────────────────────
//  Liang 2018 momentum-based (Σc_i g_i = ρu, ρ = ρ(φ) imposée par MTHINC),
//  version « link-consistent » (LC) on-lattice, collision TRT. Domaines :
//  bc 4 (périodique), bc 0 (Taylor-Green, périodique), bc 1 (cavité entraînée).
//  Voir liang_consistent_mthinc.hpp et docs/model.md.
//    ρ(φ) = rho_1 + (rho_2 - rho_1)·φ, φ = fraction volumique MTHINC.
//    U0x, U0y : vitesse de translation initiale uniforme [lu/ts].
extern double rho_1, rho_2;
extern double U0x, U0y;
extern int    elastic_solver; // 1 = couplage élastique (B, σ, F = ∇·σ) ; 0 = off
extern int    vti_out;        // 1 = écrit les .vti (défaut) ; 0 = pas de VTI
extern int    mm_map_every;   // cartes mass–momentum (.npy) toutes les k frames
extern int    diag_B_bands;   // 1 = B_bands.dat (statistiques de B et J par tranche de φ)

// ─── Obstacle ────────────────────────────────────────────────────────────────
extern double obstacle_radius;
extern double center_obstacle_x, center_obstacle_y;
extern double obstacle_radius_lattice;
extern bool   is_obstacle;
extern double eta;

// ─── Particule ───────────────────────────────────────────────────────────────
extern double ball_radius, ball_radius_lattice;
extern double center_particle_x, center_particle_y;
extern double a, b;
extern double rho_s;
extern double gravity;

// ─── Élastique ───────────────────────────────────────────────────────────────
extern double mu_phys, mu_lattice;
extern double dt1_shear;
extern double phi_seuil, phi_seuil_sigma, phi_seuil_B;
// Bilan de la remise à zéro de B (eq. B_reset), cumulé depuis t = 0 :
// énergie élastique détruite Σ ½ φ G (tr B − 2) [lattice], nœuds remis à zéro,
// et nœuds remis à zéro au pas précédent repassés au-dessus du seuil.
extern double reset_energy_cum;
extern long long reset_count_cum, reset_reenter_cum;
extern std::vector<unsigned char> reset_flag;

// ── Transport / intégration du tenseur B ────────────────────────────────────
//   B_scheme = 1 : AB2 — Adams-Bashforth 2 advectif (u·∇B, démarrage Euler).
//   Seule valeur supportée ; le dispatch est figé sur MUSCL_AB2_update_B.
extern int    B_scheme;
// B_face_vel (clé cfg, défaut 0) : sélection amont de l'advection de B
//   0 = signe de la vitesse NODALE (historique) ;
//   1 = vitesses de FACE de MTHINC ([1,4,1]/6 transverse, éq. mthinc_face_avg) :
//       R_i −= u⁺_{i−½}·ΔB_gauche + u⁻_{i+½}·ΔB_droite. Identique pour u lisse ;
//       aveugle, comme φ, au mode en damier k=(π,0) de quantité de mouvement.
extern int    B_face_vel;

extern double beta_mthinc;
extern int    phi_scheme;   // advection de φ : seul 2 = THINC-POLY est compilé.
extern int    phi_corr;     // correction de l'advection de φ :
                            //   3 = dilatation implicite/explicite (BE/FE) dans les
                            //       sweeps THINC-POLY ; 1er sweep implicite (BE),
                            //       2e explicite (FE). Seule valeur utilisée.
extern int    phi_corr_div; // divergence dt·∂u utilisée par la dilatation phi_corr 3 :
                            //   0 = CF[f+1]−CF[f] : CD2 (face_vel=0), E4 (face_vel=1)
                            //   1 = isotrope E4 (D2Q9), même stencil que F=∇·σ
                            //   2 = centrée O4 : (−u_{i+2}+8u_{i+1}−8u_{i−1}+u_{i−2})/12
extern int    mthinc_face_vel; // 0: moyenne deux points; 1 (défaut): faces E4 (hors faces bloquées)
extern int    mthinc_quad;  // surface MTHINC : 0 = plane (linéaire, défaut),
                            // 1 = QUADRATIC — courbure via les dérivées du champ
                            // de normales (MTHINC original, Ii et al. JCP 2012)
extern int    f_smooth;     // étalement IB des forces élastiques : nombre de
                            // passes du noyau 1-2-1 (= Peskin 4 pts on-grid).
                            // 0 = off. Conserve ΣF et le dipôle ; annihile
                            // exactement le mode damier (invisible pour la
                            // divergence centrée). ~½ cellule d'élargissement
                            // du support par passe.
extern int    force_iso;    // calcul de F=∇·σ dans calculate_force :
                            //   0 = différences centrées O2 (défaut)
                            //   1 = gradient ISOTROPE E4 du D2Q9 (poids wᵢ, cs²=1/3)
                            //       ∂_x σ = [4(σE-σW)+(σNE+σSE-σNW-σSW)]/12 ; idem ∂_y.
                            //       = 3·Σᵢ wᵢ c_iα σᵢ → erreur anisotrope annulée.
extern int    force_term_guo_order; // forçage de Guo dans la collision Liang-LC :
                            //   1 = ordre 1 : S_i = w_i c_i·F/cs² ; pas de terme
                            //       u·F dans la fermeture de p ; la projection
                            //       galiléenne inclut −4/5 u·F (travail de F)
                            //   2 = ordre 2 (défaut) : + (c_i·u)(c_i·F)/cs⁴ − u·F/cs²,
                            //       fermeture p +2/5 u·F ; travail de F annulé dans la projection
extern double acoustic_amp;  // bc 4 : amplitude de l'onde acoustique stationnaire initiale [lu]
extern int    reg_kinetic;  // 1 = régularisation cinétique R_ρ si ρ1 ≠ ρ2, 2 = toujours, 3 = collision MRT, 0 = désactivée (test)
extern int    link_vel;     // 0 = u_ℓ deux points pondérée masse ; 1 = diagonales : maille 2×2 pondérée masse
extern double s_ghost;      // taux MRT des moments fantômes g_x, g_y (1 = remis à l'équilibre)
extern int    link_div;     // 1 = divergence centrée dans l'équation de pression (correctif acoustique)
extern int    link_term;    // 1 = Δ_i exact sur le lien, 0 = développement de Taylor (ablation)
extern int    galilean_corr;// projection galiléenne du mode pression (étape E') :
                            //   1 = active (défaut) ; 0 = désactivée (d_h = 0),
                            //       pour le test de l'annexe ;
                            //   2 = 1 + termes de densité variable N_ρ
extern int    elastic_model;// loi constitutive (contrainte de Cauchy φ-pondérée) :
                            //   0 = néo-hookéen incompressible (défaut) :
                            //         partie isotrope selon sigma_model
                            //   1 = Saint-Venant-Kirchhoff incompressible :
                            //         σ = φ·G·(B² − B)        (J≈1, terme λ → pression)
                            //       cf. Prajapati et al. §3.4 / Ii et al.
extern int    sigma_model;  // partie isotrope du néo-hookéen (elastic_model 0, ignoré sinon) :
                            //   0 = déviatorique : σ = φG(B − ½tr(B)I)
                            //   1 = non déviatorique (défaut) : σ = φG(B − I)
                            //       → pression élastique φG(J−1) qui rappelle det B
                            //   2 = déviatorique isochore : σ = φG(B̄ − ½tr(B̄)I),
                            //       B̄ = B/√det B (insensible à la dérive de det B)
extern int    grad_L;       // stencil de L = ∇u dans le transport de B :
                            //   -1 = auto (défaut) : celui de F = ∇·σ (force_iso)
                            //    0 = centré O2 (CD2)   1 = isotrope E4 D2Q9

// ── Boîte active élastique (confinement FSI) ────────────────────────────────
//  Les solveurs φ/B/σ/F ne touchent QUE le rectangle inclusif
//  [el_i0..el_i1]×[el_j0..el_j1] englobant {φ>0} + un halo. Hors boîte, l'état
//  est au repos (φ≡0, B≡I, σ=F=0) et le resterait identiquement à chaque pas —
//  on le saute donc, SANS approximation. Rafraîchi chaque pas par
//  elastic::refresh_active_box(). el_box_enabled=false ⇒ boîte = grille entière
//  (comportement historique, ex. Taylor-Green / lid-driven sans solide compact).
extern int    el_i0, el_i1, el_j0, el_j1;   // bornes inclusives en indices nœuds
extern bool   el_box_enabled;
extern int    el_box_halo;                  // marge autour de {φ>0} (cellules)
extern int    el_box_cfg;                   // clé cfg `el_box` : -1 = auto (= is_obstacle,
                                            //   défaut historique), 0 = forcé OFF, 1 = forcé ON.
                                            //   Permet d'activer la boîte sur un cas sans
                                            //   obstacle rigide mais à φ compact (ex. ldc+blob).

// ── Internes (NON configurables, dérivés / fixes) ───────────────────────────
extern int    wy_corr;      // dérivé de phi_corr==1 ; lu par les sweeps VOF/MTHINC.
extern int    B_phi_mode;   // pondération source MTHINC-B (fixé à 0, héritage).

// ─── Divers ──────────────────────────────────────────────────────────────────
extern int    Npart, particle_type;
extern double r, w, lp, hp, eps;
extern double W, phi_moyen, phi_fluid, phi_solid, delta;
extern std::string OUTPUT_DIR;

// ─── Champs ──────────────────────────────────────────────────────────────────
extern std::vector<double> f, f2;
extern std::vector<double> ux, ux_f;
extern std::vector<double> uy, uy_f;
extern std::vector<double> pressure, rho, fx, fy;
extern std::vector<double> Fx, Fy;
extern std::vector<double> T;
extern std::vector<double> Bxx, Bxy, Byy;
extern std::vector<double> Bxx_old, Bxy_old, Byy_old;
extern std::vector<double> sigma_s_xx, sigma_s_xy, sigma_s_yy;
extern std::vector<double> phi, det_B;
// psi = ln(phi/(1-phi)) : logit (level-set lissée) de phi. Diagnostic/visu,
// recalculé depuis phi avant chaque sortie (clampé pour éviter ±inf en φ=0/1).
extern std::vector<double> psi;
// Encastrement (clamp Dirichlet) confondu avec le disque rigide : dans tout le
// cylindre on FIGE chaque pas l'état de référence (φ=phi_init, B=I, u=0). C'est
// ce qui ancre le pied du drapeau ; sans lui le blob φ advecte librement.
extern std::vector<unsigned char> clamp_mask;  // 1 = nœud encastré (disque)
extern std::vector<double>        phi_init;    // φ de référence (figé au pied)
// Normales d'interface (nx,ny) et courbure moyenne scalaire κ = -∇·(∇φ/|∇φ|),
// calculées à chaque pas dans le module MTHINC (update_phi_thinc_mthinc).
extern std::vector<double> vof_nx, vof_ny, vof_kappa;
// Liang :
//   qx_lbm, qy_lbm   = Σ c_i g_i + F/2 = ρu   (quantité de mouvement LBM, t^n)
//   qx_prev, qy_prev = idem au pas précédent    (diagnostic R_mm)
//   rho_prev         = ρ_VOF au pas précédent    (diagnostic R_mm)
//   grad_rho_x/y     = ∇ρ_VOF (gradient isotrope D2Q9, périodique)
extern std::vector<double> qx_lbm, qy_lbm, qx_prev, qy_prev, rho_prev;
extern std::vector<double> grad_rho_x, grad_rho_y;
// =============================================================================
//  Fonctions inline utilitaires
// =============================================================================
inline int idX(int i, int j) { return j * NX + i; }
inline double x_phys(int i)    { return x_min + static_cast<double>(i) * dx_x; }
inline double y_phys(int j)    { return y_min + static_cast<double>(j) * dx_y; }
inline double x_phys_d(double i_lat) { return x_min + i_lat * dx_x; }
inline double y_phys_d(double j_lat) { return y_min + j_lat * dx_y; }

inline void node_to_phys(int i, int j, double& xp, double& yp) {
    xp = x_phys(i); yp = y_phys(j);
}

inline double i_lat_of(double xp) { return (xp - x_min) / dx_x; }
inline double j_lat_of(double yp) { return (yp - y_min) / dx_y; }

inline void phys_to_lat(double xp, double yp, double& il, double& jl) {
    il = i_lat_of(xp); jl = j_lat_of(yp);
}

inline double u_lat_to_phys(double u_lu) { return u_lu * Cu; }
inline double u_phys_to_lat(double u_si) { return u_si / Cu; }
inline double t_phys_of(int counter)     { return static_cast<double>(counter) * Ct; }
inline double len_to_phys(double l_lu)   { return l_lu * Cx; }
inline double len_to_lat (double l_si)   { return l_si / Cx; }
inline double area_to_phys(double A_lu)  { return A_lu * Cx * Cx; }
inline double force_to_phys(double F_lu) { return F_lu * Cf; }
inline double nu_lat_to_phys(double nu)  { return nu * Cn; }
inline double nu_phys_to_lat(double nu)  { return nu / Cn; }
inline double p_lat_to_phys(double p)    { return p * Cp; }
inline double p_phys_to_lat(double p)    { return p / Cp; }

inline double poiseuille_profile(int j, double U, double t_phys_val,
                                  double t_ramp = 2.0)
{
    const double yj  = y_phys(j);
    const double mod = (t_phys_val < t_ramp)
                     ? 0.5 * (1.0 - std::cos(M_PI * t_phys_val / t_ramp))
                     : 1.0;
    return 4.0 * U * (yj - y_min) * (y_max - yj) / (h * h) * mod;
}

inline bool is_inside_cylinder(int i, int j)
{
    if (!is_obstacle) return false;
    const double xp = x_phys(i);
    const double yp = y_phys(j);
    const double ddx = xp - center_obstacle_x;
    const double ddy = yp - center_obstacle_y;
    return (ddx*ddx + ddy*ddy) < obstacle_radius*obstacle_radius;
}

inline bool is_inside_cylinder(int idx) {
    return is_inside_cylinder(idx % NX, idx / NX);
}

extern int foot_extend;

inline bool is_rigid_foot(int i, int j) {
    if (!is_obstacle || foot_extend <= 0) return false;
    if (bc == BCType::TAYLOR_GREEN || bc == BCType::LID_DRIVEN) return false;
    const double xp = x_phys(i);
    const double yp = y_phys(j);
    // Épaisseur = drapeau + ½ maille de marge de chaque côté : englobe les
    // rangées de bord (y=cy±b/2) et la bande diffuse de φ, sinon le coin de
    // corruption (bord aval cylindre × bord drapeau) reste exposé.
    if (std::abs(yp - center_obstacle_y) > b/2.0 + 0.5*dx_y) return false;
    return (xp >= center_obstacle_x) &&
           (xp <= center_obstacle_x + obstacle_radius + foot_extend * dx_x);
}

// Région solide rigide = disque ∪ pied. SOURCE GÉOMÉTRIQUE UNIQUE pour le masque
// bounce-back (solid_mask), les liens BB et l'encastrement (clamp_mask) : tout en
// dérive, donc disque et pied restent cohérents bit-à-bit entre ces consommateurs.
inline bool is_solid_geom(int i, int j) {
    return is_inside_cylinder(i, j) || is_rigid_foot(i, j);
}
inline bool is_solid_geom(int idx) {
    return is_solid_geom(idx % NX, idx / NX);
}

// Nœud encastré (pied du drapeau) — voir clamp_mask.
inline bool in_clamp(int c) noexcept {
    return !clamp_mask.empty() && clamp_mask[c] != 0;
}

inline double interp_bilinear(const std::vector<double>& field,
                               double px, double py)
{
    const int i = std::max(0, std::min(NX - 2, static_cast<int>(px)));
    const int j = std::max(0, std::min(NY - 2, static_cast<int>(py)));
    const double fx = px - static_cast<double>(i);
    const double fy = py - static_cast<double>(j);
    return (1.0-fx)*(1.0-fy) * field[ j   *NX + i  ]
         + (    fx)*(1.0-fy) * field[ j   *NX + i+1]
         + (1.0-fx)*(    fy) * field[(j+1)*NX + i  ]
         + (    fx)*(    fy) * field[(j+1)*NX + i+1];
}

// Interpolation bicubique Catmull-Rom (stencil 4×4).
// Pour les champs LISSES (vitesse) : erreur O(Δx⁴) au lieu de O(Δx²) en
// bilinéaire — supprime la dérive séculaire des traceurs intégrés en temps.
// Ne PAS utiliser pour phi (profil THINC raide) : non monotone, overshoots.
inline double catmull_rom_1d(double fm1, double f0, double f1, double f2,
                             double t)
{
    return f0 + 0.5*t*( f1 - fm1
                      + t*( 2.0*fm1 - 5.0*f0 + 4.0*f1 - f2
                      + t*( 3.0*(f0 - f1) + f2 - fm1 )));
}

inline double interp_bicubic(const std::vector<double>& field,
                             double px, double py)
{
    const int i = std::max(1, std::min(NX - 3, static_cast<int>(px)));
    const int j = std::max(1, std::min(NY - 3, static_cast<int>(py)));
    const double fx = px - static_cast<double>(i);
    const double fy = py - static_cast<double>(j);
    double col[4];
    for (int m = -1; m <= 2; ++m) {
        const double* row = &field[(j + m)*NX];
        col[m+1] = catmull_rom_1d(row[i-1], row[i], row[i+1], row[i+2], fx);
    }
    return catmull_rom_1d(col[0], col[1], col[2], col[3], fy);
}

inline double mask(double x) {
    if (x <= 0.0) return 0.0;
    if (x >= 1.0) return 1.0;
    const double x3 = x*x*x, x4 = x3*x, x5 = x4*x;
    return 6.0*x5 - 15.0*x4 + 10.0*x3;
}

inline double elastic_mask(double phi_loc, double phi_s) noexcept {
    const double tt = phi_loc / (2.0 * phi_s);
    if (tt <= 0.0) return 0.0;
    if (tt >= 1.0) return 1.0;
    return tt * tt * (3.0 - 2.0 * tt);
}

// ─── Distributions d'équilibre ───────────────────────────────────────────────

inline double feq_d2q9(int q, double rho_loc, double u, double v) {
    const double eu = cx[q]*u + cy[q]*v;
    return weights[q] * rho_loc * (1.0 + 3.0*eu + 4.5*eu*eu - 1.5*(u*u + v*v));
}

// Équilibre de Liang 2018 (momentum-based) :
//   g_i^eq = w_i p/cs² − δ_i0 p/cs² + ρ s_i(u),
//   s_i(u) = w_i [ c_i·u/cs² + (c_i·u)²/(2cs⁴) − |u|²/(2cs²) ]
//   ⇒ Σg^eq = 0, Σc g^eq = ρu, Σcc g^eq = pI + ρuu.
inline double feq_liang(int q, double p, double rho_loc, double u, double v)
{
    const double cu = cx[q]*u + cy[q]*v;
    const double u2 = u*u + v*v;
    const double wk = weights[q];
    const double s  = wk * (3.0*cu + 4.5*cu*cu - 1.5*u2);
    return (q > 0) ? wk*3.0*p + rho_loc*s
                   : (wk - 1.0)*3.0*p + rho_loc*s;
}

// Gradient isotrope D2Q9 ∂_α a = (1/cs²) Σ_i w_i c_iα a(x+c_i), Δx = 1,
// avec voisins PÉRIODIQUES en x et y. Même stencil que force_iso=1 /
// GRAD_ISO_E4 (muscl.cpp) : ∂_x a = [4(a_E−a_W) + (a_NE+a_SE−a_NW−a_SW)]/12.
// Ces implémentations clampent aux bords ; celle-ci enroule (bc PERIODIC).
inline void grad_iso_d2q9_periodic(const double* a, int i, int j,
                                   double& gx, double& gy)
{
    const int ip = (i+1 == NX) ? 0 : i+1, im = (i == 0) ? NX-1 : i-1;
    const int jp = (j+1 == NY) ? 0 : j+1, jm = (j == 0) ? NY-1 : j-1;
    const double aE  = a[j *NX+ip], aW  = a[j *NX+im];
    const double aN  = a[jp*NX+i ], aS  = a[jm*NX+i ];
    const double aNE = a[jp*NX+ip], aNW = a[jp*NX+im];
    const double aSE = a[jm*NX+ip], aSW = a[jm*NX+im];
    gx = (4.0*(aE - aW) + (aNE + aSE - aNW - aSW)) * (1.0/12.0);
    gy = (4.0*(aN - aS) + (aNE + aNW - aSE - aSW)) * (1.0/12.0);
}

// =============================================================================
//  make_face_velocities
// =============================================================================
inline void make_face_velocities(const std::vector<double>& ux,
                          const std::vector<double>& uy,
                          std::vector<double>&       ux_f,
                          std::vector<double>&       uy_f,
                          double scale = 1.0)
{
    ux_f.assign(NX * (NY - 1), 0.0);
    uy_f.assign((NX - 1) * NY, 0.0);

    for (int j = 0; j < NY - 1; ++j)
        for (int i = 0; i < NX; ++i) {
            ux_f[j * NX + i] = 0.5 * (ux[j*NX+i] + ux[(j+1)*NX+i]) * scale;
        }

    for (int j = 0; j < NY; ++j)
        for (int i = 0; i < NX - 1; ++i) {
            uy_f[j*(NX-1)+i] = 0.5 * (uy[j*NX+i] + uy[j*NX+(i+1)]) * scale;
        }
}
