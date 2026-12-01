// =============================================================================
//  globals.cpp — Définitions
// =============================================================================
#include "globals.hpp"

// weights, cx, cy, opp : constexpr dans globals.hpp

double x_min = 0.0, x_max = 1.0;
double y_min = 0.0, y_max = 1.0;
double l = 0.0, h = 0.0;
double dx = 0.0, dx_x = 0.0, dx_y = 0.0;
double dt = 0.0;
int    NX = 0, NY = 0, NUM = 0;
int    lx = 0, ly = 0;

double Cx = 1.0, Ct = 1.0, Cr = 1.0;
double Cu = 1.0, Cn = 1.0, Cf = 1.0, Cp = 1.0;
double C_v = 1.0;

double t = 0.0;
int    N = 0;
int    NOUTPUT = 1000;
double t_out0 = 0.0;   // début de la fenêtre des images VTK [s]
int    NDIAG   = 2000;  // échantillons conservation + Lagrangien sur la simu
int    skip_out = 1000;  
double rho_f    = 1.0;
double nu_phys  = 0.0, nu_fluid = 0.0;
double tau_p    = 0.0, tau_m    = 0.0;
double lambda_p = 0.0, lambda_m = 0.0;
double umax_phys = 0.0, umax_lbm = 0.0;
double Re = 0.0, Ma = 0.0;

SolidMethod solid_method = SolidMethod::NONE;
ForceMethod force_method = ForceMethod::NONE;
BCType   bc        = BCType::POISEUILLE;
OutletBC outlet_bc = OutletBC::NEUMANN;
std::string bc_type;
double   shear_t_stop = 5.0;   // SHEAR : arrêt des parois (réversibilité)
double   shear_omega  = 0.0;   // SHEAR : pulsation des parois oscillantes (0 = Couette)
double   rho_1 = 1.0, rho_2 = 1.0;   // Liang : ρ(φ) = rho_1 + (rho_2-rho_1)φ
double   U0x = 0.0, U0y = 0.0;
double   acoustic_amp = 0.0;          // bc 4 : onde stationnaire p = A cos(2πx/L) à t = 0 [lu] (test c_a)       // vitesse de translation initiale [lu/ts]
int      elastic_solver = 0;         // 1 = couplage élastique B/σ/F
int      vti_out        = 1;         // 1 = sorties .vti (historique), 0 = off
int      mm_map_every   = 8;         // cartes .npy mass–momentum toutes les k frames
int      diag_B_bands   = 0;         // 1 = B_bands.dat (statistiques de B et J par tranche de φ)
double obstacle_radius = 0.0;
double obstacle_radius_lattice = 0.0;
double center_obstacle_x = 0.0, center_obstacle_y = 0.0;
bool   is_obstacle = false;
double eta = 1.0e-3;

double ball_radius = 0.0, ball_radius_lattice = 0.0;
double center_particle_x = 0.0, center_particle_y = 0.0;
double a = 0.0, b = 0.0;
double rho_s = 1.0;
double gravity = 9.81;

double mu_phys = 1.0e-4, mu_lattice = 1.0e-4;
double dt1_shear = 0.0;
double phi_seuil = 0.1, phi_seuil_sigma = 0.0, phi_seuil_B = 0.0;
double reset_energy_cum = 0.0;
long long reset_count_cum = 0, reset_reenter_cum = 0;
std::vector<unsigned char> reset_flag;
int    B_face_vel     = 0;     // advection de B : 0 = amont nodal, 1 = vitesses de face
int    B_scheme       = 1;     // intégrateur de B : seul AB2 (1) est compilé.
double beta_mthinc = 1.5;
int    phi_scheme  = 2;   // advection φ : seul THINC-POLY (2) est compilé.
int    phi_corr_div = 0;  // divergence de la dilatation phi_corr 3 (0 = différence des faces)
int    phi_corr    = 3;   // correction φ : dilatation BE/FE implicite/explicite (POLY).
int    mthinc_face_vel = 1; // faces E4 (défaut) : ordre 2 sur la dérive de masse
int    mthinc_quad = 0;   // surface MTHINC : 0 = plane (défaut), 1 = quadratique
int    f_smooth    = 0;   // étalement IB des forces (passes 1-2-1) : 0 = off
int    force_iso   = 0;   // F=∇·σ : 0 = centré O2 (défaut), 1 = isotrope E4 D2Q9
int    force_term_guo_order = 2; // forçage de Guo : 1 = ordre 1, 2 = ordre 2 (défaut)
int    reg_kinetic = 1;    // régularisation cinétique R_ρ : 1 = si ρ1 ≠ ρ2 (défaut), 2 = toujours, 3 = collision MRT, S = diag(s_ν,0,0,0,s_ν,s_ν,1,1,1), forçage (I − S/2), 0 = off (test)
int    link_vel  = 0;      // vitesse de lien (cf. liang_consistent_collide)
double s_ghost   = 1.0;    // taux MRT de g_x, g_y (reg_kinetic 3)
int    link_div  = 0;      // correctif du terme de lien sur le moment M (cf. liang_link_div_fix)
int    link_term = 1;      // terme de lien : 1 = différence exacte sur le lien (défaut), 0 = Taylor ordre 2 (forme continue, ablation)
int    galilean_corr = 1;  // projection galiléenne du mode pression : 1 = on (défaut), 0 = off, 2 = on + N_ρ
int    elastic_model = 0;  // 0 = néo-Hooke (défaut), 1 = Saint-Venant-Kirchhoff
int    sigma_model = 1;    // néo-Hooke : 0 = dev(B), 1 = B − I (défaut), 2 = dev(B̄) isochore
int    grad_L      = -1;   // ∇u du transport de B : -1 = auto (force_iso), 0 = CD2, 1 = E4

// ── Boîte active élastique (confinement FSI) ─────────────────────────────────
int    el_i0 = 0, el_i1 = 0, el_j0 = 0, el_j1 = 0;  // (re)calculés chaque pas
bool   el_box_enabled = false;                       // activé à l'init si solide
int    el_box_halo    = 8;                            // marge cellules autour de φ>0
int    el_box_cfg     = -1;                           // clé cfg `el_box` : -1=auto, 0=off, 1=on

// ── Internes (dérivés / fixes, non configurables) ────────────────────────────
int    wy_corr     = 0;   // dérivé de phi_corr==1 dans load_cfg
int    B_phi_mode  = 0;   // pondération source MTHINC-B (héritage, fixé à 0)
int    foot_extend = 0;   // pied rigide étendu : nb de cellules au-delà du bord
                          // cylindre (bounce-back + clamp) ; 0 = off (= disque seul)

int    Npart = 1, particle_type = 0;
double r = 0.0, w = 0.0, lp = 0.0, hp = 0.0, eps = 0.0;
double W = 0.0;
double phi_moyen = 0.5, phi_fluid = 0.0, phi_solid = 1.0;
double delta = 1.0;
std::string OUTPUT_DIR;

std::vector<double> f, f2;
std::vector<double> ux, ux_f;
std::vector<double> uy, uy_f;
std::vector<double> pressure, rho, fx, fy;
std::vector<double> Fx, Fy;
std::vector<double> T;
std::vector<double> Bxx, Bxy, Byy;
std::vector<double> Bxx_old, Bxy_old, Byy_old;
std::vector<double> sigma_s_xx, sigma_s_xy, sigma_s_yy;
std::vector<double> phi, det_B;
std::vector<double> psi;
std::vector<unsigned char> clamp_mask;
std::vector<double>        phi_init;
std::vector<double> vof_nx, vof_ny, vof_kappa;
std::vector<double> qx_lbm, qy_lbm, qx_prev, qy_prev, rho_prev;
std::vector<double> grad_rho_x, grad_rho_y;
