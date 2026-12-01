//  conservation.cpp — Suivi de la conservation de la phase solide (VOF)
#include "conservation.hpp"
#include "globals.hpp"
#include "muscl.h"
#include <cstdio>
#include <cmath>
#include <string>
#include <vector>
#include <algorithm>
static FILE*  fp_cons   = nullptr;
static double V0_lat    = 0.0;  
static double V0_phys   = 0.0;   
static double M0_lat    = 0.0;   
static double M0_flag   = 0.0;   // masse du drapeau souple à t=0 (référence dM_rel)
static constexpr int CONS_FLUSH = 200;
static std::vector<std::string> cons_buf;
static FILE*  fp_bands  = nullptr;   // B_bands.dat (diag_B_bands = 1)


static double compute_mass()
{
    double mass = 0.0;
    #pragma omp parallel for reduction(+:mass)
    for (int i = 0; i < NX*NY; i++){
        mass += phi[i];
    }
    
    return mass;
}

// Masse du drapeau FLEXIBLE seul (hors disque + pied rigide, cf. is_solid_geom) :
// référence de dM_rel, pour ne pas diluer l'erreur par la masse fixe du cylindre.
// Énergie élastique Σ ½ φ G (tr B − 2 − ln det B) [lattice] : densité néo-hookéenne
// compressible, ≥ 0 (tr B ≥ 2 √det B) ; se réduit à E_s (TG) quand det B = 1
static double compute_elastic_energy()
{
    double e = 0.0;
    #pragma omp parallel for reduction(+:e) schedule(static)
    for (int i = 0; i < NX*NY; ++i) {
        const double d = Bxx[i]*Byy[i] - Bxy[i]*Bxy[i];
        if (d > 0.0) e += 0.5*phi[i]*mu_lattice*(Bxx[i] + Byy[i] - 2.0 - std::log(d));
    }
    return e;
}

// Statistiques par tranche de φ (hors géométrie rigide), pour localiser la
// déformation que porte la queue diffuse quand la remise à zéro n'agit pas :
//   n, E_el (même densité que compute_elastic_energy), max‖B − I‖_F, max|J − 1|,
//   moyenne pondérée φ de |J − 1|. Tranches [φ_k, φ_{k+1}), la dernière inclut 1.
static constexpr int    NBANDS = 6;
static constexpr double BAND_EDGES[NBANDS + 1] = {1e-8, 1e-4, 1e-2, 0.1, 0.5, 0.9, 1.0};

static void write_B_bands(int counter, double time_phys)
{
    double n[NBANDS] = {}, e[NBANDS] = {}, dB[NBANDS] = {}, dJ[NBANDS] = {};
    double sJ[NBANDS] = {}, sp[NBANDS] = {};
    #pragma omp parallel for schedule(static) \
        reduction(+:n[:NBANDS],e[:NBANDS],sJ[:NBANDS],sp[:NBANDS]) reduction(max:dB[:NBANDS],dJ[:NBANDS])
    for (int i = 0; i < NUM; ++i) {
        const double p = phi[i];
        if (p < BAND_EDGES[0] || is_solid_geom(i)) continue;
        int k = 0;
        while (k < NBANDS - 1 && p >= BAND_EDGES[k + 1]) ++k;
        const double bxx = Bxx[i], bxy = Bxy[i], byy = Byy[i];
        const double d = bxx*byy - bxy*bxy;
        const double J = (d > 0.0) ? std::sqrt(d) : 0.0;
        const double nB = std::sqrt((bxx-1.0)*(bxx-1.0) + 2.0*bxy*bxy + (byy-1.0)*(byy-1.0));
        n[k] += 1.0;
        if (d > 0.0) e[k] += 0.5*p*mu_lattice*(bxx + byy - 2.0 - std::log(d));
        dB[k] = std::max(dB[k], nB);
        dJ[k] = std::max(dJ[k], std::abs(J - 1.0));
        sJ[k] += p*std::abs(J - 1.0);  sp[k] += p;
    }
    fprintf(fp_bands, "%d  %.8e", counter, time_phys);
    for (int k = 0; k < NBANDS; ++k)
        fprintf(fp_bands, "  %.0f  %.6e  %.6e  %.6e  %.6e",
                n[k], e[k], dB[k], dJ[k], sp[k] > 0.0 ? sJ[k]/sp[k] : 0.0);
    fputc('\n', fp_bands);
}

static double compute_flag_mass()
{
    double mass = 0.0;
    #pragma omp parallel for reduction(+:mass)
    for (int i = 0; i < NUM; i++){
        if (is_solid_geom(i)) continue;
        mass += phi[i];
    }
    return mass;
}

// Nœuds « solide souple » : φ > phi_seuil, hors géométrie rigide. J et div(u)
// sont évalués sur CE MÊME ensemble, pondérés par φ, pour être comparables.
static inline bool in_flag(int i) { return phi[i] > phi_seuil && !is_solid_geom(i); }

static void compute_J_stats(double& J_mean, double& J_min, double& J_max)
{
    double sum_J   = 0.0;
    double sum_phi = 0.0;
    double j_min   =  1e30;
    double j_max   = -1e30;

    #pragma omp parallel for reduction(+:sum_J,sum_phi) \
                             reduction(min:j_min) reduction(max:j_max)
    for (int i = 0; i < NUM; i++)
    {
        if (!in_flag(i)) continue;
        const double phi_i = phi[i];
        const double detB = det_B[i];
        const double J = (detB > 0.0) ? std::sqrt(detB) : 0.0;
        sum_J   += phi_i*J;
        sum_phi += phi_i;
        if (J < j_min) j_min = J;
        if (J > j_max) j_max = J;
    }

    J_mean = (sum_phi > 1e-12) ? sum_J / sum_phi : 1.0;
    J_min  = (j_min <  1e29)   ? j_min            : 1.0;
    J_max  = (j_max > -1e29)   ? j_max            : 1.0;
}

// Localisation des extrêmes de J (in_flag) et dispersion de J au CŒUR du solide.
// J_min/J_max sont dominés par quelques cellules d'interface à l'encastrement
// (φ faible, contrainte négligeable) ; le cœur (φ > 0.9) mesure le solide lui-même.
//   dJcore_p99, dJcore_max = percentile 99 et max de |J − 1| sur φ > 0.9
struct JExtra { int i_min, j_min, i_max, j_max; double phi_min, phi_max, p99, mx; };
static std::vector<double> core_dJ;

static JExtra compute_J_extra()
{
    JExtra e{-1, -1, -1, -1, 0.0, 0.0, 0.0, 0.0};
    double j_min = 1e30, j_max = -1e30;
    int c_min = -1, c_max = -1;
    core_dJ.clear();
    for (int i = 0; i < NUM; i++) {
        if (!in_flag(i)) continue;
        const double detB = det_B[i];
        const double J = (detB > 0.0) ? std::sqrt(detB) : 0.0;
        if (J < j_min) { j_min = J; c_min = i; }
        if (J > j_max) { j_max = J; c_max = i; }
        if (phi[i] > 0.9) core_dJ.push_back(std::abs(J - 1.0));
    }
    if (c_min >= 0) { e.i_min = c_min % NX; e.j_min = c_min / NX; e.phi_min = phi[c_min]; }
    if (c_max >= 0) { e.i_max = c_max % NX; e.j_max = c_max / NX; e.phi_max = phi[c_max]; }
    if (!core_dJ.empty()) {
        const std::size_t k = static_cast<std::size_t>(0.99 * (core_dJ.size() - 1));
        std::nth_element(core_dJ.begin(), core_dJ.begin() + k, core_dJ.end());
        e.p99 = core_dJ[k];
        e.mx  = *std::max_element(core_dJ.begin() + k, core_dJ.end());
    }
    return e;
}

// div(u) = tr L = Lxx + Lyy, avec EXACTEMENT le stencil de ∇u du transport de B
// (muscl_compute_L → g_grad_method : E4 si force_iso=1), sur les nœuds in_flag.
// Cohérent avec J : d(ln J)/dt = tr L le long des trajectoires.
static std::vector<double> dLxx, dLxy, dLyx, dLyy;

static void compute_divu_stats(double& divu_mean, double& divu_rms, double& divu_max)
{
    if ((int)dLxx.size() != NUM) {
        dLxx.assign(NUM, 0.0); dLxy.assign(NUM, 0.0);
        dLyx.assign(NUM, 0.0); dLyy.assign(NUM, 0.0);
    }
    muscl_compute_L(NX-1, NY-1, 1.0, ux.data(), uy.data(),
                    dLxx.data(), dLxy.data(), dLyx.data(), dLyy.data());

    double sum = 0.0, sum2 = 0.0, sum_phi = 0.0, mx = 0.0;
    #pragma omp parallel for reduction(+:sum,sum2,sum_phi) reduction(max:mx)
    for (int i = 0; i < NUM; i++) {
        if (!in_flag(i)) continue;
        const double p    = phi[i];
        const double divu = dLxx[i] + dLyy[i];
        sum     += p*divu;
        sum2    += p*divu*divu;
        sum_phi += p;
        if (std::abs(divu) > mx) mx = std::abs(divu);
    }
    divu_mean = (sum_phi > 1e-12) ? sum / sum_phi             : 0.0;
    divu_rms  = (sum_phi > 1e-12) ? std::sqrt(sum2 / sum_phi) : 0.0;
    divu_max  = mx;
}

// ─────────────────────────────────────────────────────────────────────────────
//  Diagnostic de dérive : force élastique NETTE ΣF + centroïde du drapeau.
//
//  Fx_net, Fy_net = Σ Fx, Σ Fy sur TOUTE la grille = quantité de mouvement
//  injectée dans le LBM par la contrainte élastique à ce pas. F étant forcée à 0
//  dans le solide rigide (cf. calculate_force), ΣF est la réaction d'ancrage
//  nette. Pour une oscillation symétrique, sa MOYENNE temporelle doit être ≈ 0 :
//  un offset DC sur Fy_net (resp. Fx_net) = source parasite de momentum → dérive.
//
//  x_c, y_c = centroïde pondéré φ du drapeau FLEXIBLE uniquement (cellules hors
//  disque+pied rigide), donc isolé de la grosse masse fixe du cylindre. Sa
//  trajectoire = la dérive géométrique réelle du solide souple.
//
//  Lecture croisée :
//    • ⟨Fy_net⟩ ≠ 0           → source de momentum parasite (stencil/reset au bord)
//    • ⟨ΣF⟩ ≈ 0 mais x_c/y_c dérive → décrochage purement advectif (pied non ancré)
static void compute_force_centroid(double& Fx_net, double& Fy_net,
                                   double& x_c, double& y_c)
{
    double sFx = 0.0, sFy = 0.0;
    double sPx = 0.0, sPy = 0.0, sP = 0.0;
    #pragma omp parallel for schedule(static) \
            reduction(+:sFx,sFy,sPx,sPy,sP)
    for (int idx = 0; idx < NUM; ++idx) {
        sFx += Fx[idx];
        sFy += Fy[idx];
        if (is_solid_geom(idx)) continue;          // exclut disque + pied rigide
        const double p = phi[idx];
        if (p <= 0.0) continue;
        const int i = idx % NX, j = idx / NX;
        sPx += p * x_phys(i);
        sPy += p * y_phys(j);
        sP  += p;
    }
    Fx_net = sFx;
    Fy_net = sFy;
    x_c = (sP > 1e-12) ? sPx / sP : 0.0;
    y_c = (sP > 1e-12) ? sPy / sP : 0.0;
}

// ─────────────────────────────────────────────────────────────────────────────
//  Diagnostic « CFL élastique » : le pic de force et le kick de vitesse qu'il
//  injecte par pas. Hypothèse à tester (β-criterion) : la catastrophe démarre à
//  un du_el/c_s ≈ FIXE à travers les cas (LDC μ_s faible vs Turek μ_s fort).
//
//    maxF   = max_grille |F| (densité de force lattice, lu/ts²)
//    du_el  = max_grille |F|/ρ = kick de vitesse élastique par pas (lu/ts)
//             → normalisé par c_s, c'est le « CFL » de la force élastique.
//    maxDevB= max sur l'interface (0<φ<1) de ‖dev(B)‖_F = amplitude du forçage
//             qui pilote la borne haute β_max ∝ ε ρ /(mu_lattice·|devB|·β).
static void compute_elastic_cfl(double& maxF, double& du_el, double& maxDevB)
{
    double mF = 0.0, mdu = 0.0, mdev = 0.0;
    #pragma omp parallel for schedule(static) reduction(max:mF,mdu,mdev)
    for (int idx = 0; idx < NUM; ++idx) {
        const double fmag = std::sqrt(Fx[idx]*Fx[idx] + Fy[idx]*Fy[idx]);
        if (fmag > mF) mF = fmag;
        const double r = rho[idx];
        const double du = (r > 1e-12) ? fmag / r : 0.0;
        if (du > mdu) mdu = du;
        // ‖dev(B)‖ seulement dans la bande d'interface (là où vit le terme 1)
        const double p = phi[idx];
        if (p > 1e-4 && p < 1.0 - 1e-4) {
            const double bxx = Bxx[idx], bxy = Bxy[idx], byy = Byy[idx];
            const double h   = 0.5*(bxx + byy);
            const double dev = std::sqrt((bxx-h)*(bxx-h) + 2.0*bxy*bxy
                                        + (byy-h)*(byy-h));
            if (dev > mdev) mdev = dev;
        }
    }
    maxF = mF; du_el = mdu; maxDevB = mdev;
}
// ─────────────────────────────────────────────────────────────────────────────
//  Flush du buffer vers le disque
// ─────────────────────────────────────────────────────────────────────────────
static void flush_buf()
{
    if (!fp_cons || cons_buf.empty()) return;
    for (const auto& line : cons_buf)
        fputs(line.c_str(), fp_cons);
    fflush(fp_cons);
    cons_buf.clear();
}

// ─────────────────────────────────────────────────────────────────────────────
//  API publique
// ─────────────────────────────────────────────────────────────────────────────
void conservation_init()
{
    M0_lat  = compute_mass();
    M0_flag = compute_flag_mass();
    V0_lat  = M0_flag;
    V0_phys = V0_lat * dx * dx;

    const std::string path = OUTPUT_DIR + "/conservation.dat";
    fp_cons = fopen(path.c_str(), "w");
    if (!fp_cons)
    {
        fprintf(stderr, "[conservation] Cannot open %s\n", path.c_str());
        return;
    }
    fprintf(fp_cons,
        "# conservation_v2\n"
        "# ──────────────────────────────────────────────────────────────────\n"
        "# Conservation de la phase solide (VOF)\n"
        "# V0_lat  = %f  lu²  (Σφ drapeau souple, hors géométrie rigide)\n"
        "# M0_lat  = %f  lu²  (Σφ grille entière)\n"
        "# dM_rel = (Σφ − M0_lat) / V0_lat  (erreur rapportée au drapeau souple)\n"
        "# J = sqrt(det(B)), div(u) = tr(∇u) (même stencil que le transport de B)\n"
        "#   moyennes pondérées φ sur les nœuds φ > phi_seuil hors géométrie rigide\n"
        "# i/j/phi_Jmin, i/j/phi_Jmax : nœud (lattice) et φ des extrêmes de J\n"
        "# dJcore_p99, dJcore_max : percentile 99 et max de |J−1| sur φ > 0.9\n"
        "# E_el = Σ ½φG(tr B − 2 − ln det B) [lattice] ; E_reset = énergie détruite par la remise\n"
        "#   à zéro de B (φ < phi_seuil_B), cumulée ; n_reset = nœuds remis à zéro,\n"
        "#   cumulés ; n_reenter = nœuds remis à zéro repassés au-dessus du seuil, cumulés\n"
        "# ──────────────────────────────────────────────────────────────────\n"
        "# step  time[s]   dM_rel  "
        "J_mean  J_min  J_max  "
        "divu_mean[1/ts]  divu_rms[1/ts]  divu_max[1/ts]  "
        "Fx_net[lu/ts2]  Fy_net[lu/ts2]  x_c[m]  y_c[m]  "
        "maxF[lu/ts2]  du_el[lu/ts]  du_el/cs  maxDevB  "
        "i_Jmin  j_Jmin  phi_Jmin  i_Jmax  j_Jmax  phi_Jmax  dJcore_p99  dJcore_max  "
        "E_el  E_reset  n_reset  n_reenter\n",
        V0_lat, M0_lat);
    fflush(fp_cons);

    if (diag_B_bands) {
        fp_bands = fopen((OUTPUT_DIR + "/B_bands.dat").c_str(), "w");
        if (fp_bands) {
            fprintf(fp_bands,
                "# Statistiques par tranche de φ (hors géométrie rigide) : pour chaque tranche k,\n"
                "#   n_k, E_el_k = Σ ½φG(tr B − 2 − ln det B) [lattice], dB_k = max‖B − I‖_F,\n"
                "#   dJmax_k = max|J − 1|, dJmean_k = Σφ|J − 1| / Σφ, J = √det B\n"
                "# tranches :");
            for (int k = 0; k < NBANDS; ++k)
                fprintf(fp_bands, " %d=[%g,%g%c", k, BAND_EDGES[k], BAND_EDGES[k+1],
                        k == NBANDS - 1 ? ']' : ')');
            fprintf(fp_bands, "\n# step  time[s]");
            for (int k = 0; k < NBANDS; ++k)
                fprintf(fp_bands, "  n_%d  E_el_%d  dB_%d  dJmax_%d  dJmean_%d", k, k, k, k, k);
            fputc('\n', fp_bands);
        }
    }

    printf("[conservation] Initialised — V0 = %.6e  M0 = %.6e\n", V0_lat, M0_lat);
}

void conservation_step(int counter, int every)
{
    if (!fp_cons)              return;
    if (counter % every != 0)  return;

    const double time_phys = counter * dt;
    const double M_lat  = compute_mass();
    const double dM_rel = (M0_flag > 1e-12) ? (M_lat - M0_lat) / M0_flag : 0.0;
    double J_mean = 1.0, J_min = 1.0, J_max = 1.0;
    compute_J_stats(J_mean, J_min, J_max);
    double divu_mean, divu_rms, divu_max;
    compute_divu_stats(divu_mean, divu_rms, divu_max);
    double Fx_net, Fy_net, x_c, y_c;
    compute_force_centroid(Fx_net, Fy_net, x_c, y_c);
    double maxF, du_el, maxDevB;
    compute_elastic_cfl(maxF, du_el, maxDevB);
    const JExtra je = compute_J_extra();
    const double cs = std::sqrt(cs2);
    char line[1024];
    snprintf(line, sizeof(line),
        "%d  %.8e  %+.8e  %.8e  %.8e  %.8e"
        "  %+.8e  %.8e  %.8e"
        "  %+.8e  %+.8e  %.8e  %.8e"
        "  %.8e  %.8e  %.8e  %.8e"
        "  %d  %d  %.4f  %d  %d  %.4f  %.6e  %.6e"
        "  %.8e  %.8e  %lld  %lld\n",
        counter, time_phys, dM_rel,
        J_mean, J_min, J_max,
        divu_mean, divu_rms, divu_max,
        Fx_net, Fy_net, x_c, y_c,
        maxF, du_el, (cs > 1e-12 ? du_el / cs : 0.0), maxDevB,
        je.i_min, je.j_min, je.phi_min, je.i_max, je.j_max, je.phi_max,
        je.p99, je.mx,
        compute_elastic_energy(), reset_energy_cum, reset_count_cum, reset_reenter_cum);
    cons_buf.push_back(line);
    if (fp_bands) write_B_bands(counter, time_phys);
    if (static_cast<int>(cons_buf.size()) >= CONS_FLUSH) {
        flush_buf();
        if (fp_bands) fflush(fp_bands);
    }
}

void conservation_close()
{
    flush_buf();
    if (fp_bands) { fclose(fp_bands); fp_bands = nullptr; }
    if (fp_cons)
    {
        fclose(fp_cons);
        fp_cons = nullptr;
        printf("[conservation] Fichier conservation.dat fermé.\n");
    }
}