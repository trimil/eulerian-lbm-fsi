#pragma once
// =============================================================================
//  arnoldi.hpp — Spectre du pas de temps réel (diagnostic d'instabilité)
//
//  Activé par ARNOLDI="N0,K,m,i0,i1,j0,j1" : au pas N0, on fige l'état complet x0,
//  puis on applique Arnoldi (m vecteurs) à l'opérateur linéarisé du propagateur sur
//  K pas (K pair : MTHINC alterne x/y d'un pas à l'autre),
//      A v = S⁻¹ [Φ_K(x0 + ε S v) − Φ_K(x0)] / ε ,
//  Φ_K = K appels de liang_consistent_advance, le code tel quel. S = échelle par
//  champ (RMS sur la fenêtre). Perturbations et réponses restreintes à la fenêtre
//  [i0,i1]×[j0,j1] (projection), avec masques : φ seulement à l'interface
//  (1e-6 < φ < 1−1e-6), B et R^{n−1} seulement où φ > 1e-8 (sinon B est remis à I).
//  Sorties dans OUTPUT_DIR/arnoldi/ : H.bin ((m+1)×m), V.bin ((m+1)×N), meta.txt.
//  Le post-traitement (valeurs/vecteurs de Ritz) est fait en Python. Puis exit.
// =============================================================================
#include <vector>
#include <string>
#include <random>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <omp.h>
#include "globals.hpp"
#include "muscl.h"
#include "liang_consistent_mthinc.hpp"

namespace arnoldi {

struct Field { std::string name; std::vector<double>* v; int kind; };  // kind 0 : partout, 1 : interface φ, 2 : φ > 1e-8

inline std::vector<Field> perturbed_fields()
{
    auto& w = cmt::ws;
    auto R = muscl_state_vectors();
    std::vector<Field> F;
    for (int q = 0; q < NPOP; ++q) F.push_back({"f" + std::to_string(q), nullptr, 0});   // f traité à part (stride 9)
    F.push_back({"phi", &phi, -1});   // −1 : non perturbé (seuils 1e-8 de φ), mais propagé
    F.push_back({"Bxx", &Bxx, 2}); F.push_back({"Bxy", &Bxy, 2}); F.push_back({"Byy", &Byy, 2});
    F.push_back({"Rxx_prev", R[0], 2}); F.push_back({"Rxy_prev", R[1], 2}); F.push_back({"Ryy_prev", R[2], 2});
    F.push_back({"ux", &ux, 0}); F.push_back({"uy", &uy, 0});
    F.push_back({"p", &pressure, 0}); F.push_back({"rho", &rho, 0});
    F.push_back({"Fx", &Fx, 0}); F.push_back({"Fy", &Fy, 0});
    F.push_back({"K", &w.K, 0}); F.push_back({"txx", &w.txx, 0});
    F.push_back({"txy", &w.txy, 0}); F.push_back({"tyy", &w.tyy, 0});
    return F;
}

// Tous les tableaux qui portent l'état d'un pas au suivant (copie complète).
struct Snapshot {
    std::vector<std::vector<double>> d;
    std::vector<unsigned char> rf;
    bool have_tau = false, have_uprev = false; int ab2 = 0;
    static std::vector<std::vector<double>*> list() {
        auto& w = cmt::ws; auto R = muscl_state_vectors();
        return { &f, &f2, &phi, &Bxx, &Bxy, &Byy, &Bxx_old, &Bxy_old, &Byy_old,
                 &ux, &uy, &pressure, &rho, &rho_prev, &Fx, &Fy,
                 &sigma_s_xx, &sigma_s_xy, &sigma_s_yy, &det_B,
                 &qx_lbm, &qy_lbm, &qx_prev, &qy_prev,
                 &w.K, &w.txx, &w.txy, &w.tyy, &w.uF, &w.pn, &w.nrho,
                 &w.ux_prev, &w.uy_prev, &w.phi_next, &w.rho_next,
                 R[0], R[1], R[2] };
    }
    void save() {
        auto L = list(); d.resize(L.size());
        for (size_t k = 0; k < L.size(); ++k) d[k] = *L[k];
        rf = reset_flag; have_tau = cmt::ws.have_tau; have_uprev = cmt::ws.have_uprev;
        ab2 = muscl_ab2_counter();
    }
    void restore() const {
        auto L = list();
        for (size_t k = 0; k < L.size(); ++k) *L[k] = d[k];
        reset_flag = rf; cmt::ws.have_tau = have_tau; cmt::ws.have_uprev = have_uprev;
        muscl_ab2_counter() = ab2;
    }
};

// Masse figée dans la perturbation (ARNOLDI_FREEZE_PHI=1) : la référence enregistre
// φ^{n+1} de MTHINC à chaque pas (cellules non nulles, profil à support compact) ; le
// jumeau perturbé le rejoue à la place du sien. Les deux jumeaux ont alors le même φ,
// donc le même ρ^{n+1} dans le terme de lien : seule la réponse de f, B, σ, F reste.
namespace frz {
inline int mode = 0, base = 0;                     // 0 : inactif, 1 : enregistre, 2 : rejoue
inline std::vector<std::vector<int>> idx;
inline std::vector<std::vector<double>> val;
inline double dmax = 0.0;                          // max |φ^{n+1} propre − imposé| (jumeau)
inline void hook(int step)
{
    auto& w = cmt::ws; const int s = step - base;
    if (mode == 1) {
        auto& I = idx[s]; auto& V = val[s]; I.clear(); V.clear();
        for (int c = 0; c < NUM; ++c) if (w.phi_next[c] != 0.0) { I.push_back(c); V.push_back(w.phi_next[c]); }
    } else if (mode == 2) {
        std::vector<double> ref(NUM, 0.0);
        const auto& I = idx[s]; const auto& V = val[s];
        for (size_t k = 0; k < I.size(); ++k) ref[I[k]] = V[k];
        double m = 0.0;
        #pragma omp parallel for schedule(static) reduction(max:m)
        for (int c = 0; c < NUM; ++c) m = std::max(m, std::fabs(w.phi_next[c] - ref[c]));
        dmax = std::max(dmax, m);
        w.phi_next.swap(ref);
        const double dr = rho_2 - rho_1;
        #pragma omp parallel for schedule(static)
        for (int c = 0; c < NUM; ++c) w.rho_next[c] = rho_1 + dr*w.phi_next[c];
    }
}
} // namespace frz

// Force élastique figée (ARNOLDI_FREEZE_F=1) : la référence enregistre F = ∇·σ (Fx, Fy) à la fin
// de chaque pas ; le jumeau perturbé la remplace par celle-ci. F n'intervient que par Fx/Fy
// (collision, demi-force, CL) ; Brinkman est recalculé avec la vitesse propre de chaque jumeau.
// Coupe la boucle δu → δB → δσ → δF → δu.
namespace frzF {
inline int mode = 0, base = 0;
inline std::vector<std::vector<int>> idx;
inline std::vector<std::vector<double>> vx, vy;
inline double dmax = 0.0;                          // max |F propre − imposée| (jumeau)
inline void hook(int step)
{
    const int s = step - base;
    if (mode == 1) {
        auto& I = idx[s]; auto& X = vx[s]; auto& Y = vy[s]; I.clear(); X.clear(); Y.clear();
        for (int c = 0; c < NUM; ++c) if (Fx[c] != 0.0 || Fy[c] != 0.0) { I.push_back(c); X.push_back(Fx[c]); Y.push_back(Fy[c]); }
    } else if (mode == 2) {
        std::vector<double> rx(NUM, 0.0), ry(NUM, 0.0);
        const auto& I = idx[s];
        for (size_t k = 0; k < I.size(); ++k) { rx[I[k]] = vx[s][k]; ry[I[k]] = vy[s][k]; }
        double m = 0.0;
        #pragma omp parallel for schedule(static) reduction(max:m)
        for (int c = 0; c < NUM; ++c) m = std::max(m, std::max(std::fabs(Fx[c]-rx[c]), std::fabs(Fy[c]-ry[c])));
        dmax = std::max(dmax, m);
        Fx.swap(rx); Fy.swap(ry);
    }
}
} // namespace frzF

// Vitesse de lien figée (ARNOLDI_FREEZE_LINK=1) : la référence enregistre u^n (ux, uy) au début
// de chaque pas, sur les nœuds lus par le terme de lien (voisinage 3×3 des nœuds où il est actif) ;
// le jumeau l'utilise dans u_ℓ à la place de sa propre vitesse (δu_ℓ = 0 ⇒ δΔ_q = 0 à δρ = 0).
// Tout le reste du jumeau (f^eq, forçage, reconstruction) garde sa propre vitesse.
namespace frzL {
inline int mode = 0, base = 0;
inline std::vector<std::vector<int>> idx;
inline std::vector<std::vector<double>> vx, vy;
inline std::vector<double> ox, oy;
inline std::vector<char> act;
inline void record(int s)
{
    const auto& w = cmt::ws;
    act.assign(NUM, 0);
    #pragma omp parallel for schedule(static)
    for (int j = 0; j < NY; ++j) for (int i = 0; i < NX; ++i) {
        const int c = j*NX + i; bool a = false;
        for (int dj = -1; dj <= 1 && !a; ++dj) for (int di = -1; di <= 1 && !a; ++di) {
            const int d = ((j+dj+NY)%NY)*NX + (i+di+NX)%NX;
            if (w.rho_next[d] != rho[c]) a = true;
        }
        if (a) act[c] = 1;
    }
    auto& I = idx[s]; auto& X = vx[s]; auto& Y = vy[s]; I.clear(); X.clear(); Y.clear();
    for (int j = 0; j < NY; ++j) for (int i = 0; i < NX; ++i) {
        bool near = false;
        for (int dj = -1; dj <= 1 && !near; ++dj) for (int di = -1; di <= 1 && !near; ++di)
            if (act[((j+dj+NY)%NY)*NX + (i+di+NX)%NX]) near = true;
        if (near) { const int c = j*NX + i; I.push_back(c); X.push_back(ux[c]); Y.push_back(uy[c]); }
    }
}
inline void replay(int s)
{
    ox = ux; oy = uy;
    const auto& I = idx[s];
    for (size_t k = 0; k < I.size(); ++k) { ox[I[k]] = vx[s][k]; oy[I[k]] = vy[s][k]; }
    link_ux = ox.data(); link_uy = oy.data();
}
} // namespace frzL

// crochet commun après l'étape MTHINC (avant la collision : ux, uy = u^n)
inline bool hook_phi = false, hook_link = false;
inline void pre_collide_hook(int step)
{
    if (hook_phi) frz::hook(step);
    if (hook_link) {
        const int s = step - frzL::base;
        if (frzL::mode == 1) frzL::record(s);
        else if (frzL::mode == 2) frzL::replay(s);
    }
}

// Jumeaux non linéaires (« breeding ») : ARNOLDI_BREED=1, ARNOLDI="n0,K,ncycles,i0,i1,j0,j1".
// Référence et copie perturbée évoluent avec le code tel quel ; tous les K pas, l'écart
// (tous les tableaux d'état, domaine entier) est ramené à une amplitude fixe. Pas de
// projection : l'écart converge vers la direction la plus instable de la vraie dynamique.
inline void breed()
{
    const char* e = std::getenv("ARNOLDI");
    int n0, K, nc, i0, i1, j0, j1;
    if (!e || std::sscanf(e, "%d,%d,%d,%d,%d,%d,%d", &n0, &K, &nc, &i0, &i1, &j0, &j1) != 7) return;
    const std::string dir = OUTPUT_DIR + "/arnoldi"; std::filesystem::create_directories(dir);
    const double rel = std::getenv("ARNOLDI_EPS") ? std::atof(std::getenv("ARNOLDI_EPS")) : 1e-6;
    auto L = Snapshot::list();
    // norme : vitesse dans la fenêtre
    auto unorm = [&](const std::vector<double>& ax, const std::vector<double>& ay,
                     const std::vector<double>& bx, const std::vector<double>& by) {
        double s2 = 0.0;
        for (int j = j0; j <= j1; ++j) for (int i = i0; i <= i1; ++i) {
            const int c = j*NX + i; const double dx_ = ax[c]-bx[c], dy_ = ay[c]-by[c]; s2 += dx_*dx_ + dy_*dy_; }
        return std::sqrt(s2);
    };
    double Umax = 0.0;
    for (int j = j0; j <= j1; ++j) for (int i = i0; i <= i1; ++i) Umax = std::max(Umax, std::hypot(ux[j*NX+i], uy[j*NX+i]));
    const double target = rel * std::max(Umax, 1e-8) * std::sqrt((double)(i1-i0+1)*(j1-j0+1));
    std::printf("\n[BREED] pas %d, K = %d, %d cycles, fenêtre i∈[%d,%d] j∈[%d,%d], |u|max = %.3e, amplitude relative %.1e\n",
                n0, K, nc, i0, i1, j0, j1, Umax, rel);
    const bool freeze = std::getenv("ARNOLDI_FREEZE_PHI") != nullptr;
    const bool freezeL = std::getenv("ARNOLDI_FREEZE_LINK") != nullptr;
    if (freeze) { frz::idx.assign(K, {}); frz::val.assign(K, {}); }
    if (freezeL) { frzL::idx.assign(K, {}); frzL::vx.assign(K, {}); frzL::vy.assign(K, {}); }
    hook_phi = freeze; hook_link = freezeL;
    if (freeze || freezeL) mthinc_hook = pre_collide_hook;
    std::printf("[BREED] vitesse de lien %s dans la perturbation\n", freezeL ? "FIGÉE (u^n de la référence dans u_ℓ du jumeau)" : "libre");
    std::printf("[BREED] masse %s dans la perturbation\n", freeze ? "FIGÉE (φ^{n+1} de la référence imposé au jumeau)" : "libre");
    const bool freezeF = std::getenv("ARNOLDI_FREEZE_F") != nullptr;
    if (freezeF) { frzF::idx.assign(K, {}); frzF::vx.assign(K, {}); frzF::vy.assign(K, {}); force_hook = frzF::hook; }
    std::printf("[BREED] force élastique %s dans la perturbation\n", freezeF ? "FIGÉE (F de la référence imposée au jumeau)" : "libre");
    // Projection de δu_x sur un mode de référence (ARNOLDI_PROJ = mode_breed.bin, même fenêtre)
    std::vector<double> pm; double pm_n = 0.0;
    if (const char* pp = std::getenv("ARNOLDI_PROJ")) {
        const long nw = (long)(i1-i0+1)*(j1-j0+1); pm.resize(nw);
        FILE* fp = std::fopen(pp, "rb");
        if (!fp || std::fread(pm.data(), sizeof(double), nw, fp) != (size_t)nw) { std::printf("[BREED] ERREUR lecture %s\n", pp); std::exit(1); }
        std::fclose(fp);
        for (double v : pm) pm_n += v*v;
        pm_n = std::sqrt(pm_n);
        std::printf("[BREED] projection de δu_x sur %s (%ld valeurs)\n", pp, nw);
    }
    double pr_start = 0.0;                                             // projection au début du cycle
    Snapshot Bs, Ps, Bn; Bs.save();
    {   // perturbation initiale : bruit sur f dans la fenêtre
        std::mt19937_64 rg(4242); std::normal_distribution<double> nd(0.0, 1.0);
        double fs = 0.0; long cnt = 0;
        for (int j = j0; j <= j1; ++j) for (int i = i0; i <= i1; ++i) for (int q = 1; q < NPOP; ++q) { fs += std::fabs(f[(long)(j*NX+i)*NPOP+q]); ++cnt; }
        fs /= cnt;
        for (int j = j0; j <= j1; ++j) for (int i = i0; i <= i1; ++i) for (int q = 0; q < NPOP; ++q)
            f[(long)(j*NX+i)*NPOP+q] += 1e-9*fs*nd(rg);
        Ps.save(); Bs.restore();
    }
    FILE* fg = std::fopen((dir + "/breed.txt").c_str(), "w");
    std::fprintf(fg, "# cycle  pas_fin  t_fin[s]  facteur  taux_par_pas  j_max  i_max  phi(j_max)  part_damier_x  proj  part_proj  taux_proj_par_pas\n");
    int n = n0; double prev = -1.0;
    for (int cyc = 1; cyc <= nc; ++cyc) {
        frz::base = n; frz::dmax = 0.0;
        frz::mode = freeze ? 1 : 0;
        frzF::base = n; frzF::dmax = 0.0; frzF::mode = freezeF ? 1 : 0;
        frzL::base = n; frzL::mode = freezeL ? 1 : 0; link_ux = link_uy = nullptr;
        Bs.restore(); for (int s = 0; s < K; ++s) liang_consistent_advance(n + s); Bn.save();
        frz::mode = freeze ? 2 : 0;
        frzF::mode = freezeF ? 2 : 0;
        frzL::mode = freezeL ? 2 : 0;
        Ps.restore(); for (int s = 0; s < K; ++s) liang_consistent_advance(n + s);
        frz::mode = 0; frzF::mode = 0; frzL::mode = 0; link_ux = link_uy = nullptr;
        double dphi = 0.0;                                             // doit rester 0 si figé
        for (int c = 0; c < NUM; ++c) dphi = std::max(dphi, std::fabs(phi[c] - Bn.d[2][c]));
        double dFj = 0.0;                                              // doit rester 0 si F figée
        for (int c = 0; c < NUM; ++c) dFj = std::max(dFj, std::max(std::fabs(Fx[c] - Bn.d[14][c]), std::fabs(Fy[c] - Bn.d[15][c])));
        // écart P − B sur tous les tableaux
        const std::vector<double> &bx = Bn.d[9], &by = Bn.d[10];      // indices de ux, uy dans list()
        const double dn = unorm(ux, uy, bx, by);
        if (prev < 0) prev = dn;
        const double fac = dn / prev, gr = std::log(fac)/K;
        // localisation et part en damier de δu_x
        double mx = 0; int jm = j0, im = i0; double hmax = 0, umx = 0;
        for (int j = j0; j <= j1; ++j) for (int i = i0+1; i < i1; ++i) {
            const int c = j*NX + i; const double d = ux[c]-bx[c];
            if (std::fabs(d) > mx) { mx = std::fabs(d); jm = j; im = i; }
            const double h = d - 0.25*((ux[c-1]-bx[c-1]) + 2*d + (ux[c+1]-bx[c+1]));
            hmax = std::max(hmax, std::fabs(h)); umx = std::max(umx, std::fabs(d));
        }
        const double tfin = (n + K) * dt;
        double pr = 0.0, pr_part = 0.0, pr_gr = 0.0;
        if (!pm.empty()) {
            double s2 = 0.0; long k = 0;
            for (int j = j0; j <= j1; ++j) for (int i = i0; i <= i1; ++i, ++k) {
                const int c = j*NX + i; const double d = ux[c]-bx[c]; pr += d*pm[k]; s2 += d*d; }
            pr /= pm_n; pr_part = s2 > 0 ? std::fabs(pr)/std::sqrt(s2) : 0.0;
            pr_gr = (pr_start != 0.0 && pr != 0.0) ? std::log(std::fabs(pr/pr_start))/K : 0.0;
        }
        std::printf("[BREED] cycle %d  t = %.4f s  facteur %.4f  taux/pas = %+.3e  max|δu_x| en (%d,%d) φ=%.2f  damier %.2f  max|δφ| %.1e  δφ_MTHINC %.1e  max|δF| %.1e  δF_propre %.1e  proj %+.3e  part_proj %.2f  taux_proj/pas %+.3e\n",
                    cyc, tfin, fac, gr, im, jm, phi[jm*NX+im], umx > 0 ? hmax/umx : 0.0, dphi, frz::dmax,
                    dFj, frzF::dmax, pr, pr_part, pr_gr);
        std::fprintf(fg, "%d %d %.6f %.6e %.6e %d %d %.4f %.4f %.6e %.4f %.6e\n", cyc, n+K, tfin, fac, gr, jm, im, phi[jm*NX+im], umx > 0 ? hmax/umx : 0.0, pr, pr_part, pr_gr);
        std::fflush(fg); std::fflush(stdout);
        if (!std::isfinite(dn)) { std::printf("[BREED] ERREUR : NaN\n"); std::exit(1); }
        // P ← B + (P − B)·target/dn, sur tous les tableaux
        const double a = target / dn;
        auto Lst = Snapshot::list();
        for (size_t k = 0; k < Lst.size(); ++k) {
            auto& P = *Lst[k]; const auto& Bv = Bn.d[k];
            #pragma omp parallel for schedule(static)
            for (long q = 0; q < (long)P.size(); ++q) P[q] = Bv[q] + a*(P[q] - Bv[q]);
        }
        prev = target; pr_start = a*pr;
        // dernier cycle : écrire le mode (fenêtre) : δux, δuy, δp, δφ, δBxy, δFx, δρ
        if (cyc == nc) {
            FILE* fm = std::fopen((dir + "/mode_breed.bin").c_str(), "wb");
            const int idx[] = {9, 10, 11, 2, 4, 14, 12};          // ux uy p phi Bxy Fx rho
            for (int id : idx) for (int j = j0; j <= j1; ++j) for (int i = i0; i <= i1; ++i) {
                const int c = j*NX + i; const double d = ((*Lst[id])[c] - Bn.d[id][c]);
                std::fwrite(&d, sizeof(double), 1, fm); }
            std::fclose(fm);
            FILE* fb = std::fopen((dir + "/base_breed.bin").c_str(), "wb");
            for (int id : {2, 9, 10, 12}) for (int j = j0; j <= j1; ++j) std::fwrite(&Bn.d[id][j*NX+i0], sizeof(double), i1-i0+1, fb);
            std::fclose(fb);
            FILE* mt = std::fopen((dir + "/meta_breed.txt").c_str(), "w");
            std::fprintf(mt, "i0 %d\ni1 %d\nj0 %d\nj1 %d\nchamps_mode ux uy p phi Bxy Fx rho\nchamps_base phi ux uy rho\n", i0, i1, j0, j1);
            std::fclose(mt);
        }
        Ps.save(); Bs = Bn; n += K;
    }
    std::fclose(fg);
    std::printf("[BREED] terminé → %s\n", dir.c_str());
    std::exit(0);
}

inline void run(int N0)
{
    if (std::getenv("ARNOLDI_BREED")) { breed(); return; }
    const char* e = std::getenv("ARNOLDI");
    int n0, K, m, i0, i1, j0, j1;
    if (!e || std::sscanf(e, "%d,%d,%d,%d,%d,%d,%d", &n0, &K, &m, &i0, &i1, &j0, &j1) != 7) return;
    (void)N0;
    const double eps = std::getenv("ARNOLDI_EPS") ? std::atof(std::getenv("ARNOLDI_EPS")) : 1e-6;
    const std::string dir = OUTPUT_DIR + "/arnoldi";
    std::filesystem::create_directories(dir);
    auto FL = perturbed_fields();
    const int ni = i1 - i0 + 1, nj = j1 - j0 + 1, nn = ni*nj, nf = (int)FL.size();
    const long N = (long)nf*nn;

    // Masques (sur l'état de base) et échelles physiques S0 (RMS sur la fenêtre, avec planchers)
    std::vector<char> mask(N, 0);
    std::vector<double> S0(nf, 1.0);
    for (int a = 0; a < nf; ++a) {
        double s2 = 0.0; long cnt = 0;
        for (int jj = 0; jj < nj; ++jj) for (int ii = 0; ii < ni; ++ii) {
            const int c = (j0+jj)*NX + (i0+ii); const double ph = phi[c];
            const bool ok = FL[a].kind >= 0 && (FL[a].kind == 0 || (FL[a].kind == 1 && ph > 1e-6 && ph < 1.0-1e-6)
                                                || (FL[a].kind == 2 && ph > 1e-8));
            mask[(long)a*nn + jj*ni + ii] = ok;
            const double val = (a < NPOP) ? f[(long)c*NPOP + a] : (*FL[a].v)[c];
            s2 += val*val; ++cnt;
        }
        const std::string& nm = FL[a].name; double fl = 1e-12;
        if (a < NPOP) fl = 1e-6;
        else if (nm == "phi" || nm == "rho" || nm[0] == 'B') fl = 1e-3;
        else if (nm[0] == 'R') fl = 1e-10;
        else if (nm == "ux" || nm == "uy") fl = 1e-7;
        else if (nm == "p") fl = 1e-9;
        else if (nm == "K") fl = 1e-14;
        S0[a] = std::max(cnt ? std::sqrt(s2/cnt) : 0.0, fl);
    }
    std::vector<double> S = S0;                       // échelles de la norme (équilibrées)
    auto fid = [&](long k) { return (int)(k / nn); };
    auto get = [&](std::vector<double>& y) {          // état → vecteur réduit, divisé par S
        y.assign(N, 0.0);
        #pragma omp parallel for schedule(static)
        for (int a = 0; a < nf; ++a)
            for (int jj = 0; jj < nj; ++jj) for (int ii = 0; ii < ni; ++ii) {
                const long k = (long)a*nn + jj*ni + ii;
                if (!mask[k] && FL[a].kind >= 0) continue;
                const int c = (j0+jj)*NX + (i0+ii);
                y[k] = ((a < NPOP) ? f[(long)c*NPOP + a] : (*FL[a].v)[c]) / S[a];
            }
    };
    auto dot = [&](const std::vector<double>& x, const std::vector<double>& y) {
        double r = 0.0;
        #pragma omp parallel for reduction(+:r) schedule(static)
        for (long k = 0; k < N; ++k) r += x[k]*y[k];
        return r;
    };
    auto propagate = [&]() { for (int s = 0; s < K; ++s) liang_consistent_advance(n0 + s); };

    std::cout << "\n[ARNOLDI] pas " << n0 << ", K = " << K << ", m = " << m
              << ", fenêtre i∈[" << i0 << "," << i1 << "] j∈[" << j0 << "," << j1
              << "], dimension " << N << ", ε = " << eps << "\n";
    Snapshot x0; x0.save();
    std::vector<double> base;
    auto compute_base = [&]() { x0.restore(); propagate(); get(base); x0.restore(); };
    compute_base();
    {   std::vector<double> b2; propagate(); get(b2); x0.restore();
        double dmax = 0.0; for (long k = 0; k < N; ++k) dmax = std::max(dmax, std::fabs(b2[k]-base[k]));
        std::printf("[ARNOLDI] contrôle de reproductibilité : max|Φ(x0) − Φ(x0)| = %.3e (doit être 0)\n", dmax);
    }

    // A v = S⁻¹ J (S v). Perturbation réelle δx = (ε/c) S v, c = ||S v / S0|| : amplitude
    // relative aux échelles physiques S0 toujours égale à ε, quel que soit l'équilibrage.
    auto matvec = [&](const std::vector<double>& v, std::vector<double>& w, double amp) {
        double c2 = 0.0;
        for (long k = 0; k < N; ++k) if (mask[k]) { const double z = v[k]*S[fid(k)]/S0[fid(k)]; c2 += z*z; }
        const double c = std::sqrt(c2);
        x0.restore();
        #pragma omp parallel for schedule(static)
        for (int a = 0; a < nf; ++a)
            for (int jj = 0; jj < nj; ++jj) for (int ii = 0; ii < ni; ++ii) {
                const long k = (long)a*nn + jj*ni + ii; if (!mask[k]) continue;
                const int cc = (j0+jj)*NX + (i0+ii);
                const double d = amp/c * S[a]*v[k];
                if (a < NPOP) f[(long)cc*NPOP + a] += d; else (*FL[a].v)[cc] += d;
            }
        propagate(); get(w); x0.restore();
        for (long k = 0; k < N; ++k) w[k] = (w[k] - base[k]) * c / amp;
    };
    auto randv = [&](std::vector<double>& v, unsigned seed) {
        std::mt19937_64 rg(seed); std::normal_distribution<double> nd0(0.0, 1.0);
        v.assign(N, 0.0); for (long k = 0; k < N; ++k) if (mask[k]) v[k] = nd0(rg);
        const double nv = std::sqrt(dot(v, v)); for (auto& x : v) x /= nv;
    };
    {   // contrôle de linéarité
        std::vector<double> v, y1, y2; randv(v, 99);
        matvec(v, y1, eps); matvec(v, y2, 0.1*eps);
        double num = 0, den = 0; for (long k = 0; k < N; ++k) { num += (y1[k]-y2[k])*(y1[k]-y2[k]); den += y1[k]*y1[k]; }
        std::printf("[ARNOLDI] contrôle de linéarité : |A_ε v − A_ε/10 v| / |A_ε v| = %.2e\n", std::sqrt(num/std::max(den,1e-300)));
        if (!std::isfinite(den)) { std::printf("[ARNOLDI] ERREUR : réponse non finie\n"); std::exit(1); }
    }
    for (int pass = 0; pass < 2; ++pass) {           // équilibrage (similitude diagonale)
        std::vector<double> v, y; randv(v, 777 + pass); matvec(v, y, eps);
        std::printf("[ARNOLDI] équilibrage %d :", pass);
        std::vector<double> r(nf, 1.0);
        for (int a = 0; a < nf; ++a) {
            double r2 = 0; long c = 0;
            for (long k = (long)a*nn; k < (long)(a+1)*nn; ++k) if (mask[k]) { r2 += y[k]*y[k]; ++c; }
            r[a] = c ? std::sqrt(r2/c*(double)N) : 1.0;
            if (!std::isfinite(r[a])) { std::printf("\n[ARNOLDI] ERREUR : réponse non finie (%s)\n", FL[a].name.c_str()); std::exit(1); }
            std::printf(" %s×%.1e", FL[a].name.c_str(), r[a]);
        }
        std::printf("\n");
        for (int a = 0; a < nf; ++a) if (r[a] > 0) S[a] *= r[a];
        compute_base();
    }

    if (std::getenv("ARNOLDI_POWER")) {          // itération de puissance : taux dominant robuste
        std::vector<double> v, wv; randv(v, 12345);
        FILE* fg = std::fopen((dir + "/power.txt").c_str(), "w");
        std::fprintf(fg, "# it  |A v|  taux_par_pas  cos(v_k, v_{k-1})\n");
        for (int it = 1; it <= m; ++it) {
            matvec(v, wv, eps);
            for (long k = 0; k < N; ++k) if (!mask[k]) wv[k] = 0.0;
            const double g = std::sqrt(dot(wv, wv));
            for (auto& x : wv) x /= g;
            const double cs = dot(v, wv); v.swap(wv);
            std::printf("[ARNOLDI] puissance %d/%d  |A v| = %.5f  taux/pas = %+.3e  cos = %+.4f\n",
                        it, m, g, std::log(g)/K, cs); std::fflush(stdout);
            std::fprintf(fg, "%d %.8e %.6e %.6f\n", it, g, std::log(g)/K, cs); std::fflush(fg);
            if (!std::isfinite(g)) { std::printf("[ARNOLDI] ERREUR : NaN\n"); std::exit(1); }
        }
        std::fclose(fg);
        FILE* fv = std::fopen((dir + "/mode.bin").c_str(), "wb");
        std::vector<double> X(N); for (long k = 0; k < N; ++k) X[k] = v[k]*S[fid(k)];   // unités physiques
        std::fwrite(X.data(), sizeof(double), N, fv); std::fclose(fv);
    }
    std::vector<std::vector<double>> V(m+1);
    std::vector<double> H((size_t)(m+1)*m, 0.0), w;
    if (std::getenv("ARNOLDI_POWER")) m = 0;      // pas d'Arnoldi après la puissance
    randv(V[0], 12345);
    for (int j = 0; j < m; ++j) {
        matvec(V[j], w, eps);
        for (long k = 0; k < N; ++k) if (!mask[k]) w[k] = 0.0;      // projection sur l'espace perturbé
        for (int pass = 0; pass < 2; ++pass)
            for (int i = 0; i <= j; ++i) {
                const double h = dot(V[i], w); H[(size_t)i*m + j] += h;
                for (long k = 0; k < N; ++k) w[k] -= h*V[i][k];
            }
        const double hn = std::sqrt(dot(w, w)); H[(size_t)(j+1)*m + j] = hn;
        V[j+1].resize(N); for (long k = 0; k < N; ++k) V[j+1][k] = w[k] / (hn > 0 ? hn : 1.0);
        std::printf("[ARNOLDI] itération %d/%d  ||r|| = %.3e\n", j+1, m, hn); std::fflush(stdout);
        if (!std::isfinite(hn)) { std::printf("[ARNOLDI] ERREUR : NaN\n"); std::exit(1); }
    }
    x0.restore();

    FILE* fp = std::fopen((dir + "/H.bin").c_str(), "wb"); std::fwrite(H.data(), sizeof(double), H.size(), fp); std::fclose(fp);
    fp = std::fopen((dir + "/V.bin").c_str(), "wb");
    for (int j = 0; j <= m; ++j) std::fwrite(V[j].data(), sizeof(double), N, fp);
    std::fclose(fp);
    fp = std::fopen((dir + "/meta.txt").c_str(), "w");
    std::fprintf(fp, "n0 %d\nK %d\nm %d\ni0 %d\ni1 %d\nj0 %d\nj1 %d\neps %.3e\nfields", n0, K, m, i0, i1, j0, j1, eps);
    for (auto& fl : FL) std::fprintf(fp, " %s", fl.name.c_str());
    std::fprintf(fp, "\nscales");
    for (double x : S) std::fprintf(fp, " %.6e", x);
    std::fprintf(fp, "\n"); std::fclose(fp);
    fp = std::fopen((dir + "/mask.bin").c_str(), "wb"); std::fwrite(mask.data(), 1, N, fp); std::fclose(fp);
    fp = std::fopen((dir + "/base.bin").c_str(), "wb");
    for (auto* a : {&phi, &ux, &uy, &rho}) for (int jj = 0; jj < nj; ++jj)
        std::fwrite(&(*a)[(j0+jj)*NX + i0], sizeof(double), ni, fp);
    std::fclose(fp);
    std::cout << "[ARNOLDI] terminé → " << dir << "\n";
    std::exit(0);
}

} // namespace arnoldi
