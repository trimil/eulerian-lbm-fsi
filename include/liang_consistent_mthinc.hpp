#pragma once
// =============================================================================
//  liang_consistent_mthinc.hpp — Pas de temps hydrodynamique (modèle unique)
//
//  LBM momentum-based de Liang 2018, version « link-consistent » (LC) avec le
//  transport MTHINC, ON-LATTICE (collision locale TRT + streaming push fusionné).
//  Description du modèle : docs/model.md.
//
//  Un pas (Δt = Δx = 1), état (g^n, φ^n, ρ^n, u^n, p^n) :
//    A. MTHINC(φ^n, u^n) sur une COPIE → φ^{n+1} candidat, ρ^{n+1} = ρ(φ^{n+1})
//    B. Collision TRT locale (équilibre de Liang, forcing Hermite-2 avec la
//       force totale F + Brinkman :
//       F_i = w_i[c·F/cs² + (c·u)(c·F)/cs⁴ − u·F/cs²])
//       + terme de lien Δ_i = s_i(u_ℓ)[ρ^{n+1}(x+c_i) − ρ^n(x)], qui remplace
//       exactement la source ∇ρ de Liang
//       Régularisation des modes cinétiques à densité variable avant Δ_i,
//       préservant pression, momentum et cisaillement (voir fonction ci-dessous).
//    C. stream (push, fusionné à B) + BC (cavité, canal de Poiseuille ; Zou-He avec ρ = ρ(φ))
//    D. φ ← candidat (mêmes flux)
//    E. Fermeture : ρ = ρ(φ), q = Σ c g + ½F^n, u = q/ρ, K = ½u²,
//                   p = cs²/(1−w0)[Σ_{i≠0} g + ρ s_0(u) + ½Σ_{i≠0}F_i]
//                     = 3/5 Σ_{i≠0} g − 2/5 ρu² + 2/5 u·F   (pas de ½u·∇ρ)
//    E'. Projection du mode pression (correction O(ε⁴), premier défaut de
//       divergence galiléen) : d_h = 9/5 u·∇p + 4/5 ρ u·∇K
//       − 4/5 u·∇·[ρν(∇u+∇uᵀ)], K = ½u², calculé partout sur (u*, p*), PUIS
//       g_i −= (w_i − δ_i0)/cs² d_h, p −= d_h (ρ, ρu, u inchangés).
//    force_term_guo_order 1 : forcing c·F/cs² seul, fermeture p sans 2/5 u·F ;
//       le travail de F ne s'annule plus dans l'équation de p (ΣS_{i≠0} = 0),
//       d'où d_h −= 4/5 u·F pour garder Dp/Dt + 3/5 ρ∇·u = 0.
//    F. Élastique (elastic_solver = 1) : B^{n+1} transporté par u^{n+1} (vitesse
//       fraîche, comme l'ancien chemin D2Q9), σ(φ^{n+1}, B^{n+1}),
//       F^{n+1} = ∇·σ utilisée à la collision suivante. φ, lui, reste
//       transporté par u^n (étape A, exigée par le terme de lien).
//
//  Obstacle (solid_method 0, Brinkman) : force −ρχu/η dans la collision et
//  fermeture semi-implicite u = (Σ c g + ½F)/(ρ(1 + ½χ/η)), χ = 1 dans le
//  cylindre. Avec η → 0, u → 0 dans le cylindre : φ et B y restent figés, ce
//  qui encastre le pied du drapeau.
// =============================================================================
#include <stdexcept>
#include <cstdio>
#include <cstdlib>
#include "profiler.hpp"
#include "lbm_core.hpp"
#include "boundary.hpp"
#include "elastic.hpp"
#include "thinc_mthinc_POLY.hpp"

namespace cmt {

struct Workspace {
    int nx = -1, ny = -1;
    std::vector<double> phi_next, rho_next;
    std::vector<double> K, txx, txy, tyy, uF, pn;   // projection du mode pression
    std::vector<double> nrho, ux_prev, uy_prev;     // N_ρ (galilean_corr 2), u^n
    bool have_tau = false;                   // τ, K, uF posés par un pas complet
    bool have_uprev = false;                 // u^n posée par un pas complet
    std::vector<char>   chi;                 // 1 = nœud pénalisé (Brinkman)
    void ensure() {
        if (nx == NX && ny == NY) return;
        nx = NX; ny = NY;
        phi_next.assign(NUM, 0.0);  rho_next.assign(NUM, 0.0);
        K.assign(NUM, 0.0);  txx.assign(NUM, 0.0);  txy.assign(NUM, 0.0);
        tyy.assign(NUM, 0.0);  uF.assign(NUM, 0.0);  pn.assign(NUM, 0.0);
        nrho.assign(NUM, 0.0);  ux_prev.assign(NUM, 0.0);  uy_prev.assign(NUM, 0.0);
        chi.assign(NUM, 0);
        for (int c = 0; c < NUM; ++c) chi[c] = is_inside_cylinder(c);
    }
};
inline Workspace ws;

inline int wrapi(int i) { return (i + NX) % NX; }
inline int wrapj(int j) { return (j + NY) % NY; }

} // namespace cmt

// ─────────────────────────────────────────────────────────────────────────────
//  A. MTHINC sur une copie : φ^{n+1} candidat et ρ^{n+1}, φ^n intact.
// ─────────────────────────────────────────────────────────────────────────────
inline void mthinc_predict(int step)
{
    auto& w = cmt::ws;  w.ensure();
    w.phi_next = phi;
    update_phi_thinc_poly(w.phi_next, ux, uy, NX, NY, 1.0, 1.0, step % 2);
    const double dr = rho_2 - rho_1;
    #pragma omp parallel for schedule(static)
    for (int c = 0; c < NUM; ++c) w.rho_next[c] = rho_1 + dr*w.phi_next[c];
}

// Project only kinetic non-equilibrium modes of the Liang moving populations.
// Pressure uses M=sum_{k>0} g_k, NOT sum_k g_k. A conventional Hermite
// regularization changes M and destabilizes this pressure closure.
// Keep M, momentum, Pi_xx-Pi_yy and Pi_xy. Relax the two odd ghost modes and
// the remaining isotropic mode in one step. For the pressure weights,
// T_eq/M_eq = sum(w_k |c_k|^2)/sum_{k>0}(w_k) = (2/3)/(5/9) = 6/5.
// This changes kinetic/bulk damping, not the shear relaxation tau_p.
// The force contribution is subtracted before projection and remains intact.
inline void liang_regularize_kinetic(double* post, const double* eq,
                                     const double* source, double sp, double sm)
{
    double h[NPOP] = {}, m = 0.0, trace = 0.0, qx = 0.0, qy = 0.0;
    for (int k = 1; k < NPOP; ++k) {
        const double forcing = (1.0-0.5*sp)*0.5*(source[k]+source[opp[k]])
                             + (1.0-0.5*sm)*0.5*(source[k]-source[opp[k]]);
        h[k] = post[k] - eq[k] - forcing;
        m += h[k]; trace += (cx[k]*cx[k]+cy[k]*cy[k])*h[k];
        qx += cx[k]*h[k]; qy += cy[k]*h[k];
    }
    const double dtrace = (6.0/5.0)*m - trace;
    for (int k = 1; k < NPOP; ++k) {
        const double odd = 3.0*weights[k]*(cx[k]*qx+cy[k]*qy)
                         - 0.5*(h[k]-h[opp[k]]);
        post[k] += odd + ((k <= 4) ? -0.25 : 0.25)*dtrace;
    }
}

// ─────────────────────────────────────────────────────────────────────────────
//  E'. Défaut galiléen du mode pression au nœud (i, j), sur les champs du pas
//  précédent NON corrigés (p*, K, τ, u, uF) :
//    d_h = 9/5 u·∇p + 4/5 ρ u·∇K − 4/5 u·∇·τ  (− 4/5 u·F en Guo ordre 1)
//          + N_ρ (galilean_corr 2, densité variable, cf. ci-dessous).
//  Dans une direction non périodique, d_h = 0 sur les deux couches de bord (τ valide sur
//  [1, N−2], d_h sur [2, N−3]).
// ─────────────────────────────────────────────────────────────────────────────
inline double liang_dh_at(int i, int j)
{
    const auto& w = cmt::ws;
    const int m2x = per_x() ? 0 : 2, m2y = per_y() ? 0 : 2;
    if (!galilean_corr || !w.have_tau
        || j < m2y || j >= NY - m2y || i < m2x || i >= NX - m2x) return 0.0;
    const int c = j*NX + i;
    double px, py, kx, ky, axx, axy, ayx, ayy, bx, byy;
    grad_iso_d2q9_periodic(pressure.data(), i, j, px, py);
    grad_iso_d2q9_periodic(w.K.data(),   i, j, kx, ky);
    grad_iso_d2q9_periodic(w.txx.data(), i, j, axx, axy);
    grad_iso_d2q9_periodic(w.txy.data(), i, j, ayx, ayy);
    grad_iso_d2q9_periodic(w.tyy.data(), i, j, bx, byy);
    const double dvx = axx + ayy, dvy = ayx + byy;  // ∇·τ
    const double u = ux[c], v = uy[c];
    double dh = 1.8*(u*px + v*py) + 0.8*rho[c]*(u*kx + v*ky) - 0.8*(u*dvx + v*dvy);
    if (force_term_guo_order == 1) dh -= 0.8*w.uF[c];   // travail de F non compensé
    if (galilean_corr == 2) dh += w.nrho[c];            // termes en ∇ρ
    return dh;
}

// Sorties : pressure (= p*) ↔ p* − d_h. Appeler avant ET après l'écriture.
inline void liang_output_pressure_swap(bool before)
{
    auto& w = cmt::ws;
    if (before) {
        #pragma omp parallel for schedule(static)
        for (int j = 0; j < NY; ++j)
        for (int i = 0; i < NX; ++i) w.pn[j*NX+i] = pressure[j*NX+i] - liang_dh_at(i, j);
    }
    pressure.swap(w.pn);
}

// ─────────────────────────────────────────────────────────────────────────────
//  Collision MRT (reg_kinetic 3) :
//    f* = f − M⁻¹S(m − m^eq) + M⁻¹(I − S/2)M𝒮,
//    m = (f0, M, jx, jy, Nxx, Nxy, e, gx, gy), M = Σ_{k≠0} f, e = Σ_{k≠0}(|c|² − 6/5)f,
//    g = (cx cy² − cs² cx, cy cx² − cs² cy), S = diag(s_ν, 0, 0, 0, s_ν, s_ν, 1, 1, 1).
//  s_M = s_j = 0 : la fermeture donne m − m^eq = −½M𝒮(F^n) pour M et j, la collision
//  force avec F^{n+1} ; avec s = 0 l'incrément de quantité de mouvement est
//  3/2 F^{n+1} − 1/2 F^n (Adams–Bashforth), sinon il dépend de s via −(s/2)(F^{n+1} − F^n).
//  f0 n'entre nulle part (équilibre, fermetures) : son taux est sans effet.
//  Mêmes taux s_M = s_ν, s_j = λ− : identique à reg_kinetic 2 + forçage MRT du mode e.
// ─────────────────────────────────────────────────────────────────────────────
namespace cmt {
struct MrtBasis { double M[NPOP][NPOP], Mi[NPOP][NPOP]; };
inline const MrtBasis& mrt_basis()
{
    static const MrtBasis B = [] {
        MrtBasis b{};
        for (int k = 0; k < NPOP; ++k) {
            const double x = cx[k], y = cy[k], nz = (k > 0) ? 1.0 : 0.0;
            const double row[NPOP] = { 1.0 - nz, nz, x, y, x*x - y*y, x*y,
                                       nz*(x*x + y*y - 1.2), x*y*y - cs2*x, y*x*x - cs2*y };
            for (int a = 0; a < NPOP; ++a) b.M[a][k] = row[a];
        }
        double A[NPOP][2*NPOP];                       // Gauss-Jordan, pivot partiel
        for (int a = 0; a < NPOP; ++a)
            for (int k = 0; k < 2*NPOP; ++k) A[a][k] = (k < NPOP) ? b.M[a][k] : (k - NPOP == a);
        for (int c = 0; c < NPOP; ++c) {
            int piv = c;
            for (int r = c + 1; r < NPOP; ++r) if (std::fabs(A[r][c]) > std::fabs(A[piv][c])) piv = r;
            for (int k = 0; k < 2*NPOP; ++k) std::swap(A[c][k], A[piv][k]);
            const double inv = 1.0 / A[c][c];
            for (int k = 0; k < 2*NPOP; ++k) A[c][k] *= inv;
            for (int r = 0; r < NPOP; ++r) {
                if (r == c || A[r][c] == 0.0) continue;
                const double fct = A[r][c];
                for (int k = 0; k < 2*NPOP; ++k) A[r][k] -= fct*A[c][k];
            }
        }
        for (int k = 0; k < NPOP; ++k)
            for (int a = 0; a < NPOP; ++a) b.Mi[k][a] = A[k][NPOP + a];
        return b;
    }();
    return B;
}
} // namespace cmt

// Forme matricielle (référence, utilisée par le test unitaire de mrt_collide).
inline void mrt_collide_matrix(double* post, const double* f, const double* eq, const double* src,
                               const double* s, const cmt::MrtBasis& B)
{
    double dm[NPOP];
    for (int a = 0; a < NPOP; ++a) {
        double m = 0.0, me = 0.0, ms = 0.0;
        for (int k = 0; k < NPOP; ++k) {
            m += B.M[a][k]*f[k];  me += B.M[a][k]*eq[k];  ms += B.M[a][k]*src[k];
        }
        dm[a] = -s[a]*(m - me) + (1.0 - 0.5*s[a])*ms;
    }
    for (int k = 0; k < NPOP; ++k) {
        double d = 0.0;
        for (int a = 0; a < NPOP; ++a) d += B.Mi[k][a]*dm[a];
        post[k] = f[k] + d;
    }
}

// Même opérateur que mrt_collide_matrix, S = diag(sp, 0, 0, 0, sp, sp, 1, s_g, s_g) (s_g = s_ghost),
// écrit avec les moments explicites (~10× moins d'opérations que 4 produits 9×9).
//   Δm_a = −s_a m_a(f − f^eq) + (1 − s_a/2) m_a(𝒮), puis f* = f + M⁻¹Δm, où
//   M⁻¹ s'écrit par groupes de symétrie (populations 1-4 axiales, 5-8 diagonales) :
//     A = Σ_axes = 0,8 M − e,       D = Σ_diag = e + 0,2 M,
//     a_x = f1 − f3 = (2j_x − 3g_x)/3,   d_x = f5 − f6 − f7 + f8 = (j_x + 3g_x)/3  (idem y),
//     f1,3 = A/4 + Nxx/4 ± a_x/2,   f2,4 = A/4 − Nxx/4 ± a_y/2,
//     f5..8 = D/4 ± Nxy/4 ± d_x/4 ± d_y/4.
inline void mrt_collide(double* post, const double* f, const double* eq, const double* src,
                        double sp)
{
    double h[NPOP];
    for (int k = 0; k < NPOP; ++k) h[k] = f[k] - eq[k];
    const double* S = src;
    const double lp = 1.0 - 0.5*sp;
    // Moments de h (non-équilibre) et de 𝒮 (source), base de mrt_basis().
    auto Nxx = [](const double* v) { return v[1] - v[2] + v[3] - v[4]; };
    auto Nxy = [](const double* v) { return v[5] - v[6] + v[7] - v[8]; };
    auto Msum = [](const double* v) { return v[1]+v[2]+v[3]+v[4]+v[5]+v[6]+v[7]+v[8]; };
    auto Ee  = [](const double* v) { return -0.2*(v[1]+v[2]+v[3]+v[4]) + 0.8*(v[5]+v[6]+v[7]+v[8]); };
    auto Jx  = [](const double* v) { return v[1] - v[3] + v[5] - v[6] - v[7] + v[8]; };
    auto Jy  = [](const double* v) { return v[2] - v[4] + v[5] + v[6] - v[7] - v[8]; };
    auto Gx  = [](const double* v) { return (v[3] - v[1])*(1.0/3.0) + (v[5] - v[6] - v[7] + v[8])*(2.0/3.0); };
    auto Gy  = [](const double* v) { return (v[4] - v[2])*(1.0/3.0) + (v[5] + v[6] - v[7] - v[8])*(2.0/3.0); };

    const double d0   = -sp*h[0] + lp*S[0];
    const double dM   = Msum(S);                      // s_M = 0
    const double djx  = Jx(S), djy = Jy(S);           // s_j = 0
    const double dNxx = -sp*Nxx(h) + lp*Nxx(S);
    const double dNxy = -sp*Nxy(h) + lp*Nxy(S);
    const double de   = -Ee(h) + 0.5*Ee(S);           // s = 1
    const double sg = s_ghost, lg = 1.0 - 0.5*s_ghost;      // s_g (clé s_ghost, défaut 1)
    const double dgx  = -sg*Gx(h) + lg*Gx(S);
    const double dgy  = -sg*Gy(h) + lg*Gy(S);

    const double A4  = 0.25*(0.8*dM - de), D4 = 0.25*(de + 0.2*dM);
    const double ax2 = (2.0*djx - 3.0*dgx)*(1.0/6.0), ay2 = (2.0*djy - 3.0*dgy)*(1.0/6.0);
    const double dx4 = (djx + 3.0*dgx)*(1.0/12.0),    dy4 = (djy + 3.0*dgy)*(1.0/12.0);
    const double nxx4 = 0.25*dNxx, nxy4 = 0.25*dNxy;

    post[0] = f[0] + d0;
    post[1] = f[1] + A4 + nxx4 + ax2;
    post[3] = f[3] + A4 + nxx4 - ax2;
    post[2] = f[2] + A4 - nxx4 + ay2;
    post[4] = f[4] + A4 - nxx4 - ay2;
    post[5] = f[5] + D4 + nxy4 + dx4 + dy4;
    post[6] = f[6] + D4 - nxy4 - dx4 + dy4;
    post[7] = f[7] + D4 + nxy4 - dx4 - dy4;
    post[8] = f[8] + D4 - nxy4 + dx4 - dy4;
}

// ─────────────────────────────────────────────────────────────────────────────
//  B. Collision TRT (s+ = lambda_p, s− = lambda_m) + terme de lien, streamé (push) dans f2,
//  puis f ↔ f2.
// ─────────────────────────────────────────────────────────────────────────────
// [DIAG] Bilan du mode en damier k=(π,0) de j_x (env DIAG_DAMIER="i0,i1,j0,j1").
//  La collision conserve j (s_j = 0) et d_h n'a pas de moment d'ordre 1 : sur la zone,
//  P = Σ(−1)^i Σ_q c_qx f_q ne change que par la force (Guo + Brinkman) et par le terme
//  de lien, puis le streaming l'inverse. En variable alternée P̂ = (−1)^n P :
//  P̂^{n+1} − P̂^n = (−1)^n (F + L) + fuites aux bords de la zone.
namespace cmt { struct DiagDamier {
    bool on = false, init = false; int i0, i1, j0, j1; long n = 0;
    double cumF = 0, cumL = 0; FILE* fp = nullptr;
    void setup() {
        init = true; const char* e = std::getenv("DIAG_DAMIER"); if (!e) return;
        if (std::sscanf(e, "%d,%d,%d,%d", &i0, &i1, &j0, &j1) != 4) return;
        on = true; fp = std::fopen((OUTPUT_DIR + "/damier_budget.dat").c_str(), "w");
        if (fp) std::fprintf(fp, "# zone i∈[%d,%d] j∈[%d,%d]\n# n  Phat  cumF  cumL  F_n  L_n\n", i0, i1, j0, j1);
    }
}; inline DiagDamier dd; }

// Diagnostic (ARNOLDI_FREEZE_LINK) : si non nuls, vitesses utilisées dans u_ℓ à la place de ux, uy.
inline const double* link_ux = nullptr;
inline const double* link_uy = nullptr;
inline void liang_consistent_collide()
{
    using namespace cmt;
    auto& w = ws;
    const double sp = lambda_p, sm = lambda_m;
    const double lp05 = 1.0 - 0.5*sp, lm05 = 1.0 - 0.5*sm;
    if (!dd.init) dd.setup();
    const bool dg = dd.on;
    double dP = 0.0, dF = 0.0, dL = 0.0;

    #pragma omp parallel for schedule(static) reduction(+:dP,dF,dL)
    for (int j = 0; j < NY; ++j)
    for (int i = 0; i < NX; ++i) {
        const int c = j*NX + i, base = c*NPOP;
        const bool inz = dg && i >= dd.i0 && i <= dd.i1 && j >= dd.j0 && j <= dd.j1;
        const double sg = (i & 1) ? -1.0 : 1.0;
        // Projection E' du pas précédent, faite ici (pas de passe dédiée) :
        // p = p* − d_h, g_i −= (w_i − δ_i0)/cs² d_h. p corrigée écrite dans pn
        // (les voisins lisent encore p* pour ∇p), échangée après la boucle.
        const double dh = liang_dh_at(i, j);
        const double r = rho[c], u = ux[c], v = uy[c], p = pressure[c] - dh;
        w.pn[c] = p;
        double fc[NPOP], post[NPOP];
        fc[0] = f[base] - (weights[0] - 1.0)/cs2 * dh;
        for (int k = 1; k < NPOP; ++k) fc[k] = f[base+k] - weights[k]/cs2 * dh;

        // Force totale physique (+ Brinkman) : les termes en ∇ρ sont portés
        // par Δ_i. Forcing Hermite-2 : partie impaire c·F/cs², partie paire
        // (c·u)(c·F)/cs⁴ − u·F/cs² ; la moyenne/différence sur (k, k̄) les
        // sépare et leur applique s+ / s−.
        // force_term_guo_order 1 : partie impaire seule (ΣS_{i≠0} = 0).
        double Fxl = Fx[c], Fyl = Fy[c];
        if (w.chi[c]) { Fxl -= r*u/eta;  Fyl -= r*v/eta; }
        const double uF = u*Fxl + v*Fyl;
        const double g2 = (force_term_guo_order == 2) ? 1.0 : 0.0;
        double feqk[NPOP], S[NPOP];
        for (int k = 0; k < NPOP; ++k) {
            feqk[k] = feq_liang(k, p, r, u, v);
            const double cF = cx[k]*Fxl + cy[k]*Fyl, cu = cx[k]*u + cy[k]*v;
            S[k]    = weights[k] * (cF/cs2 + g2*(cu*cF/(cs2*cs2) - uF/cs2));
        }

        if (reg_kinetic == 3) mrt_collide(post, fc, feqk, S, sp);
        else {
        post[0] = fc[0] - sp*(fc[0] - feqk[0]) + lp05*S[0];
        for (int k = 1; k < NPOP; ++k) {
            const int kb = opp[k];
            if (k > kb) continue;
            const double fi = fc[k], fib = fc[kb];
            double fp = 0.5*(fi+fib), fm = 0.5*(fi-fib);
            const double fep = 0.5*(feqk[k]+feqk[kb]), fem = 0.5*(feqk[k]-feqk[kb]);
            fp += -sp*(fp - fep) + lp05*0.5*(S[k]+S[kb]);
            fm += -sm*(fm - fem) + lm05*0.5*(S[k]-S[kb]);
            post[k] = fp + fm;  post[kb] = fp - fm;
        }

        // Variable-density LC excites kinetic modes at a sharp interface.
        // Apply before the link term: projecting Delta itself would destroy
        // exact uniform-velocity transport. Keep the constant-density TRT path.
        if (reg_kinetic == 2 || (rho_1 != rho_2 && reg_kinetic))
            liang_regularize_kinetic(post, feqk, S, sp, sm);
        }

        double jpre = 0.0, jcol = 0.0;
        if (inz) for (int k = 0; k < NPOP; ++k) { jpre += cx[k]*fc[k]; jcol += cx[k]*post[k]; }
        // Δ_i = s_i(u_ℓ) [ρ^{n+1}(x+c_i) − ρ^n(x)],
        //   u_ℓ = [(ρu)(x) + (ρu)(x+c_i)] / [ρ(x) + ρ(x+c_i)]   (§6.4-6.5)
        // Taylor : Δ_i = s_i D_iρ + … dont les moments dominants sont ceux de
        // Liang (u·∇ρ, u(∂_tρ+u·∇ρ), cs²(u∇ρ+∇ρu+u·∇ρ I)) ; ici exact sur le
        // réseau : la population qui arrive porte la densité que MTHINC a
        // réellement placée à sa destination.
        // Voisins périodiques sans modulo (lignes/colonnes x−1, x, x+1).
        // Δ_i = 0 exactement si ρ^{n+1}(x+c_i) = ρ^n(x) : densité uniforme
        // (rho_1 = rho_2) ou hors de la bande d'interface → on saute.
        if (rho_1 != rho_2 && link_term == 0) {
            // Ablation : Taylor d'ordre 2 de la différence sur le lien,
            //   ρ^{n+1}(x+c_i) − ρ^n(x) ≈ ρ^{n+1}(x) − ρ^n(x) + c_i·∇ρ^{n+1} + ½ c_i c_i : ∇∇ρ^{n+1},
            // vitesse locale : forme continue cohérente au second ordre (∇ρ en E4,
            // hessienne centrée). L'ordre 1 seul n'est cohérent qu'au premier ordre.
            double gx, gy;
            const double* rn = w.rho_next.data();
            grad_iso_d2q9_periodic(rn, i, j, gx, gy);
            const int ip = (i+1 == NX) ? 0 : i+1, im = (i == 0) ? NX-1 : i-1;
            const int jp = ((j+1 == NY) ? 0 : j+1)*NX, jm = ((j == 0) ? NY-1 : j-1)*NX, j0 = j*NX;
            const double hxx = rn[j0+ip] - 2.0*rn[c] + rn[j0+im];
            const double hyy = rn[jp+i] - 2.0*rn[c] + rn[jm+i];
            const double hxy = 0.25*(rn[jp+ip] - rn[jm+ip] - rn[jp+im] + rn[jm+im]);
            const double dt_rho = rn[c] - r;
            for (int k = 0; k < NPOP; ++k) {
                const double drho = dt_rho + cx[k]*gx + cy[k]*gy
                                  + 0.5*(cx[k]*cx[k]*hxx + 2.0*cx[k]*cy[k]*hxy + cy[k]*cy[k]*hyy);
                if (drho == 0.0) continue;
                const double cu = cx[k]*u + cy[k]*v;
                post[k] += weights[k]*(3.0*cu + 4.5*cu*cu - 1.5*(u*u + v*v))*drho;
            }
        } else if (rho_1 != rho_2) {
            const int col[3] = { (i == 0) ? NX-1 : i-1, i, (i+1 == NX) ? 0 : i+1 };
            const int row[3] = { ((j == 0) ? NY-1 : j-1)*NX, j*NX, ((j+1 == NY) ? 0 : j+1)*NX };
            const double* Ux = link_ux ? link_ux : ux.data();
            const double* Uy = link_uy ? link_uy : uy.data();
            for (int k = 0; k < NPOP; ++k) {
                const int d = row[cy[k]+1] + col[cx[k]+1];
                if (w.rho_next[d] == r) continue;
                const double rd = rho[d];
                double ul, vl;
                if (link_vel == 1 && cx[k] != 0 && cy[k] != 0) {
                    // Diagonale : moyenne pondérée par la masse sur la maille 2×2 {A, A+e_x, A+e_y, D},
                    // même point milieu que le lien ; nulle pour les damiers (π,0), (0,π), (π,π) de ρu.
                    const int ex = row[1] + col[cx[k]+1], ey = row[cy[k]+1] + col[1];
                    const double re = rho[ex], rf = rho[ey], inv = 1.0/(r + rd + re + rf);
                    ul = (r*Ux[c] + rd*Ux[d] + re*Ux[ex] + rf*Ux[ey])*inv;
                    vl = (r*Uy[c] + rd*Uy[d] + re*Uy[ex] + rf*Uy[ey])*inv;
                } else {
                    const double inv = 1.0/(r + rd);
                    ul = (r*Ux[c] + rd*Ux[d])*inv;  vl = (r*Uy[c] + rd*Uy[d])*inv;
                }
                const double cu = cx[k]*ul + cy[k]*vl;
                const double s  = weights[k]*(3.0*cu + 4.5*cu*cu - 1.5*(ul*ul + vl*vl));
                post[k] += s*(w.rho_next[d] - r);
            }
        }
        if (inz) {
            double jfin = 0.0; for (int k = 0; k < NPOP; ++k) jfin += cx[k]*post[k];
            dP += sg*jpre;  dF += sg*(jcol - jpre);  dL += sg*(jfin - jcol);
        }
        stream_push(i, j, post);                    // C, fusionné
    }
    if (dg) {
        const double par = (dd.n & 1) ? -1.0 : 1.0;
        dd.cumF += par*dF;  dd.cumL += par*dL;
        if (dd.fp && dd.n % 10 == 0)
            std::fprintf(dd.fp, "%ld %.10e %.10e %.10e %.6e %.6e\n", dd.n, par*dP, dd.cumF, dd.cumL, par*dF, par*dL);
        if (dd.fp && dd.n % 5000 == 0) std::fflush(dd.fp);
        ++dd.n;
    }
    pressure.swap(w.pn);                            // p^n corrigée
    f.swap(f2);                                     // f = populations streamées
}


// ─────────────────────────────────────────────────────────────────────────────
//  C'. Correctif « divergence centrée » du terme de lien (link_div = 1).
//  Streaming + lien livrent en y, depuis A = y − c_q, la part ψ_q d'une vitesse
//  ũ_q = [2ρ_A u_A + (ρ_y − ρ_A) u_y]/(ρ_A + ρ_y) : la divergence vue par l'équation
//  de pression (moment M) pondère chaque voisin par 2ρ_A/(ρ_A+ρ_y), ce qui n'est plus
//  l'adjoint du gradient de pression → énergie acoustique non conservée au saut de
//  densité. On remet le moment M à la valeur qu'aurait donnée u_ℓ = u_A :
//    s(y) = Σ_q [ψ_q(u_A) − ψ_q(u_ℓ,q)] (ρ^{n+1}(y) − ρ^n(A)),  f_q(y) += (3/5) a_q s(y).
//  a_q = (w_q − δ_q0)/cs² : moment d'ordre 1 nul (ρu, u inchangés), Σ_{q≠0} a_q = 5/3.
//  s = 0 en translation uniforme (u_ℓ = u_A) et à densité uniforme ; premier ordre
//  lisse = moment impair des poids, nul. La partie impaire (contrainte K) est intacte.
//  À appeler après streaming + BC, avant la fermeture (u, ρ^n encore au temps n).
// ─────────────────────────────────────────────────────────────────────────────
inline void liang_link_div_fix()
{
    if (!link_div || rho_1 == rho_2) return;
    const auto& w = cmt::ws;
    const double* rn = w.rho_next.data();
    #pragma omp parallel for schedule(static)
    for (int j = 0; j < NY; ++j)
    for (int i = 0; i < NX; ++i) {
        const int y = j*NX + i;
        const int col[3] = { (i == 0) ? NX-1 : i-1, i, (i+1 == NX) ? 0 : i+1 };
        const int row[3] = { ((j == 0) ? NY-1 : j-1)*NX, j*NX, ((j+1 == NY) ? 0 : j+1)*NX };
        const double ry = rho[y], uy_ = ux[y], vy_ = uy[y];
        double s = 0.0;
        for (int k = 1; k < NPOP; ++k) {
            const int A = row[1 - cy[k]] + col[1 - cx[k]];            // A = y − c_k
            const double dr = rn[y] - rho[A];
            if (dr == 0.0) continue;
            const double ra = rho[A], inv = 1.0/(ra + ry);
            const double dux = ux[A] - (ra*ux[A] + ry*uy_)*inv;          // u_A − u_ℓ
            const double duy = uy[A] - (ra*uy[A] + ry*vy_)*inv;
            s += 3.0*weights[k]*(cx[k]*dux + cy[k]*duy) * dr;
        }
        double* fy = &f[(long)y*NPOP];
        if (link_div == 3) {           // partie PAIRE de d_q = [ψ_q(u_A) − ψ_q(u_ℓ)](ρ^{n+1}_y − ρ^n_A)
            double d[NPOP] = {};
            for (int k = 1; k < NPOP; ++k) {
                const int A = row[1 - cy[k]] + col[1 - cx[k]];
                const double dr = rn[y] - rho[A]; if (dr == 0.0) continue;
                const double ra = rho[A], inv = 1.0/(ra + ry);
                const double dux = ux[A] - (ra*ux[A] + ry*uy_)*inv, duy = uy[A] - (ra*uy[A] + ry*vy_)*inv;
                d[k] = 3.0*weights[k]*(cx[k]*dux + cy[k]*duy) * dr;
            }
            for (int k = 1; k < NPOP; ++k) fy[k] += 0.5*(d[k] + d[opp[k]]);
            continue;
        }
        if (link_div == 2) {           // [TEST] remplace u_ℓ par u_A dans ψ, population par population
            for (int k = 1; k < NPOP; ++k) {
                const int A = row[1 - cy[k]] + col[1 - cx[k]];
                const double dr = rn[y] - rho[A]; if (dr == 0.0) continue;
                const double ra = rho[A], inv = 1.0/(ra + ry);
                const double dux = ux[A] - (ra*ux[A] + ry*uy_)*inv, duy = uy[A] - (ra*uy[A] + ry*vy_)*inv;
                fy[k] += 3.0*weights[k]*(cx[k]*dux + cy[k]*duy) * dr;
            }
            continue;
        }
        if (s == 0.0) continue;
        fy[0] += 0.6 * 3.0*(weights[0] - 1.0) * s;
        for (int k = 1; k < NPOP; ++k) fy[k] += 0.6 * 3.0*weights[k] * s;
    }
}

// ─────────────────────────────────────────────────────────────────────────────
//  E. Fermeture après streaming et φ ← φ^{n+1}.
// ─────────────────────────────────────────────────────────────────────────────
inline void liang_consistent_pressure()
{
    const double dr  = rho_2 - rho_1;
    const double k_p = cs2 / (1.0 - weights[0]);
    const double w0  = weights[0];
    #pragma omp parallel for schedule(static)
    for (int j = 0; j < NY; ++j)
    for (int i = 0; i < NX; ++i) {
        const int c = j*NX + i;
        double sx = 0.0, sy = 0.0, m1 = 0.0;
        for (int k = 1; k < NPOP; ++k) {
            const double fk = f[c*NPOP+k];
            sx += fk*cx[k];  sy += fk*cy[k];  m1 += fk;
        }
        double qx = sx + 0.5*Fx[c], qy = sy + 0.5*Fy[c];
        if (cmt::ws.chi[c]) {                       // Brinkman semi-implicite
            const double s = 1.0/(1.0 + 0.5/eta);  qx *= s;  qy *= s;
        }
        qx_prev[c] = qx_lbm[c];  qy_prev[c] = qy_lbm[c];
        qx_lbm[c]  = qx;         qy_lbm[c]  = qy;
        rho_prev[c] = rho[c];                       // ρ^n
        const double r = rho_1 + dr*phi[c];         // ρ^{n+1} = ρ(φ^{n+1})
        rho[c] = r;
        const double u = qx/r, v = qy/r;
        ux[c] = u;  uy[c] = v;
        cmt::ws.K[c] = 0.5*(u*u + v*v);             // pour la projection E'
        // ½Σ_{i≠0}F_i = ½(w0/cs²) u·F, avec F la force totale appliquée au
        // demi-pas : F^n + Brinkman −ρu/η au u semi-implicite (celui qui
        // ferme q ci-dessus ; la pénalisation n'est comptée qu'une fois).
        // Nul en Guo ordre 1 (pas de partie paire dans S).
        double Ftx = Fx[c], Fty = Fy[c];
        if (cmt::ws.chi[c]) { Ftx -= r*u/eta;  Fty -= r*v/eta; }
        const double kF = (force_term_guo_order == 2) ? 0.5*(w0/cs2) : 0.0;
        pressure[c] = k_p * (m1 - r*w0*(u*u + v*v)*(0.5/cs2)
                             + kF*(u*Ftx + v*Fty));
    }
}

// ─────────────────────────────────────────────────────────────────────────────
//  E'. Préparation de la projection du mode pression sur (u*, p*) : K = ½u²
//  est posé par la fermeture ; ici τ = ρν(∇u+∇uᵀ) et uF = u·F_tot (F^n,
//  avant que l'élastique ne calcule F^{n+1}). d_h est évalué et appliqué
//  dans la collision suivante (liang_dh_at) : p −= d_h,
//  g_i −= (w_i − δ_i0)/cs² d_h. Σδg = 0, Σcδg = 0 : ρ, ρu, u inchangés.
//  Entre-temps pressure = p* : les sorties passent par
//  liang_output_pressure_swap ; div u LBM de conservation.dat lit g non
//  corrigé (mode isotrope).
//
//  galilean_corr 2 : à densité variable, l'ordre h⁴ du moment scalaire mobile
//  (même calcul que N_p, ρ lisse, vitesse de lien pondérée en masse) donne
//    Dp/Dt + 3/5 ρ∇·u = N_p + N_ρ,
//    N_ρ = −3/10 ∂ₜu·∇ρ + 3/20 cs² ∇²u·∇ρ + 3/10 (cs²/ρ) ∇ρ·D(u)·∇ρ,
//  nul en translation uniforme et à ρ uniforme ; ∂ₜu = u^{n+1} − u^n.
//  Dans la bande d'interface (∇ρ = O(1/Δx)), les deux derniers termes
//  donnent une dilatation d'ordre 1 en Δx s'ils ne sont pas retirés.
// ─────────────────────────────────────────────────────────────────────────────
inline void liang_galilean_pressure_projection()
{
    auto& w = cmt::ws;
    const int m1x = per_x() ? 0 : 1, m1y = per_y() ? 0 : 1;
    const double nu = nu_fluid;
    const double* __restrict__ pu = ux.data();
    const double* __restrict__ pv = uy.data();
    const bool do_nrho = (galilean_corr == 2) && (rho_1 != rho_2) && w.have_uprev;

    #pragma omp parallel for schedule(static)
    for (int j = m1y; j < NY - m1y; ++j)
    for (int i = m1x; i < NX - m1x; ++i) {
        const int c = j*NX + i;
        double uxx, uxy, vxx, vxy;                  // ∂x u, ∂y u, ∂x v, ∂y v
        grad_iso_d2q9_periodic(pu, i, j, uxx, uxy);
        grad_iso_d2q9_periodic(pv, i, j, vxx, vxy);
        const double rn = rho[c]*nu;
        w.txx[c] = 2.0*rn*uxx;  w.tyy[c] = 2.0*rn*vxy;  w.txy[c] = rn*(uxy + vxx);
        if (force_term_guo_order == 1) {            // travail de F (Brinkman inclus)
            double Ftx = Fx[c], Fty = Fy[c];
            if (w.chi[c]) { Ftx -= rho[c]*pu[c]/eta;  Fty -= rho[c]*pv[c]/eta; }
            w.uF[c] = pu[c]*Ftx + pv[c]*Fty;
        }
        if (!do_nrho) continue;
        double rx, ry;
        grad_iso_d2q9_periodic(rho.data(), i, j, rx, ry);
        if (rx == 0.0 && ry == 0.0) { w.nrho[c] = 0.0; continue; }
        // Laplacien isotrope D2Q9 : [4(E+W+N+S) + (NE+NW+SE+SW) − 20 a]/6
        const int ip = (i+1 == NX) ? 0 : i+1, im = (i == 0) ? NX-1 : i-1;
        const int jp = (j+1 == NY) ? 0 : j+1, jm = (j == 0) ? NY-1 : j-1;
        auto lap = [&](const double* a) {
            return (4.0*(a[j*NX+ip] + a[j*NX+im] + a[jp*NX+i] + a[jm*NX+i])
                    + a[jp*NX+ip] + a[jp*NX+im] + a[jm*NX+ip] + a[jm*NX+im]
                    - 20.0*a[c]) * (1.0/6.0);
        };
        const double at = (pu[c] - w.ux_prev[c])*rx + (pv[c] - w.uy_prev[c])*ry;
        const double lr = lap(pu)*rx + lap(pv)*ry;
        const double dd = rx*uxx*rx + rx*(uxy + vxx)*ry + ry*vxy*ry;   // ∇ρ·D·∇ρ
        w.nrho[c] = -0.3*at + 0.15*cs2*lr + 0.3*cs2*dd/rho[c];
    }
    w.have_tau = true;
    if (galilean_corr == 2) { w.ux_prev = ux;  w.uy_prev = uy;  w.have_uprev = true; }
}

// ─────────────────────────────────────────────────────────────────────────────
//  Pas complet. Le terme de lien n'utilise que ρ^{n+1}
//  aux cellules : il reste cohérent quelle que soit la mise à jour de φ.
//    phi_corr 0 : forme flux, Δφ = −div_f F_φ → masse conservée exactement.
//    phi_corr 3 : + dilatation BE/FE (supprime les moucheries du cœur de phase)
//                 → masse conservée à O(div u) près seulement.
// ─────────────────────────────────────────────────────────────────────────────
// Diagnostic (arnoldi.hpp, ARNOLDI_FREEZE_PHI) : appelé juste après l'étape A, peut
// enregistrer ou imposer φ^{n+1} (et ρ^{n+1}). nullptr en production.
inline void (*mthinc_hook)(int step) = nullptr;
// Idem après le calcul de la force élastique F = ∇·σ (ARNOLDI_FREEZE_F).
inline void (*force_hook)(int step) = nullptr;

inline void liang_consistent_advance(int step, Profiler* prof = nullptr)
{
    if ((phi_corr != 0 && phi_corr != 3) || (el_box_enabled && per_x()))
        throw std::runtime_error("modèle Liang-LC : phi_corr 0 ou 3, pas de boîte active en périodique");
    // Chronométrage par étape (omp_get_wtime : ~20 ns, négligeable devant un pas).
    double tk = prof ? omp_get_wtime() : 0.0;
    auto lap = [&](double Profiler::* slot) {
        if (!prof) return;
        const double t1 = omp_get_wtime();  prof->*slot += t1 - tk;  tk = t1;
    };
    elastic::refresh_active_box();                          // boîte φ/B/σ/F (ou grille entière)
    lap(&Profiler::s_box);
    mthinc_predict(step);                                   // A
    if (mthinc_hook) mthinc_hook(step);
    lap(&Profiler::s_mthinc);
    liang_consistent_collide();                             // B
    lap(&Profiler::s_coll);
    apply_bc(step, cmt::ws.rho_next.data());                //   (no-op si périodique)
    lap(&Profiler::s_bc);
    liang_link_div_fix();                                   // C' (link_div 1)
    phi.swap(cmt::ws.phi_next);                             // D (mêmes flux)
    liang_consistent_pressure();                            // E (½F^n, u*, p*)
    lap(&Profiler::s_close);
    liang_galilean_pressure_projection();                   // E' (p, g ; u inchangée)
    lap(&Profiler::s_proj);
    if (elastic_solver) {                                   // F (ux, uy = u^{n+1})
        elastic::update_B();
        lap(&Profiler::s_B);
        elastic::update_sigma();
        lap(&Profiler::s_sigma);
        elastic::calculate_force();
        if (force_hook) force_hook(step);
        lap(&Profiler::s_force);
    }
}
