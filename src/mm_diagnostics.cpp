// =============================================================================
//  mm_diagnostics.cpp — Cohérence masse (MTHINC) / momentum (LBM Liang)
//  Voir include/mm_diagnostics.hpp pour les définitions et formats.
// =============================================================================
#include "mm_diagnostics.hpp"
#include "globals.hpp"
#include "thinc_mthinc_POLY.hpp"   // mthinc_store_flux, mthinc_Fphi_*, mthinc_Q_*

#include <cmath>
#include <cstdio>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>
#include <sys/stat.h>

namespace {

// Seuils de région sur φ (profil THINC-POLY à support compact : φ ∈ {0,1}
// exactement hors de la bande d'interface).
constexpr double PHI_GAS = 0.01;
constexpr double PHI_LIQ = 0.99;
enum { GAS = 0, IFACE = 1, LIQ = 2, ALL = 3, NREG = 4 };

FILE*  fp_norms = nullptr;
double M0 = 0.0, P0x = 0.0, P0y = 0.0;
double xc0 = 0.0, yc0 = 0.0;

// Ordre des cartes écrites dans frame_%04d.npy
const char* const FIELD_NAMES[] = {
    "phi", "rho_vof", "ux", "uy", "qx_lbm", "qy_lbm", "pressure",
    "Emm_x", "Emm_y", "Emm_norm", "Rmm_x", "Rmm_y", "Rmm_norm",
    "div_u", "du_norm", "grad_rho_x", "grad_rho_y",
    "Frho_x", "Frho_y", "rho_budget_res", "Bxx", "Bxy", "Byy"
};
constexpr int NFIELDS = sizeof(FIELD_NAMES) / sizeof(FIELD_NAMES[0]);
std::vector<float> map_buf;

// Moyenne circulaire pondérée par φ (domaine périodique de période L).
double circular_mean(double sc, double ss, int L)
{
    double th = std::atan2(ss, sc);
    if (th < 0.0) th += 2.0*M_PI;
    return th * L / (2.0*M_PI);
}
double wrap_signed(double d, int L)   // → [−L/2, L/2)
{
    d = std::fmod(d + 0.5*L, static_cast<double>(L));
    if (d < 0.0) d += L;
    return d - 0.5*L;
}

void phi_centroid(double& xc, double& yc)
{
    double cxs = 0.0, cxn = 0.0, cys = 0.0, cyn = 0.0;
    const double kx = 2.0*M_PI / NX, ky = 2.0*M_PI / NY;
    #pragma omp parallel for schedule(static) reduction(+:cxs,cxn,cys,cyn)
    for (int j = 0; j < NY; ++j)
    for (int i = 0; i < NX; ++i) {
        const double p = phi[j*NX + i];
        cxs += p*std::cos(kx*i);  cxn += p*std::sin(kx*i);
        cys += p*std::cos(ky*j);  cyn += p*std::sin(ky*j);
    }
    xc = circular_mean(cxs, cxn, NX);
    yc = circular_mean(cys, cyn, NY);
}

// .npy v1.0 (float32 little-endian, C-order)
void write_npy(const std::string& path, const float* data, int n0, int n1, int n2)
{
    FILE* fp = std::fopen(path.c_str(), "wb");
    if (!fp) { std::fprintf(stderr, "[mm] impossible d'écrire %s\n", path.c_str()); return; }
    char dict[128];
    std::snprintf(dict, sizeof(dict),
        "{'descr': '<f4', 'fortran_order': False, 'shape': (%d, %d, %d), }", n0, n1, n2);
    std::string hdr(dict);
    const std::size_t pre = 10;                              // magic + version + len
    std::size_t total = pre + hdr.size() + 1;                // + '\n'
    hdr.append((64 - total % 64) % 64, ' ');
    hdr.push_back('\n');
    const unsigned char magic[8] = {0x93,'N','U','M','P','Y',1,0};
    const uint16_t hlen = static_cast<uint16_t>(hdr.size());
    std::fwrite(magic, 1, 8, fp);
    std::fwrite(&hlen, 2, 1, fp);
    std::fwrite(hdr.data(), 1, hdr.size(), fp);
    std::fwrite(data, sizeof(float), static_cast<std::size_t>(n0)*n1*n2, fp);
    std::fclose(fp);
}

} // namespace

// ─────────────────────────────────────────────────────────────────────────────
void mm_diag_init()
{
    const std::string dir = OUTPUT_DIR + "/mm";
    mkdir(dir.c_str(), 0777);

    // Flux de faces MTHINC : on stocke ceux réellement employés (pas de recalcul).
    mthinc_Fphi_x.assign((NX+1)*NY, 0.0);  mthinc_Q_x.assign((NX+1)*NY, 0.0);
    mthinc_Fphi_y.assign(NX*(NY+1), 0.0);  mthinc_Q_y.assign(NX*(NY+1), 0.0);
    mthinc_store_flux = true;

    M0 = 0.0; P0x = 0.0; P0y = 0.0;
    #pragma omp parallel for schedule(static) reduction(+:M0,P0x,P0y)
    for (int c = 0; c < NUM; ++c) { M0 += rho[c]; P0x += qx_lbm[c]; P0y += qy_lbm[c]; }
    phi_centroid(xc0, yc0);

    if (FILE* fm = std::fopen((dir + "/meta.txt").c_str(), "w")) {
        std::fprintf(fm,
            "NX %d\nNY %d\nrho_1 %.17g\nrho_2 %.17g\nU0x %.17g\nU0y %.17g\n"
            "tau_p %.17g\ntau_m %.17g\nlambda_magic %.17g\nbeta %.17g\n"
            "phi_corr %d\nmthinc_quad %d\ndt_phys %.17g\n"
            "xc0 %.17g\nyc0 %.17g\nM0 %.17g\nP0x %.17g\nP0y %.17g\n"
            "phi_gas %.17g\nphi_liq %.17g\nniters %d\n",
            NX, NY, rho_1, rho_2, U0x, U0y, tau_p, tau_m, LAMBDA_MAGIC,
            beta_mthinc, phi_corr, mthinc_quad, dt,
            xc0, yc0, M0, P0x, P0y, PHI_GAS, PHI_LIQ, N);
        std::fprintf(fm, "kinetic_regularization %d\n", rho_1 != rho_2);
        // Géométrie physique (lue par tools/lbmfsi.py) : x_i = x_min + i·dx.
        std::fprintf(fm, "dx_phys %.17g\nx_min %.17g\ny_min %.17g\n", dx, x_min, y_min);
        std::fclose(fm);
    }
    if (FILE* ff = std::fopen((dir + "/fields.txt").c_str(), "w")) {
        for (int k = 0; k < NFIELDS; ++k) std::fprintf(ff, "%s\n", FIELD_NAMES[k]);
        std::fclose(ff);
    }

    fp_norms = std::fopen((OUTPUT_DIR + "/mm_norms.dat").c_str(), "w");
    if (!fp_norms) { std::fprintf(stderr, "[mm] impossible d'ouvrir mm_norms.dat\n"); return; }
    std::fprintf(fp_norms,
        "# fr step t_lu t_phys M dM_rel Px Py dPx_rel dPy_rel phi_sum"
        " Emm_L1 Emm_L2 Emm_Linf Emm_L1n Emm_L2n Emm_Linfn"
        " Rmm_L1 Rmm_L2 Rmm_Linf Rmm_Linfn"
        " du_L2 du_Linf divu_L2 divu_Linf");
    for (const char* rg : {"gas", "int", "liq"})
        std::fprintf(fp_norms,
            " n_%s Emm_L1_%s Emm_L2_%s Emm_Linf_%s Rmm_L2_%s Rmm_Linf_%s du_L2_%s du_Linf_%s",
            rg, rg, rg, rg, rg, rg, rg, rg);
    std::fprintf(fp_norms,
        " xc yc xc_exact yc_exact xc_err yc_err rho_budget_L2 rho_budget_Linf\n");
    std::fflush(fp_norms);

    map_buf.assign(static_cast<std::size_t>(NFIELDS) * NUM, 0.0f);
    std::printf("[mm] Diagnostics masse–momentum actifs → %s/mm_norms.dat, %s/\n",
                OUTPUT_DIR.c_str(), dir.c_str());
}

// ─────────────────────────────────────────────────────────────────────────────
void mm_diag_output(int fr, int counter, int total_outputs)
{
    if (!fp_norms) return;
    const bool last      = (fr == total_outputs - 1);
    const bool write_map = (fr == 0) || last
                        || (mm_map_every > 0 && fr % mm_map_every == 0);

    // ∇ρ (isotrope D2Q9) : calculé ici, aux sorties seulement.
    #pragma omp parallel for schedule(static)
    for (int j = 0; j < NY; ++j)
    for (int i = 0; i < NX; ++i)
        grad_iso_d2q9_periodic(rho.data(), i, j, grad_rho_x[j*NX+i], grad_rho_y[j*NX+i]);

    const double dr   = rho_2 - rho_1;
    const double* __restrict__ pux = ux.data();
    const double* __restrict__ puy = uy.data();
    const bool has_flux = mthinc_store_flux;

    // Accumulateurs par région (GAS, IFACE, LIQ, ALL)
    double cnt[NREG] = {}, sE[NREG] = {}, sE2[NREG] = {}, sR[NREG] = {}, sR2[NREG] = {};
    double sD2[NREG] = {}, mE[NREG] = {}, mR[NREG] = {}, mD[NREG] = {};
    double M = 0.0, Px = 0.0, Py = 0.0, phisum = 0.0;
    double sDiv2 = 0.0, mDiv = 0.0, sB2 = 0.0, mB = 0.0;
    int    n_bad = 0;                      // cellules non finies (std::max ignore NaN)

    float* mb = map_buf.data();
    const std::size_t S = static_cast<std::size_t>(NUM);

    #pragma omp parallel for schedule(static) \
        reduction(+:cnt[:NREG],sE[:NREG],sE2[:NREG],sR[:NREG],sR2[:NREG],sD2[:NREG]) \
        reduction(max:mE[:NREG],mR[:NREG],mD[:NREG]) \
        reduction(+:M,Px,Py,phisum,sDiv2,sB2,n_bad) reduction(max:mDiv,mB)
    for (int j = 0; j < NY; ++j)
    for (int i = 0; i < NX; ++i) {
        const int c = j*NX + i;
        const double p = phi[c], r = rho[c], qx = qx_lbm[c], qy = qy_lbm[c];

        const double Ex = qx - r*U0x,            Ey = qy - r*U0y;
        const double Rx = (qx - qx_prev[c]) - U0x*(r - rho_prev[c]);
        const double Ry = (qy - qy_prev[c]) - U0y*(r - rho_prev[c]);
        const double dux = pux[c] - U0x,         duy = puy[c] - U0y;
        const double En = std::sqrt(Ex*Ex + Ey*Ey);
        const double Rn = std::sqrt(Rx*Rx + Ry*Ry);
        const double Dn = std::sqrt(dux*dux + duy*duy);

        double gxx, gxy, gyx, gyy;
        grad_iso_d2q9_periodic(pux, i, j, gxx, gxy);
        grad_iso_d2q9_periodic(puy, i, j, gyx, gyy);
        const double divu = gxx + gyy;

        // Bilan de masse MTHINC : Δρ + Σ_faces F_ρ (flux sortants positifs)
        double Frx = 0.0, Fry = 0.0, bres = 0.0;
        if (has_flux) {
            const int fxL = j*(NX+1) + i, fyB = j*NX + i;
            Frx = rho_1*mthinc_Q_x[fxL] + dr*mthinc_Fphi_x[fxL];
            Fry = rho_1*mthinc_Q_y[fyB] + dr*mthinc_Fphi_y[fyB];
            const double FrxR = rho_1*mthinc_Q_x[fxL+1]  + dr*mthinc_Fphi_x[fxL+1];
            const double FryT = rho_1*mthinc_Q_y[fyB+NX] + dr*mthinc_Fphi_y[fyB+NX];
            bres = (r - rho_prev[c]) + (FrxR - Frx) + (FryT - Fry);
        }

        if (!std::isfinite(En + Rn + Dn + divu + pressure[c])) ++n_bad;
        const int rg = (p < PHI_GAS) ? GAS : (p > PHI_LIQ ? LIQ : IFACE);
        for (const int k : {rg, static_cast<int>(ALL)}) {
            cnt[k] += 1.0;
            sE[k] += En;  sE2[k] += En*En;  mE[k] = std::max(mE[k], En);
            sR[k] += Rn;  sR2[k] += Rn*Rn;  mR[k] = std::max(mR[k], Rn);
            sD2[k] += Dn*Dn;                mD[k] = std::max(mD[k], Dn);
        }
        M += r;  Px += qx;  Py += qy;  phisum += p;
        sDiv2 += divu*divu;  mDiv = std::max(mDiv, std::fabs(divu));
        sB2   += bres*bres;  mB   = std::max(mB,   std::fabs(bres));

        if (write_map) {
            const double vals[NFIELDS] = {
                p, r, pux[c], puy[c], qx, qy, pressure[c],
                Ex, Ey, En, Rx, Ry, Rn, divu, Dn,
                grad_rho_x[c], grad_rho_y[c], Frx, Fry, bres, Bxx[c], Bxy[c], Byy[c] };
            for (int k = 0; k < NFIELDS; ++k) mb[k*S + c] = static_cast<float>(vals[k]);
        }
    }

    const double U0n   = std::sqrt(U0x*U0x + U0y*U0y);
    const double scale = (rho_2*U0n > 0.0) ? rho_2*U0n : 1.0;   // ρ2|U0|
    const double Pscl  = (M0*U0n > 0.0) ? M0*U0n : 1.0;
    auto L1 = [&](const double* s, int k) { return cnt[k] > 0 ? s[k]/cnt[k] : 0.0; };
    auto L2 = [&](const double* s, int k) { return cnt[k] > 0 ? std::sqrt(s[k]/cnt[k]) : 0.0; };

    if (n_bad > 0) {                       // NaN explicite dans toutes les normes
        const double nan = std::nan("");
        for (int k = 0; k < NREG; ++k) { mE[k] = mR[k] = mD[k] = sE[k] = sE2[k] = nan;
                                         sR[k] = sR2[k] = sD2[k] = nan; }
        mDiv = mB = nan;
        std::fprintf(stderr, "\n[mm] frame %d (pas %d) : %d cellule(s) non finie(s)\n",
                     fr, counter, n_bad);
    }
    double xc, yc;
    phi_centroid(xc, yc);
    double xce = std::fmod(xc0 + U0x*counter, static_cast<double>(NX)); if (xce < 0) xce += NX;
    double yce = std::fmod(yc0 + U0y*counter, static_cast<double>(NY)); if (yce < 0) yce += NY;

    std::fprintf(fp_norms, "%d %d %d %.10e %.17e %.10e %.17e %.17e %.10e %.10e %.17e",
        fr, counter, counter, counter*dt, M, (M - M0)/M0, Px, Py,
        (Px - P0x)/Pscl, (Py - P0y)/Pscl, phisum);
    std::fprintf(fp_norms, " %.10e %.10e %.10e %.10e %.10e %.10e",
        L1(sE,ALL), L2(sE2,ALL), mE[ALL],
        L1(sE,ALL)/scale, L2(sE2,ALL)/scale, mE[ALL]/scale);
    std::fprintf(fp_norms, " %.10e %.10e %.10e %.10e",
        L1(sR,ALL), L2(sR2,ALL), mR[ALL], mR[ALL]/scale);
    std::fprintf(fp_norms, " %.10e %.10e %.10e %.10e",
        L2(sD2,ALL), mD[ALL], std::sqrt(sDiv2/NUM), mDiv);
    for (const int k : {static_cast<int>(GAS), static_cast<int>(IFACE), static_cast<int>(LIQ)})
        std::fprintf(fp_norms, " %d %.10e %.10e %.10e %.10e %.10e %.10e %.10e",
            static_cast<int>(cnt[k]), L1(sE,k), L2(sE2,k), mE[k],
            L2(sR2,k), mR[k], L2(sD2,k), mD[k]);
    std::fprintf(fp_norms, " %.10e %.10e %.10e %.10e %.10e %.10e %.10e %.10e\n",
        xc, yc, xce, yce, wrap_signed(xc - xce, NX), wrap_signed(yc - yce, NY),
        std::sqrt(sB2/NUM), mB);
    std::fflush(fp_norms);

    if (write_map) {
        char path[512];
        std::snprintf(path, sizeof(path), "%s/mm/frame_%04d.npy", OUTPUT_DIR.c_str(), fr);
        write_npy(path, map_buf.data(), NFIELDS, NY, NX);
    }
    if (last)
        std::printf("[mm] t=%d : Linf(E_mm)/(ρ2|U0|)=%.3e  max|u−U0|=%.3e  "
                    "(gaz %.3e, interface %.3e, liquide %.3e)  dM/M0=%.2e\n",
                    counter, mE[ALL]/scale, mD[ALL], mD[GAS], mD[IFACE], mD[LIQ],
                    (M - M0)/M0);
}

// ─────────────────────────────────────────────────────────────────────────────
void mm_diag_close()
{
    if (fp_norms) { std::fclose(fp_norms); fp_norms = nullptr; }
    mthinc_store_flux = false;
}
