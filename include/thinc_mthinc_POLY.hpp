#pragma once
// =============================================================================
//  thinc_mthinc_POLY.hpp — Advection VOF conservative MTHINC, reconstruction

#include <vector>
#include <algorithm>
#include <cmath>
#include "globals.hpp"

namespace thinc_mthinc_poly_detail {

inline constexpr double VOF_EPS   = 1e-8;
inline constexpr double POLY_SMALL = 1e-14;  
inline constexpr double D_BISECT_TOL = 5e-9;

// Heaviside polynomial H
inline double Hpoly(double s) noexcept {
    if (s <= -1.0) return 0.0;
    if (s >=  1.0) return 1.0;
    return 0.5 + 0.75*s - 0.25*s*s*s;
}
inline double Hpoly_d(double s) noexcept {          // H'(s) = 3/4(1-s²) sur |s|<1
    if (s <= -1.0 || s >= 1.0) return 0.0;
    return 0.75*(1.0 - s*s);
}
inline double Gpoly(double s) noexcept {
    if (s <= -1.0) return 0.0;
    if (s >=  1.0) return s;
    const double s2 = s*s;
    return 0.5*s + 0.375*s2 - 0.0625*s2*s2 + 0.1875;
}
inline double Kpoly(double s) noexcept {
    if (s <= -1.0) return 0.0;
    if (s >=  1.0) return 0.5*s*s + 0.1;
    const double s2=s*s, s3=s2*s, s5=s3*s2;
    return 0.25*s2 + 0.125*s3 - 0.0125*s5 + 0.1875*s + 0.05;
}


// Exact integration of the piecewise cubic H, without mixed differences of
// nearly equal K primitives. Integrate the dominant direction first; split the
// transverse interval where either endpoint crosses s=+-1. On each segment
// the integrated polynomial has degree <=4, so three-point Gauss is exact.
inline double band2d(double x0, double x1, double y0, double y1,
                     double nx, double ny, double d, double b) noexcept {
    const double area=(x1-x0)*(y1-y0);
    const double center=b*(nx*0.5*(x0+x1)+ny*0.5*(y0+y1)+d);
    const double hx=b*nx*0.5*(x1-x0), hy=b*ny*0.5*(y1-y0);
    const double extent=std::fabs(hx)+std::fabs(hy);
    if (center+extent <= -1.0) return 0.0;
    if (center-extent >= 1.0) return area;
    if (center-extent >= -1.0 && center+extent <= 1.0) {
        const double t=1.0+center;
        return area*0.25*(t*t*(3.0-t)+(1.0-t)*(hx*hx+hy*hy));
    }
    if (std::fabs(ny) > std::fabs(nx)) {
        std::swap(nx, ny); std::swap(x0, y0); std::swap(x1, y1);
    }
    const double ax = b*nx, ay = b*ny;
    if (ax == 0.0) return (x1-x0)*(y1-y0)*Hpoly(b*d);
    auto inner = [&](double y) {
        double lo = ax*x0 + ay*y + b*d, hi = ax*x1 + ay*y + b*d;
        if (lo > hi) std::swap(lo, hi);
        if (hi <= -1.0) return 0.0;
        if (lo >= 1.0) return x1-x0;
        double sum = std::max(0.0, hi-std::max(lo,1.0));
        const double l = std::max(lo,-1.0), h = std::min(hi,1.0);
        if (h > l) {
            // Evaluate near the empty side as t^2(3-t)/4, t=s+1,
            // avoiding cancellation in H near s=-1.
            const double t = 1.0 + 0.5*(l+h), r = 0.5*(h-l);
            sum += (h-l)*0.25*(t*t*(3.0-t)+(1.0-t)*r*r);
        }
        return sum/std::fabs(ax);
    };
    double cuts[6] = {y0,y1}; int count=2;
    if (ay != 0.0) for (double x : {x0,x1}) for (double edge : {-1.0,1.0}) {
        const double y=(edge-ax*x-b*d)/ay;
        if (y>y0 && y<y1) cuts[count++]=y;
    }
    for(int k=1;k<count;++k) {
        const double value=cuts[k]; int j=k;
        while(j>0 && cuts[j-1]>value) {cuts[j]=cuts[j-1];--j;}
        cuts[j]=value;
    }
    double result=0.0;
    constexpr double node=0.774596669241483377;
    for(int k=1;k<count;++k) {
        const double mid=0.5*(cuts[k]+cuts[k-1]), half=0.5*(cuts[k]-cuts[k-1]);
        result += half*((5.0/9.0)*inner(mid-half*node)+(8.0/9.0)*inner(mid)+(5.0/9.0)*inner(mid+half*node));
    }
    return result;
}
inline double Acell_plane(double nx, double ny, double d, double b) noexcept {
    return band2d(0.0,1.0, 0.0,1.0, nx, ny, d, b);
}

inline double solve_d_plane(double phi, double nx, double ny, double b) noexcept {
    const double m = std::min(0.0,nx) + std::min(0.0,ny);
    const double M = std::max(0.0,nx) + std::max(0.0,ny);
    double lo = -M - 1.0/b - 1.0, hi = -m + 1.0/b + 1.0;
    for (int it = 0; it < 50 && (hi - lo) > D_BISECT_TOL; ++it) {
        const double mid = 0.5*(lo+hi);
        if (Acell_plane(nx, ny, mid, b) < phi) lo = mid; else hi = mid;
    }
    return 0.5*(lo+hi);
}

// ── Surface QUADRATIC (Ii et al. JCP 2012)
inline constexpr double GQ3X[3] = { 0.5 - 0.5*0.7745966692414834, 0.5,
                                    0.5 + 0.5*0.7745966692414834 };
inline constexpr double GQ3W[3] = { 5.0/18.0, 8.0/18.0, 5.0/18.0 };

inline double Pquad(double X, double Y, double nx, double ny,
                    double cxx, double cyy, double cxy, double d) noexcept {
    const double dX = X - 0.5, dY = Y - 0.5;
    return nx*dX + ny*dY + 0.5*(cxx*dX*dX + cyy*dY*dY) + cxy*dX*dY + d;
}

inline void band_quad_x(double x0, double x1, double nx, double ny,
                        double cxx, double cyy, double cxy, double d, double b,
                        double& A, double& dAdd) noexcept {
    A = 0.0; dAdd = 0.0; const double w = x1 - x0;
    for (int i = 0; i < 3; ++i) { const double X = x0 + w*GQ3X[i];
        for (int j = 0; j < 3; ++j) {
            const double P  = Pquad(X, GQ3X[j], nx, ny, cxx, cyy, cxy, d);
            const double ww = GQ3W[i]*GQ3W[j];
            A    += ww * Hpoly(b*P);
            dAdd += ww * b * Hpoly_d(b*P);
        } }
    A *= w; dAdd *= w;
}
inline void band_quad_y(double y0, double y1, double nx, double ny,
                        double cxx, double cyy, double cxy, double d, double b,
                        double& A, double& dAdd) noexcept {
    A = 0.0; dAdd = 0.0; const double w = y1 - y0;
    for (int j = 0; j < 3; ++j) { const double Y = y0 + w*GQ3X[j];
        for (int i = 0; i < 3; ++i) {
            const double P  = Pquad(GQ3X[i], Y, nx, ny, cxx, cyy, cxy, d);
            const double ww = GQ3W[i]*GQ3W[j];
            A    += ww * Hpoly(b*P);
            dAdd += ww * b * Hpoly_d(b*P);
        } }
    A *= w; dAdd *= w;
}

inline double solve_d_quad(double phi, double nx, double ny,
                           double cxx, double cyy, double cxy, double b) noexcept {
    double lo = -(2.0 + 1.0/b), hi = (2.0 + 1.0/b), A, dum;
    for (int it = 0; it < 50 && (hi - lo) > D_BISECT_TOL; ++it) {
        const double mid = 0.5*(lo+hi);
        band_quad_x(0.0, 1.0, nx, ny, cxx, cyy, cxy, mid, b, A, dum);
        if (A < phi) lo = mid; else hi = mid;
    }
    return 0.5*(lo+hi);
}

} // namespace thinc_mthinc_poly_detail

// ── Flux de faces EFFECTIVEMENT utilisés par le dernier appel MTHINC ─────────
//  (diagnostic mass–momentum ; écrits seulement si mthinc_store_flux = true)
//  x : face fi ∈ [0,NX] entre les nœuds fi−1 et fi → index j*(NX+1)+fi
//  y : face fj ∈ [0,NY] entre les nœuds fj−1 et fj → index fj*NX+i
//  Fphi = volume de phase traversant la face pendant Δt (sweep MTHINC)
//  Q    = flux volumique total u_f·A_f·Δt (= Courant de face C)
//  En bc PERIODIC, face 0 ≡ face NX (resp. NY).
inline bool                mthinc_store_flux = false;
inline std::vector<double> mthinc_Fphi_x, mthinc_Q_x, mthinc_Fphi_y, mthinc_Q_y;

// Redistribution conservative
inline void redistribute_phi_1(std::vector<double>& phi, int NX, int NY, double eps = 1e-6)
{
   
    const int n = NX * NY;
    std::vector<char> isInterf(n, 0);
    double delta = 0.0;
    // Passe 1 : clip hors-bornes
    #pragma omp parallel for schedule(static) reduction(+:delta)
    for (int c = 0; c < n; ++c) {
        const double p = phi[c];
        if      (p > 1.0) { delta += p - 1.0; phi[c] = 1.0; }
        else if (p < 0.0) { delta += p;       phi[c] = 0.0; }
    }
    // Passe 2 : moucheries en-bornes
    #pragma omp parallel for schedule(static) reduction(+:delta)
    for (int j = 1; j < NY-1; ++j)
    for (int i = 1; i < NX-1; ++i) {
        const int    c = j*NX + i;
        const double p = phi[c];
        if (p <= eps || p >= 1.0 - eps) continue;
        double mn = 2.0, mx = -1.0;
        for (int k = 1; k < 9; ++k) {
            const double pk = phi[(j + cy[k])*NX + (i + cx[k])];
            if (pk < mn) mn = pk;
            if (pk > mx) mx = pk;
        }
        const bool hasEmpty = (mn < 0.5), hasFull = (mx > 0.5);
        if      ( hasFull && !hasEmpty) { delta += p - 1.0; phi[c] = 1.0; }
        else if (!hasFull &&  hasEmpty) { delta += p;       phi[c] = 0.0; }
        else isInterf[c] = 1;
    }
    // Passe 3 : redistribuer delta sur l'interface
    double W = 0.0;
    #pragma omp parallel for schedule(static) reduction(+:W)
    for (int c = 0; c < n; ++c)
        if (isInterf[c]) { const double p = phi[c]; W += p*(1.0-p); }
    if (W <= 1e-30) return;
    const double invW = delta / W;   // division unique hors boucle
    #pragma omp parallel for schedule(static)
    for (int c = 0; c < n; ++c)
        if (isInterf[c]) { const double p = phi[c]; phi[c] = p + invW*(p*(1.0-p)); }
}
// =============================================================================
//  Advection MTHINC-POLY (signature drop-in identique à update_phi_thinc_mthinc)
// =============================================================================
inline void update_phi_thinc_poly(std::vector<double>& phi,
                                  const std::vector<double>& ux,
                                  const std::vector<double>& uy,
                                  int NX, int NY, double dx, double dt, bool swap_xy,
                                  bool apply_wy = true)
{
    using namespace thinc_mthinc_poly_detail;
    const double beta = beta_mthinc;
    const double cdt  = dt / dx;
    const int    N    = NX * NY;
  
    const bool do_wy = (wy_corr != 0) && apply_wy;
   
    const bool do_phi_cor = (phi_corr == 3) && apply_wy;

   
    struct PolyWs {
        int n = -1;
        std::vector<double> nxA, nyA, dA, tmp, cxxA, cyyA, cxyA;
        std::vector<char>   iface, cc;
        void ensure(int N_, bool quad, bool wy) {
            if (n != N_) { n = N_;
                nxA.assign(N_,0.0); nyA.assign(N_,0.0); dA.assign(N_,0.0);
                tmp.assign(N_,0.0); iface.assign(N_,0); }
            if (quad && (int)cxxA.size() != N_) {
                cxxA.assign(N_,0.0); cyyA.assign(N_,0.0); cxyA.assign(N_,0.0); }
            if (wy   && (int)cc.size()   != N_) cc.assign(N_,0);
        }
    };
    static PolyWs ws;
    ws.ensure(N, mthinc_quad != 0, do_wy);
    auto& nxA = ws.nxA; auto& nyA = ws.nyA; auto& dA = ws.dA;
    auto& tmp = ws.tmp; auto& iface = ws.iface;
    auto& cxxA = ws.cxxA; auto& cyyA = ws.cyyA; auto& cxyA = ws.cxyA;
    auto& cc  = ws.cc;

    
    const bool box = el_box_enabled;
    const int bi0 = box ? el_i0 : 0,  bi1 = box ? el_i1 : NX-1;
    const int bj0 = box ? el_j0 : 0,  bj1 = box ? el_j1 : NY-1;
    if (bi1 < bi0 || bj1 < bj0) return;   // boîte vide : rien à advecter

    // Direction périodique (grille entière) : face 0 ≡ face N, voisins enroulés
    // (x : TG, bc 3, bc 4 ; y : TG, bc 4). Sinon faces de bord fermées et voisins clampés.
    const bool perx = !box && per_x(), pery = !box && per_y();
    auto wrap_i = [&](int i) { return perx ? (i + NX) % NX : std::clamp(i, 0, NX-1); };
    auto wrap_j = [&](int j) { return pery ? (j + NY) % NY : std::clamp(j, 0, NY-1); };
    const bool store = mthinc_store_flux
                    && (int)mthinc_Fphi_x.size() == (NX+1)*NY
                    && (int)mthinc_Fphi_y.size() == NX*(NY+1);

    
    if (do_wy) {
        #pragma omp parallel for schedule(static)
        for (int j = bj0; j <= bj1; ++j)
        for (int i = bi0; i <= bi1; ++i) { const int c = j*NX+i; cc[c] = (phi[c] > 0.5) ? 1 : 0; }
    }

  
    auto reconstruct = [&](const std::vector<double>& in)
    {
        const double* __restrict__ pin = in.data();
        auto youngs = [&](int i, int j, double& gx, double& gy) {
            const int im = wrap_i(i-1), ip = wrap_i(i+1);
            const int jm = wrap_j(j-1), jp = wrap_j(j+1);
            gx = (pin[jm*NX+ip] + 2.0*pin[j*NX+ip] + pin[jp*NX+ip])
               - (pin[jm*NX+im] + 2.0*pin[j*NX+im] + pin[jp*NX+im]);
            gy = (pin[jp*NX+im] + 2.0*pin[jp*NX+i] + pin[jp*NX+ip])
               - (pin[jm*NX+im] + 2.0*pin[jm*NX+i] + pin[jm*NX+ip]);
        };
      
        if (mthinc_quad) {
            #pragma omp parallel for schedule(static)
            for (int j = bj0; j <= bj1; ++j)
            for (int i = bi0; i <= bi1; ++i) {
                const int c = j*NX + i; const double pc = pin[c];
                if (pc <= VOF_EPS || pc >= 1.0 - VOF_EPS) { nxA[c]=0.0; nyA[c]=0.0; continue; }
                double gx, gy; youngs(i, j, gx, gy);
                const double m = std::sqrt(gx*gx + gy*gy);
                if (m < 1e-12) { nxA[c]=0.0; nyA[c]=0.0; } else { nxA[c]=gx/m; nyA[c]=gy/m; }
            }
        }
        #pragma omp parallel for schedule(static)
        for (int j = bj0; j <= bj1; ++j)
        for (int i = bi0; i <= bi1; ++i) {
            const int c = j*NX + i; iface[c] = 0;
            const double pc = pin[c];
            if (pc <= VOF_EPS || pc >= 1.0 - VOF_EPS) continue;
            if (!mthinc_quad) {
                double gx, gy; youngs(i, j, gx, gy);
                double m = std::sqrt(gx*gx + gy*gy);
                if (m < 1e-12) { gx = 1.0; gy = 0.0; m = 1.0; }
                const double nx = gx/m, ny = gy/m;
                nxA[c] = nx; nyA[c] = ny;
                dA[c]  = solve_d_plane(pc, nx, ny, beta);
            } else {
                const double nx = nxA[c], ny = nyA[c];
                auto nbn = [&](int ii, int jj, double& ax, double& ay) {
                    ii = wrap_i(ii); jj = wrap_j(jj);
                    const int k = jj*NX + ii; ax = nxA[k]; ay = nyA[k];
                    if (ax == 0.0 && ay == 0.0) { ax = nx; ay = ny; }
                };
                double nxE,nyE,nxW,nyW,nxN,nyN,nxS,nyS;
                nbn(i+1,j,nxE,nyE); nbn(i-1,j,nxW,nyW);
                nbn(i,j+1,nxN,nyN); nbn(i,j-1,nxS,nyS);
                const double cxx = 0.5*(nxE - nxW);
                const double cyy = 0.5*(nyN - nyS);
                const double cxy = 0.5*(0.5*(nxN - nxS) + 0.5*(nyE - nyW));
                cxxA[c]=cxx; cyyA[c]=cyy; cxyA[c]=cxy;
                dA[c]  = solve_d_quad(pc, nx, ny, cxx, cyy, cxy, beta);
            }
            iface[c] = 1;
        }
    };

    // dt·∂u de la dilatation phi_corr 3 au nœud (i,j), selon phi_corr_div.
    // dir = 0 : ∂ₓu_x (sweepX) ; dir = 1 : ∂ᵧu_y (sweepY). Le cas 0 est traité
    // en ligne dans les sweeps (CF[f+1]−CF[f]), ce lambda ne sert qu'à 1 et 2.
    auto dtdiv_node = [&](const double* u, int i, int j, int dir) -> double {
        auto U = [&](int di, int dj) {
            return u[wrap_j(j + (dir ? di : dj))*NX + wrap_i(i + (dir ? dj : di))];
        };   // di : le long de la direction du sweep, dj : transverse
        if (phi_corr_div == 1)
            return cdt * (4.0*(U(1,0) - U(-1,0))
                        + (U(1,1) + U(1,-1) - U(-1,1) - U(-1,-1))) / 12.0;
        return cdt * (-U(2,0) + 8.0*U(1,0) - 8.0*U(-1,0) + U(-2,0)) / 12.0;
    };

    // FCT on a sweep: the upwind baseline preserves [0,1] when the sum
    // of outgoing Courants (BE), or incoming Courants (FE), is <= 1.
    // Limit the antidiffusive flux using both adjacent cells' capacities.
    // BE capacities are multiplied by 1-div(C); FE capacities are unscaled.
    // Shared faces retain a single flux, including the periodic seam.
    auto limit_flux = [&](std::vector<double>& F, const std::vector<double>& C,
                          const double* p, int stride, int lo, int hi, bool implicit, bool per) {
        if (mthinc_face_vel != 1 || !do_phi_cor || phi_corr_div != 0) return;
        thread_local std::vector<double> low, anti, plus, minus;
        low.resize(hi+2); anti.resize(hi+2);
        plus.resize(hi+1); minus.resize(hi+1);
        for (int f=lo; f<=hi+1; ++f) {
            int left=f-1, right=f;
            if (per) { if(left<lo) left=hi; if(right>hi) right=lo; }
            // Closed faces do not read outside the active box.
            low[f] = C[f] == 0.0 ? 0.0 : C[f]*p[(C[f]>0 ? left : right)*stride];
            anti[f] = F[f]-low[f];
        }
        for (int k=lo; k<=hi; ++k) {
            const double dc=C[k+1]-C[k];
            const double den=implicit ? 1.0-dc : 1.0;
            const double base=p[k*stride]*(implicit ? 1.0 : 1.0+dc)-low[k+1]+low[k];
            const double gain=std::max(0.0,anti[k])+std::max(0.0,-anti[k+1]);
            const double loss=std::max(0.0,-anti[k])+std::max(0.0,anti[k+1]);
            plus[k]=gain>0 ? std::clamp((den-base)/gain,0.0,1.0) : 1.0;
            minus[k]=loss>0 ? std::clamp(base/loss,0.0,1.0) : 1.0;
        }
        for (int f=lo+1; f<=(per ? hi+1 : hi); ++f) {
            const int left=f-1, right=f>hi ? lo : f;
            const double alpha=anti[f]>=0 ? std::min(minus[left],plus[right])
                                                : std::min(plus[left],minus[right]);
            F[f]=low[f]+alpha*anti[f];
        }
        if(per) F[lo]=F[hi+1];
    };

    // ── sweepX ───────────────────────────────────────────────────────────────
    auto sweepX = [&](const std::vector<double>& in, std::vector<double>& out,
                      bool implicit)
    {
        const double* __restrict__ pin  = in.data();
              double* __restrict__ pout = out.data();
        const double* __restrict__ pux  = ux.data();
        #pragma omp parallel for schedule(static)
        for (int j = bj0; j <= bj1; ++j) {
            thread_local std::vector<double> F, CF;
            if ((int)F.size() < NX+1) { F.assign(NX+1,0.0); CF.assign(NX+1,0.0); }
            const int rowBase = j*NX;
            // Faces de bord de boîte fermées (φ=0 de part et d'autre → flux nul).
            F[bi0]=0.0; CF[bi0]=0.0; F[bi1+1]=0.0; CF[bi1+1]=0.0;
            // perx : la face NX (nœuds NX−1 | 0) est calculée puis recopiée en face 0.
            for (int fi = bi0+1; fi <= (perx ? NX : bi1); ++fi) {
                const int iL = fi-1;
                const int iR = (fi == NX) ? 0 : fi;
                double C = 0.5*(pux[rowBase+iL] + pux[rowBase+iR]) * cdt;
                // Moyenne transverse [1,4,1]/6 de la vitesse de face CD2.
                // Sa différence est exactement la dérivée E4 en périodique.
                if (mthinc_face_vel == 1) {
                    const int jm = wrap_j(j-1)*NX, jp = wrap_j(j+1)*NX;
                    C = (4.0*(pux[rowBase+iL] + pux[rowBase+iR])
                       + pux[jm+iL] + pux[jm+iR] + pux[jp+iL] + pux[jp+iR]) * (cdt/12.0);
                }
                if (in_clamp(rowBase+iL) || in_clamp(rowBase+iR)) C = 0.0;  // no-flux solide
                CF[fi] = C;
                if (C == 0.0) { F[fi] = 0.0; continue; }
                const bool upwind_left = (C >= 0.0);
                const int  c = rowBase + (upwind_left ? iL : iR);
                if (!iface[c]) { F[fi] = pin[c] * C; continue; }
                const double x0 = upwind_left ? 1.0 - C : 0.0;
                const double x1 = upwind_left ? 1.0     : -C;
                double s;
                if (mthinc_quad) { double dum;
                    band_quad_x(x0, x1, nxA[c], nyA[c], cxxA[c], cyyA[c], cxyA[c], dA[c], beta, s, dum);
                } else {
                    s = band2d(x0, x1, 0.0, 1.0, nxA[c], nyA[c], dA[c], beta);   // EXACT
                }
                F[fi] = upwind_left ? s : -s;
            }
            if (perx) { F[0] = F[NX]; CF[0] = CF[NX]; }
            if (bc == BCType::LID_DRIVEN && !box) { F[0]=0.0; F[NX]=0.0; CF[0]=0.0; CF[NX]=0.0; }
            limit_flux(F, CF, pin+rowBase, 1, bi0, bi1, implicit, perx);
            if (store) for (int fi = bi0; fi <= bi1+1; ++fi) {
                mthinc_Fphi_x[j*(NX+1)+fi] = F[fi];  mthinc_Q_x[j*(NX+1)+fi] = CF[fi]; }
            if (do_phi_cor) for (int i = bi0; i <= bi1; ++i) { const int c = rowBase + i;
                const double dtdiv = (phi_corr_div == 0)       // = dt·∂ₓu
                                   ? CF[i+1] - CF[i] : dtdiv_node(pux, i, j, 0);
                const double fluxd = F[i+1]  - F[i];
                if (implicit) {                                // Backward-Euler
                    const double den = 1.0 - dtdiv;
                    pout[c] = (pin[c] - fluxd)
                            / ((std::fabs(den) > POLY_SMALL) ? den : (den >= 0.0 ? POLY_SMALL : -POLY_SMALL));
                } else {                                       // Forward-Euler
                    pout[c] = pin[c]*(1.0 + dtdiv) - fluxd;
                } }
            else if (do_wy) for (int i = bi0; i <= bi1; ++i) { const int c = rowBase + i;
                pout[c] = pin[c] - (F[i+1]-F[i]) + cc[c]*(CF[i+1]-CF[i]); }
            else for (int i = bi0; i <= bi1; ++i)
                pout[rowBase+i] = pin[rowBase+i] - (F[i+1]-F[i]);
        }
    };

    // ── sweepY ───────────────────────────────────────────────────────────────
    auto sweepY = [&](const std::vector<double>& in, std::vector<double>& out,
                      bool implicit)
    {
        const double* __restrict__ pin  = in.data();
              double* __restrict__ pout = out.data();
        const double* __restrict__ puy  = uy.data();
        #pragma omp parallel for schedule(static)
        for (int i = bi0; i <= bi1; ++i) {
            thread_local std::vector<double> F, CF;
            if ((int)F.size() < NY+1) { F.assign(NY+1,0.0); CF.assign(NY+1,0.0); }
            // Faces de bord de boîte fermées (φ=0 de part et d'autre → flux nul).
            F[bj0]=0.0; CF[bj0]=0.0; F[bj1+1]=0.0; CF[bj1+1]=0.0;
            for (int fj = bj0+1; fj <= (pery ? NY : bj1); ++fj) {
                const int jL = fj-1;
                const int jR = (fj == NY) ? 0 : fj;
                double C = 0.5*(puy[jL*NX+i] + puy[jR*NX+i]) * cdt;
                if (mthinc_face_vel == 1) {
                    const int im = wrap_i(i-1), ip = wrap_i(i+1);
                    C = (4.0*(puy[jL*NX+i] + puy[jR*NX+i])
                       + puy[jL*NX+im] + puy[jR*NX+im]
                       + puy[jL*NX+ip] + puy[jR*NX+ip]) * (cdt/12.0);
                }
                if (in_clamp(jL*NX+i) || in_clamp(jR*NX+i)) C = 0.0;       // no-flux solide
                CF[fj] = C;
                if (C == 0.0) { F[fj] = 0.0; continue; }
                const bool upwind_low = (C >= 0.0);
                const int  c = (upwind_low ? jL : jR)*NX + i;
                if (!iface[c]) { F[fj] = pin[c] * C; continue; }
                const double y0 = upwind_low ? 1.0 - C : 0.0;
                const double y1 = upwind_low ? 1.0     : -C;
                double s;
                if (mthinc_quad) { double dum;
                    band_quad_y(y0, y1, nxA[c], nyA[c], cxxA[c], cyyA[c], cxyA[c], dA[c], beta, s, dum);
                } else {
                    s = band2d(0.0, 1.0, y0, y1, nxA[c], nyA[c], dA[c], beta);   // EXACT
                }
                F[fj] = upwind_low ? s : -s;
            }
            if (pery) { F[0] = F[NY]; CF[0] = CF[NY]; }
            if (bc == BCType::LID_DRIVEN && !box) { F[0]=0.0; F[NY]=0.0; CF[0]=0.0; CF[NY]=0.0; }
            limit_flux(F, CF, pin+i, NX, bj0, bj1, implicit, pery);
            if (store) for (int fj = bj0; fj <= bj1+1; ++fj) {
                mthinc_Fphi_y[fj*NX+i] = F[fj];  mthinc_Q_y[fj*NX+i] = CF[fj]; }
            if (do_phi_cor) for (int j = bj0; j <= bj1; ++j) { const int c = j*NX + i;
                const double dtdiv = (phi_corr_div == 0)       // = dt·∂_yv
                                   ? CF[j+1] - CF[j] : dtdiv_node(puy, i, j, 1);
                const double fluxd = F[j+1]  - F[j];
                if (implicit) {                                // Backward-Euler
                    const double den = 1.0 - dtdiv;
                    pout[c] = (pin[c] - fluxd)
                            / ((std::fabs(den) > POLY_SMALL) ? den : (den >= 0.0 ? POLY_SMALL : -POLY_SMALL));
                } else {                                       // Forward-Euler
                    pout[c] = pin[c]*(1.0 + dtdiv) - fluxd;
                } }
            else if (do_wy) for (int j = bj0; j <= bj1; ++j) { const int c = j*NX + i;
                pout[c] = pin[c] - (F[j+1]-F[j]) + cc[c]*(CF[j+1]-CF[j]); }
            else for (int j = bj0; j <= bj1; ++j)
                pout[j*NX+i] = pin[j*NX+i] - (F[j+1]-F[j]);
        }
    };

    // Split directionnel alterné. Avec phi_corr==3 : 1er sweep implicite (BE),
    //   2e sweep explicite (FE) — cf. ns_fd/src/mthinc.cpp::mthinc_update_phi.
    //   Sinon le drapeau est ignoré (branche do_wy / brute).
    if (!swap_xy) { reconstruct(phi); sweepX(phi, tmp, /*implicit=*/true);
                    reconstruct(tmp); sweepY(tmp, phi, /*implicit=*/false); }
    else          { reconstruct(phi); sweepY(phi, tmp, /*implicit=*/true);
                    reconstruct(tmp); sweepX(tmp, phi, /*implicit=*/false); }

    if (bc == BCType::LID_DRIVEN) {
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < NX; ++i) { phi[i] = 0.0; phi[(NY-1)*NX + i] = 0.0; }  // bas, haut
        #pragma omp parallel for schedule(static)
        for (int j = 0; j < NY; ++j) { phi[j*NX] = 0.0; phi[j*NX + (NX-1)] = 0.0; }  // gauche, droite
    }
    //  redistribute_phi_1(phi, NX, NY, 1e-6);
    
     /*
   // ── Normales (nx,ny) et courbure κ exportées (identique à SAVE) ──────────
    if ((int)vof_nx.size() == N) {
        const double* __restrict__ p = phi.data();
        auto youngs_n = [&](int i, int j, double& nx, double& ny) {
            const int im = std::max(i-1,0), ip = std::min(i+1,NX-1);
            const int jm = std::max(j-1,0), jp = std::min(j+1,NY-1);
            const double gx = (p[jm*NX+ip] + 2.0*p[j*NX+ip] + p[jp*NX+ip])
                            - (p[jm*NX+im] + 2.0*p[j*NX+im] + p[jp*NX+im]);
            const double gy = (p[jp*NX+im] + 2.0*p[jp*NX+i] + p[jp*NX+ip])
                            - (p[jm*NX+im] + 2.0*p[jm*NX+i] + p[jm*NX+ip]);
            const double m = std::sqrt(gx*gx + gy*gy);
            if (m < 1e-12) { nx = 0.0; ny = 0.0; } else { nx = gx; ny = gy; }
        };
        #pragma omp parallel for schedule(static)
        for (int j = bj0; j <= bj1; ++j) for (int i = bi0; i <= bi1; ++i) {
            double nx, ny; youngs_n(i, j, nx, ny);
            vof_nx[j*NX+i] = nx; vof_ny[j*NX+i] = ny;
        }
        #pragma omp parallel for schedule(static)
        for (int j = bj0; j <= bj1; ++j) for (int i = bi0; i <= bi1; ++i) {
            const int im = std::max(i-1,0), ip = std::min(i+1,NX-1);
            const int jm = std::max(j-1,0), jp = std::min(j+1,NY-1);
            const double dnx = 0.5*(vof_nx[j*NX+ip] - vof_nx[j*NX+im]);
            const double dny = 0.5*(vof_ny[jp*NX+i] - vof_ny[jm*NX+i]);
            vof_kappa[j*NX+i] = -(dnx + dny);
        }
    }
        */
}
