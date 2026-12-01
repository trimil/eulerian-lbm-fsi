// =============================================================================
//  muscl.cpp — Transport du tenseur de Cauchy-Green gauche B
#include "muscl.h"
#include "globals.hpp"   // boîte active élastique (el_box_enabled, el_i0..el_j1)
#include <vector>
#include <cmath>
#include <algorithm>
#include <omp.h>

using std::vector;


static inline void muscl_box(int nx, int ny, int& i0, int& i1, int& j0, int& j1) {
    if (el_box_enabled) {
        i0 = std::max(1, el_i0); i1 = std::min(nx-1, el_i1);
        j0 = std::max(1, el_j0); j1 = std::min(ny-1, el_j1);
    } else { i0 = 1; i1 = nx-1; j0 = 1; j1 = ny-1; }
}

LimiterType g_muscl_limiter = MC;
GradMethod  g_grad_method   = GRAD_CD2;
void muscl_set_grad_method(GradMethod m) { g_grad_method = m; }

template<LimiterType L> static inline double limiter(double a, double b) noexcept;

template<> inline double limiter<MINMOD>(double a, double b) noexcept {
    return (a*b > 0.0) ? ((std::fabs(a) < std::fabs(b)) ? a : b) : 0.0;
}
template<> inline double limiter<VAN_LEER>(double a, double b) noexcept {
    const double ab = a*b;
    return (ab > 0.0) ? (2.0*ab/(a+b)) : 0.0;
}
template<> inline double limiter<SUPERBEE>(double a, double b) noexcept {
    if (a*b <= 0.0) return 0.0;
    const double s1 = (std::fabs(a)     < std::fabs(2.0*b)) ? a     : 2.0*b;
    const double s2 = (std::fabs(2.0*a) < std::fabs(b))     ? 2.0*a : b;
    return (std::fabs(s1) > std::fabs(s2)) ? s1 : s2;
}
template<> inline double limiter<MC>(double a, double b) noexcept {
    if (a*b <= 0.0) return 0.0;
    const double s = (a > 0.0) ? 1.0 : -1.0;
    return s * std::min(std::min(std::fabs(2.0*a), std::fabs(2.0*b)),
                        std::fabs(0.5*(a+b)));
}

struct MUSCLWorkspace {
    int sz = 0;
    vector<double> Lxx, Lxy, Lyx, Lyy;
    vector<double> Bxx_s, Bxy_s, Byy_s;
    vector<double> rxx, rxy, ryy;
    vector<double> rxx2, rxy2, ryy2;
   
    vector<double> rxx_prev, rxy_prev, ryy_prev;
    int  ab2_step = 0;            // nb d'appels AB2 effectués (0,1 → Euler)
    void resize_if_needed(int n) {
        if (n == sz) return;
        sz = n;
        Lxx.assign(n,0.0); Lxy.assign(n,0.0); Lyx.assign(n,0.0); Lyy.assign(n,0.0);
        Bxx_s.assign(n,0.0); Bxy_s.assign(n,0.0); Byy_s.assign(n,0.0);
        rxx.assign(n,0.0); rxy.assign(n,0.0); ryy.assign(n,0.0);
        rxx2.assign(n,0.0); rxy2.assign(n,0.0); ryy2.assign(n,0.0);
        rxx_prev.assign(n,0.0); rxy_prev.assign(n,0.0); ryy_prev.assign(n,0.0);
        ab2_step = 0;             // re-dimensionnement = redémarrage AB2
    }
};
static MUSCLWorkspace g_ws;

void muscl_ab2_reset() { g_ws.ab2_step = 0; }

template<GradMethod M>
static void gradient_field(int nx, int ny, double dx,
                           const double* __restrict f,
                           double* __restrict dfdx, double* __restrict dfdy,
                           int gi0 = -1, int gi1 = -1, int gj0 = -1, int gj1 = -1)
{
    const int    stride = nx + 1;
    const double i2  = 0.5 / dx;          // centré O2
    const double i12 = 1.0 / (12.0 * dx); // centré O4
    const double i8  = 1.0 / (8.0  * dx); // Youngs/Sobel

    // Bornes : par défaut grille entière ; sinon sous-boîte fournie par l'appelant.
    if (gi0 < 0) { gi0 = 0; gi1 = nx; gj0 = 0; gj1 = ny; }

   
    {
        const int H = (M == GRAD_CD4) ? 2 : 1;
        if (gi0 >= H && gi1 <= nx - H && gj0 >= H && gj1 <= ny - H) {
            #pragma omp parallel for schedule(static)
            for (int j = gj0; j <= gj1; ++j) {
                const int row = j*stride;
                #pragma omp simd
                for (int i = gi0; i <= gi1; ++i) {
                    const int k = row + i;
                    double gx, gy;
                    if constexpr (M == GRAD_YOUNGS) {
                        gx = ((f[k+1-stride] + 2.0*f[k+1] + f[k+1+stride])
                            - (f[k-1-stride] + 2.0*f[k-1] + f[k-1+stride])) * i8;
                        gy = ((f[k-1+stride] + 2.0*f[k+stride] + f[k+1+stride])
                            - (f[k-1-stride] + 2.0*f[k-stride] + f[k+1-stride])) * i8;
                    } else if constexpr (M == GRAD_CD4) {
                        gx = (-f[k+2] + 8.0*f[k+1] - 8.0*f[k-1] + f[k-2]) * i12;
                        gy = (-f[k+2*stride] + 8.0*f[k+stride] - 8.0*f[k-stride] + f[k-2*stride]) * i12;
                    } else if constexpr (M == GRAD_ISO_E4) {
                        gx = (4.0*(f[k+1] - f[k-1])
                            + (f[k+1+stride] + f[k+1-stride] - f[k-1+stride] - f[k-1-stride])) * i12;
                        gy = (4.0*(f[k+stride] - f[k-stride])
                            + (f[k+1+stride] + f[k-1+stride] - f[k+1-stride] - f[k-1-stride])) * i12;
                    } else { // GRAD_CD2
                        gx = (f[k+1] - f[k-1]) * i2;
                        gy = (f[k+stride] - f[k-stride]) * i2;
                    }
                    dfdx[k] = gx;
                    dfdy[k] = gy;
                }
            }
            return;
        }
    }

    auto F = [&](int i, int j) -> double {        // accès clampé (bords répliqués)
        i = (i < 0) ? 0 : (i > nx ? nx : i);
        j = (j < 0) ? 0 : (j > ny ? ny : j);
        return f[j*stride + i];
    };

    #pragma omp parallel for schedule(static)
    for (int j = gj0; j <= gj1; ++j)
    for (int i = gi0; i <= gi1; ++i) {
        double gx, gy;

        if constexpr (M == GRAD_YOUNGS) {
            // gradient 3×3 pondéré 1-2-1 (Sobel) ; exact pour f linéaire
            gx = ((F(i+1,j-1) + 2.0*F(i+1,j) + F(i+1,j+1))
                - (F(i-1,j-1) + 2.0*F(i-1,j) + F(i-1,j+1))) * i8;
            gy = ((F(i-1,j+1) + 2.0*F(i,j+1) + F(i+1,j+1))
                - (F(i-1,j-1) + 2.0*F(i,j-1) + F(i+1,j-1))) * i8;
        }
        else if constexpr (M == GRAD_CD4) {
            gx = (i>=2 && i<=nx-2)
               ? (-F(i+2,j)+8.0*F(i+1,j)-8.0*F(i-1,j)+F(i-2,j))*i12
               : (i>0 && i<nx) ? (F(i+1,j)-F(i-1,j))*i2
               : (i==0 ? (-3.0*F(0,j)+4.0*F(1,j)-F(2,j))*i2
                       : ( 3.0*F(nx,j)-4.0*F(nx-1,j)+F(nx-2,j))*i2);
            gy = (j>=2 && j<=ny-2)
               ? (-F(i,j+2)+8.0*F(i,j+1)-8.0*F(i,j-1)+F(i,j-2))*i12
               : (j>0 && j<ny) ? (F(i,j+1)-F(i,j-1))*i2
               : (j==0 ? (-3.0*F(i,0)+4.0*F(i,1)-F(i,2))*i2
                       : ( 3.0*F(i,ny)-4.0*F(i,ny-1)+F(i,ny-2))*i2);
        }
        else if constexpr (M == GRAD_ISO_E4) {
            // gradient isotrope E4 (D2Q9) ; exact pour f linéaire. Bords : accès
            // clampé (réplication) via F(), comme les autres stencils.
            gx = (4.0*(F(i+1,j) - F(i-1,j))
                + (F(i+1,j+1) + F(i+1,j-1) - F(i-1,j+1) - F(i-1,j-1))) * i12;
            gy = (4.0*(F(i,j+1) - F(i,j-1))
                + (F(i+1,j+1) + F(i-1,j+1) - F(i+1,j-1) - F(i-1,j-1))) * i12;
        }
        else { // GRAD_CD2
            gx = (i>0 && i<nx) ? (F(i+1,j)-F(i-1,j))*i2
               : (i==0 ? (-3.0*F(0,j)+4.0*F(1,j)-F(2,j))*i2
                       : ( 3.0*F(nx,j)-4.0*F(nx-1,j)+F(nx-2,j))*i2);
            gy = (j>0 && j<ny) ? (F(i,j+1)-F(i,j-1))*i2
               : (j==0 ? (-3.0*F(i,0)+4.0*F(i,1)-F(i,2))*i2
                       : ( 3.0*F(i,ny)-4.0*F(i,ny-1)+F(i,ny-2))*i2);
        }

        const int k = j*stride + i;
        dfdx[k] = gx;
        dfdy[k] = gy;
    }
}


void muscl_compute_L(int nx, int ny, double dx,
                     const double* ux, const double* uy,
                     double* Lxx, double* Lxy, double* Lyx, double* Lyy,
                     int gi0, int gi1, int gj0, int gj1)
{
    switch (g_grad_method) {
        case GRAD_YOUNGS:
            gradient_field<GRAD_YOUNGS>(nx,ny,dx, ux, Lxx, Lxy, gi0,gi1,gj0,gj1);
            gradient_field<GRAD_YOUNGS>(nx,ny,dx, uy, Lyx, Lyy, gi0,gi1,gj0,gj1);
            break;
        case GRAD_CD4:
            gradient_field<GRAD_CD4>(nx,ny,dx, ux, Lxx, Lxy, gi0,gi1,gj0,gj1);
            gradient_field<GRAD_CD4>(nx,ny,dx, uy, Lyx, Lyy, gi0,gi1,gj0,gj1);
            break;
        case GRAD_ISO_E4:
            gradient_field<GRAD_ISO_E4>(nx,ny,dx, ux, Lxx, Lxy, gi0,gi1,gj0,gj1);
            gradient_field<GRAD_ISO_E4>(nx,ny,dx, uy, Lyx, Lyy, gi0,gi1,gj0,gj1);
            break;
        case GRAD_CD2:
        default:
            gradient_field<GRAD_CD2>(nx,ny,dx, ux, Lxx, Lxy, gi0,gi1,gj0,gj1);
            gradient_field<GRAD_CD2>(nx,ny,dx, uy, Lyx, Lyy, gi0,gi1,gj0,gj1);
            break;
    }
}

template<LimiterType LIM>
static void rhs_2d_B_fused(int nx, int ny, double dx,
    const double* __restrict Bxx, const double* __restrict Bxy, const double* __restrict Byy,
    const double* __restrict Lxx, const double* __restrict Lxy,
    const double* __restrict Lyx, const double* __restrict Lyy,
    const double* __restrict ux,  const double* __restrict uy,
    double* __restrict rxx, double* __restrict rxy, double* __restrict ryy,
    int bi0 = -1, int bi1 = -1, int bj0 = -1, int bj1 = -1)
{
    const int    stride = nx + 1;
    const int    sz     = stride * (ny + 1);
    const double inv_dx = 1.0 / dx;

 
    int i0, i1, j0, j1;
    const bool boxed = (bi0 >= 0);
    if (boxed) { i0 = bi0; i1 = bi1; j0 = bj0; j1 = bj1; }
    else {
        i0 = 1; i1 = nx-1; j0 = 1; j1 = ny-1;
        std::fill(rxx, rxx+sz, 0.0);
        std::fill(rxy, rxy+sz, 0.0);
        std::fill(ryy, ryy+sz, 0.0);
    }
    if (i1 < i0 || j1 < j0) return;   // boîte vide

    //  1) Source  L B + B L^T 
    #pragma omp parallel for schedule(static)
    for (int j = j0; j <= j1; ++j)
    for (int i = i0; i <= i1; ++i) {
        const int k = j*stride + i;
        const double bxx = Bxx[k], bxy = Bxy[k], byy = Byy[k];
        const double lxx = Lxx[k], lxy = Lxy[k];
        const double lyx = Lyx[k], lyy = Lyy[k];
        const double LB_xx  = lxx*bxx + lxy*bxy;
        const double LB_yy  = lyx*bxy + lyy*byy;
        rxx[k] = 2.0 * LB_xx;
        rxy[k] = lyx*bxx + (lxx+lyy)*bxy + lxy*byy; // (LB+BLᵀ)_xy
        ryy[k] = 2.0 * LB_yy;
    }

    //  2) Convection advective en X 
    const int isx = std::max(1, i0-1), iex = std::min(nx-1, i1+1);
    #pragma omp parallel
    {
        thread_local vector<double> sxx, sxy, syy;
        if ((int)sxx.size() < stride) { sxx.assign(stride,0.0); sxy.assign(stride,0.0); syy.assign(stride,0.0); }

        #pragma omp for schedule(static) nowait
        for (int j = j0; j <= j1; ++j) {
            const int row = j*stride;
            const double* axx = Bxx + row;
            const double* axy = Bxy + row;
            const double* ayy = Byy + row;
            const double* uxr = ux  + row;

            sxx[0]=sxy[0]=syy[0]=0.0; sxx[nx]=sxy[nx]=syy[nx]=0.0;
            #pragma omp simd
            for (int i = isx; i <= iex; ++i) {
                sxx[i] = limiter<LIM>(axx[i]-axx[i-1], axx[i+1]-axx[i]);
                sxy[i] = limiter<LIM>(axy[i]-axy[i-1], axy[i+1]-axy[i]);
                syy[i] = limiter<LIM>(ayy[i]-ayy[i-1], ayy[i+1]-ayy[i]);
            }

            if (B_face_vel) {
                // Vitesses de face (même formule que MTHINC) : u_{i±½} = [4(u_i+u_{i±1})
                // + voisins transverses]/12. Incréments amont gauche/droite inchangés.
                const double* uxm = ux + std::max(j-1, 0)*stride;
                const double* uxp = ux + std::min(j+1, ny)*stride;
                auto uf = [&](int ii) {   // face entre ii et ii+1
                    return (4.0*(uxr[ii] + uxr[ii+1]) + uxm[ii] + uxm[ii+1] + uxp[ii] + uxp[ii+1]) / 12.0;
                };
                for (int i = i0; i <= i1; ++i) {
                    const int k = row + i;
                    const double ul = std::max(uf(i-1), 0.0), ur = std::min(uf(i), 0.0);
                    rxx[k] -= (ul*((axx[i]-axx[i-1]) + 0.5*(sxx[i]-sxx[i-1]))
                             + ur*((axx[i+1]-axx[i]) - 0.5*(sxx[i+1]-sxx[i]))) * inv_dx;
                    rxy[k] -= (ul*((axy[i]-axy[i-1]) + 0.5*(sxy[i]-sxy[i-1]))
                             + ur*((axy[i+1]-axy[i]) - 0.5*(sxy[i+1]-sxy[i]))) * inv_dx;
                    ryy[k] -= (ul*((ayy[i]-ayy[i-1]) + 0.5*(syy[i]-syy[i-1]))
                             + ur*((ayy[i+1]-ayy[i]) - 0.5*(syy[i+1]-syy[i]))) * inv_dx;
                }
                continue;
            }
            for (int i = i0; i <= i1; ++i) {
                const double u = uxr[i];
                const int    k = row + i;
                double dxx, dxy, dyy;
                if (u >= 0.0) {                  // amont = gauche
                    dxx = (axx[i]-axx[i-1]) + 0.5*(sxx[i]-sxx[i-1]);
                    dxy = (axy[i]-axy[i-1]) + 0.5*(sxy[i]-sxy[i-1]);
                    dyy = (ayy[i]-ayy[i-1]) + 0.5*(syy[i]-syy[i-1]);
                } else {                         // amont = droite
                    dxx = (axx[i+1]-axx[i]) - 0.5*(sxx[i+1]-sxx[i]);
                    dxy = (axy[i+1]-axy[i]) - 0.5*(sxy[i+1]-sxy[i]);
                    dyy = (ayy[i+1]-ayy[i]) - 0.5*(syy[i+1]-syy[i]);
                }
                rxx[k] -= u * dxx * inv_dx;
                rxy[k] -= u * dxy * inv_dx;
                ryy[k] -= u * dyy * inv_dx;
            }
        }
    }

    // ── 3) Convection advective en Y :  -u_y ∂_y B ──────────────────────────
    const int jsy = std::max(1, j0-1), jey = std::min(ny-1, j1+1);
    #pragma omp parallel
    {
        thread_local vector<double> sxx, sxy, syy;
        if ((int)sxx.size() < ny+1) { sxx.assign(ny+1,0.0); sxy.assign(ny+1,0.0); syy.assign(ny+1,0.0); }

        #pragma omp for schedule(static) nowait
        for (int i = i0; i <= i1; ++i) {
            sxx[0]=sxy[0]=syy[0]=0.0; sxx[ny]=sxy[ny]=syy[ny]=0.0;
            for (int j = jsy; j <= jey; ++j) {
                const int k = j*stride + i, kp = k+stride, km = k-stride;
                sxx[j] = limiter<LIM>(Bxx[k]-Bxx[km], Bxx[kp]-Bxx[k]);
                sxy[j] = limiter<LIM>(Bxy[k]-Bxy[km], Bxy[kp]-Bxy[k]);
                syy[j] = limiter<LIM>(Byy[k]-Byy[km], Byy[kp]-Byy[k]);
            }

            if (B_face_vel) {
                const int im = std::max(i-1, 0), ip = std::min(i+1, nx);
                auto vf = [&](int jj) {   // face entre jj et jj+1
                    const int a = jj*stride, b = (jj+1)*stride;
                    return (4.0*(uy[a+i] + uy[b+i]) + uy[a+im] + uy[b+im] + uy[a+ip] + uy[b+ip]) / 12.0;
                };
                for (int j = j0; j <= j1; ++j) {
                    const int k = j*stride + i, kp = k+stride, km = k-stride;
                    const double vl = std::max(vf(j-1), 0.0), vr = std::min(vf(j), 0.0);
                    rxx[k] -= (vl*((Bxx[k]-Bxx[km]) + 0.5*(sxx[j]-sxx[j-1]))
                             + vr*((Bxx[kp]-Bxx[k]) - 0.5*(sxx[j+1]-sxx[j]))) * inv_dx;
                    rxy[k] -= (vl*((Bxy[k]-Bxy[km]) + 0.5*(sxy[j]-sxy[j-1]))
                             + vr*((Bxy[kp]-Bxy[k]) - 0.5*(sxy[j+1]-sxy[j]))) * inv_dx;
                    ryy[k] -= (vl*((Byy[k]-Byy[km]) + 0.5*(syy[j]-syy[j-1]))
                             + vr*((Byy[kp]-Byy[k]) - 0.5*(syy[j+1]-syy[j]))) * inv_dx;
                }
                continue;
            }
            for (int j = j0; j <= j1; ++j) {
                const int    k  = j*stride + i, kp = k+stride, km = k-stride;
                const double v  = uy[k];
                double dxx, dxy, dyy;
                if (v >= 0.0) {                  // amont = bas
                    dxx = (Bxx[k]-Bxx[km]) + 0.5*(sxx[j]-sxx[j-1]);
                    dxy = (Bxy[k]-Bxy[km]) + 0.5*(sxy[j]-sxy[j-1]);
                    dyy = (Byy[k]-Byy[km]) + 0.5*(syy[j]-syy[j-1]);
                } else {                         // amont = haut
                    dxx = (Bxx[kp]-Bxx[k]) - 0.5*(sxx[j+1]-sxx[j]);
                    dxy = (Bxy[kp]-Bxy[k]) - 0.5*(sxy[j+1]-sxy[j]);
                    dyy = (Byy[kp]-Byy[k]) - 0.5*(syy[j+1]-syy[j]);
                }
                rxx[k] -= v * dxx * inv_dx;
                rxy[k] -= v * dxy * inv_dx;
                ryy[k] -= v * dyy * inv_dx;
            }
        }
    }
}

static void rhs_dispatch(int nx, int ny, double dx,
    const vector<double>& Bxx, const vector<double>& Bxy, const vector<double>& Byy,
    const vector<double>& Lxx, const vector<double>& Lxy,
    const vector<double>& Lyx, const vector<double>& Lyy,
    const vector<double>& ux,  const vector<double>& uy,
    vector<double>& rxx, vector<double>& rxy, vector<double>& ryy,
    int bi0 = -1, int bi1 = -1, int bj0 = -1, int bj1 = -1)
{
    #define CALL(LIM) rhs_2d_B_fused<LIM>(nx,ny,dx, \
        Bxx.data(),Bxy.data(),Byy.data(), Lxx.data(),Lxy.data(),Lyx.data(),Lyy.data(), \
        ux.data(),uy.data(), rxx.data(),rxy.data(),ryy.data(), bi0,bi1,bj0,bj1)
    switch (g_muscl_limiter) {
        case MINMOD:   CALL(MINMOD);   break;
        case VAN_LEER: CALL(VAN_LEER); break;
        case SUPERBEE: CALL(SUPERBEE); break;
        case MC: default: CALL(MC);    break;
    }
    #undef CALL
}

template<LimiterType LIM>
static void rhs_2d_B_fused_cons(int nx, int ny, double dx,
    const double* __restrict Bxx, const double* __restrict Bxy, const double* __restrict Byy,
    const double* __restrict Lxx, const double* __restrict Lxy,
    const double* __restrict Lyx, const double* __restrict Lyy,
    const double* __restrict ux,  const double* __restrict uy,
    double* __restrict rxx, double* __restrict rxy, double* __restrict ryy)
{
    const int    stride = nx + 1;
    const int    sz     = stride * (ny + 1);
    const double inv_dx = 1.0 / dx;

    std::fill(rxx, rxx+sz, 0.0);
    std::fill(rxy, rxy+sz, 0.0);
    std::fill(ryy, ryy+sz, 0.0);

    // ── 1) Source  L B + B L^T
    #pragma omp parallel for schedule(static)
    for (int j = 1; j < ny; ++j)
    for (int i = 1; i < nx; ++i) {
        const int k = j*stride + i;
        const double bxx = Bxx[k], bxy = Bxy[k], byy = Byy[k];
        const double lxx = Lxx[k], lxy = Lxy[k];
        const double lyx = Lyx[k], lyy = Lyy[k];
        const double LB_xx = lxx*bxx + lxy*bxy;
        const double LB_yy = lyx*bxy + lyy*byy;
        rxx[k] = 2.0 * LB_xx;
        rxy[k] = lyx*bxx + (lxx+lyy)*bxy + lxy*byy;   // en vrai on peut enelver lxx + lyy car div(u)...
        ryy[k] = 2.0 * LB_yy;
    }

    // ── 2) Convection conservative en X :  -∂_x(u_x B) ──────────────────────
    #pragma omp parallel
    {
        thread_local vector<double> sxx, sxy, syy;
        if ((int)sxx.size() < stride) { sxx.assign(stride,0.0); sxy.assign(stride,0.0); syy.assign(stride,0.0); }

        #pragma omp for schedule(static) nowait
        for (int j = 1; j < ny; ++j) {
            const int row = j*stride;
            const double* axx = Bxx + row;
            const double* axy = Bxy + row;
            const double* ayy = Byy + row;
            const double* uxr = ux  + row;

            sxx[0]=sxy[0]=syy[0]=0.0; sxx[nx]=sxy[nx]=syy[nx]=0.0;
            #pragma omp simd
            for (int i = 1; i < nx; ++i) {
                sxx[i] = limiter<LIM>(axx[i]-axx[i-1], axx[i+1]-axx[i]);
                sxy[i] = limiter<LIM>(axy[i]-axy[i-1], axy[i+1]-axy[i]);
                syy[i] = limiter<LIM>(ayy[i]-ayy[i-1], ayy[i+1]-ayy[i]);
            }

            auto face_flux_x = [&](int f, double& fxx, double& fxy, double& fyy) {
                const double uf = 0.5 * (uxr[f] + uxr[f+1]);
                if (uf >= 0.0) {                       // amont = cellule f
                    fxx = uf * (axx[f]   + 0.5*sxx[f]);
                    fxy = uf * (axy[f]   + 0.5*sxy[f]);
                    fyy = uf * (ayy[f]   + 0.5*syy[f]);
                } else {                               // amont = cellule f+1
                    fxx = uf * (axx[f+1] - 0.5*sxx[f+1]);
                    fxy = uf * (axy[f+1] - 0.5*sxy[f+1]);
                    fyy = uf * (ayy[f+1] - 0.5*syy[f+1]);
                }
            };

            double Fl_xx, Fl_xy, Fl_yy;
            face_flux_x(0, Fl_xx, Fl_xy, Fl_yy);
            for (int i = 1; i < nx; ++i) {
                double Fr_xx, Fr_xy, Fr_yy;
                face_flux_x(i, Fr_xx, Fr_xy, Fr_yy);
                const int k = row + i;
                rxx[k] -= (Fr_xx - Fl_xx) * inv_dx;
                rxy[k] -= (Fr_xy - Fl_xy) * inv_dx;
                ryy[k] -= (Fr_yy - Fl_yy) * inv_dx;
                Fl_xx = Fr_xx; Fl_xy = Fr_xy; Fl_yy = Fr_yy;
            }
        }
    }

    // ── 3) Convection conservative en Y :  -∂_y(u_y B) ──────────────────────
    #pragma omp parallel
    {
        thread_local vector<double> sxx, sxy, syy;
        if ((int)sxx.size() < ny+1) { sxx.assign(ny+1,0.0); sxy.assign(ny+1,0.0); syy.assign(ny+1,0.0); }

        #pragma omp for schedule(static) nowait
        for (int i = 1; i < nx; ++i) {
            sxx[0]=sxy[0]=syy[0]=0.0; sxx[ny]=sxy[ny]=syy[ny]=0.0;
            for (int j = 1; j < ny; ++j) {
                const int k = j*stride + i, kp = k+stride, km = k-stride;
                sxx[j] = limiter<LIM>(Bxx[k]-Bxx[km], Bxx[kp]-Bxx[k]);
                sxy[j] = limiter<LIM>(Bxy[k]-Bxy[km], Bxy[kp]-Bxy[k]);
                syy[j] = limiter<LIM>(Byy[k]-Byy[km], Byy[kp]-Byy[k]);
            }

            auto face_flux_y = [&](int f, double& fxx, double& fxy, double& fyy) {
                const int k  = f*stride + i, kp = k + stride;
                const double vf = 0.5 * (uy[k] + uy[kp]);
                if (vf >= 0.0) {                       // amont = cellule f
                    fxx = vf * (Bxx[k]  + 0.5*sxx[f]);
                    fxy = vf * (Bxy[k]  + 0.5*sxy[f]);
                    fyy = vf * (Byy[k]  + 0.5*syy[f]);
                } else {                               // amont = cellule f+1
                    fxx = vf * (Bxx[kp] - 0.5*sxx[f+1]);
                    fxy = vf * (Bxy[kp] - 0.5*sxy[f+1]);
                    fyy = vf * (Byy[kp] - 0.5*syy[f+1]);
                }
            };

            double Fb_xx, Fb_xy, Fb_yy;
            face_flux_y(0, Fb_xx, Fb_xy, Fb_yy);
            for (int j = 1; j < ny; ++j) {
                double Ft_xx, Ft_xy, Ft_yy;
                face_flux_y(j, Ft_xx, Ft_xy, Ft_yy);
                const int k = j*stride + i;
                rxx[k] -= (Ft_xx - Fb_xx) * inv_dx;
                rxy[k] -= (Ft_xy - Fb_xy) * inv_dx;
                ryy[k] -= (Ft_yy - Fb_yy) * inv_dx;
                Fb_xx = Ft_xx; Fb_xy = Ft_xy; Fb_yy = Ft_yy;
            }
        }
    }
}

static void rhs_dispatch_cons(int nx, int ny, double dx,
    const vector<double>& Bxx, const vector<double>& Bxy, const vector<double>& Byy,
    const vector<double>& Lxx, const vector<double>& Lxy,
    const vector<double>& Lyx, const vector<double>& Lyy,
    const vector<double>& ux,  const vector<double>& uy,
    vector<double>& rxx, vector<double>& rxy, vector<double>& ryy)
{
    #define CALLC(LIM) rhs_2d_B_fused_cons<LIM>(nx,ny,dx, \
        Bxx.data(),Bxy.data(),Byy.data(), Lxx.data(),Lxy.data(),Lyx.data(),Lyy.data(), \
        ux.data(),uy.data(), rxx.data(),rxy.data(),ryy.data())
    switch (g_muscl_limiter) {
        case MINMOD:   CALLC(MINMOD);   break;
        case VAN_LEER: CALLC(VAN_LEER); break;
        case SUPERBEE: CALLC(SUPERBEE); break;
        case MC: default: CALLC(MC);    break;
    }
    #undef CALLC
}

void MUSCL_AB2_update_B(int nx, int ny, double dx, double dt,
                        vector<double>& Bxx, vector<double>& Bxy, vector<double>& Byy,
                        const vector<double>& ux, const vector<double>& uy)
{
    const int sz = (nx+1)*(ny+1);
    g_ws.resize_if_needed(sz);

   
    const bool boxed = el_box_enabled;
    int i0, i1, j0, j1; muscl_box(nx, ny, i0, i1, j0, j1);
    if (boxed && (i1 < i0 || j1 < j0)) return;   // boîte vide

  
    muscl_compute_L(nx, ny, dx, ux.data(), uy.data(),
                    g_ws.Lxx.data(), g_ws.Lxy.data(), g_ws.Lyx.data(), g_ws.Lyy.data(),
                    boxed ? el_i0 : -1, boxed ? el_i1 : -1,
                    boxed ? el_j0 : -1, boxed ? el_j1 : -1);

    
    rhs_dispatch(nx, ny, dx, Bxx, Bxy, Byy,
                 g_ws.Lxx, g_ws.Lxy, g_ws.Lyx, g_ws.Lyy, ux, uy,
                 g_ws.rxx, g_ws.rxy, g_ws.ryy,
                 boxed ? i0 : -1, boxed ? i1 : -1, boxed ? j0 : -1, boxed ? j1 : -1);

    // 2 premiers pas (ab2_step < 2) : démarrage par Euler explicite
    //
    const bool startup = (g_ws.ab2_step < 2);
    auto* RXX = g_ws.rxx.data(); auto* RXY = g_ws.rxy.data(); auto* RYY = g_ws.ryy.data();
    auto* RXP = g_ws.rxx_prev.data(); auto* RYP = g_ws.rxy_prev.data(); auto* RZP = g_ws.ryy_prev.data();
    auto* BXX = Bxx.data(); auto* BXY = Bxy.data(); auto* BYY = Byy.data();
    if (boxed) {
        #pragma omp parallel for schedule(static)
        for (int j = j0; j <= j1; ++j) {
            const int row = j*(nx+1);
            for (int i = i0; i <= i1; ++i) {
                const int k = row + i;
                const double ix = startup ? dt*RXX[k] : dt*(1.5*RXX[k]-0.5*RXP[k]);
                const double iy = startup ? dt*RXY[k] : dt*(1.5*RXY[k]-0.5*RYP[k]);
                const double iz = startup ? dt*RYY[k] : dt*(1.5*RYY[k]-0.5*RZP[k]);
                BXX[k] += ix; BXY[k] += iy; BYY[k] += iz;
                RXP[k] = RXX[k]; RYP[k] = RXY[k]; RZP[k] = RYY[k];   
            }
        }
    } else {
        if (startup) {
            #pragma omp parallel for simd schedule(static)
            for (int k = 0; k < sz; ++k) {
                BXX[k] += dt*RXX[k]; BXY[k] += dt*RXY[k]; BYY[k] += dt*RYY[k];
            }
        } else {
            #pragma omp parallel for simd schedule(static)
            for (int k = 0; k < sz; ++k) {
                BXX[k] += dt*(1.5*RXX[k] - 0.5*RXP[k]);
                BXY[k] += dt*(1.5*RXY[k] - 0.5*RYP[k]);
                BYY[k] += dt*(1.5*RYY[k] - 0.5*RZP[k]);
            }
        }
        std::copy(g_ws.rxx.begin(), g_ws.rxx.end(), g_ws.rxx_prev.begin());
        std::copy(g_ws.rxy.begin(), g_ws.rxy.end(), g_ws.rxy_prev.begin());
        std::copy(g_ws.ryy.begin(), g_ws.ryy.end(), g_ws.ryy_prev.begin());
    }
    if (g_ws.ab2_step < 2) ++g_ws.ab2_step;    
}

void muscl_apply_dirichlet_bc(vector<double>& phi, int nx, int ny)
{
    const int stride = nx + 1;
    #pragma omp parallel for schedule(static)
    for (int j = 0; j <= ny; ++j) { phi[j*stride+0] = 0.0; phi[j*stride+nx] = 0.0; }
    #pragma omp parallel for schedule(static)
    for (int i = 0; i <= nx; ++i) { phi[0*stride+i] = 0.0; phi[ny*stride+i] = 0.0; }
}
// [ARNOLDI] Accès à l'historique AB2 (état du pas de temps) pour l'analyse spectrale.
std::vector<std::vector<double>*> muscl_state_vectors() {
    return { &g_ws.rxx_prev, &g_ws.rxy_prev, &g_ws.ryy_prev };
}
int& muscl_ab2_counter() { return g_ws.ab2_step; }
