// ─────────────────────────────────────────────────────────────────────────────
//  output.cpp — Sorties VTI/PVD, diagnostics et fichiers texte pour Python

#include "output.hpp"
#include "globals.hpp"

#include <iostream>
#include <iomanip>
#include <fstream>
#include <sstream>
#include <cstdio>
#include <cstring>
#include <cmath>
#include <cerrno>
#include <sys/stat.h>

// ─────────────────────────────────────────────────────────────────────────────
//  Variables globales
// ─────────────────────────────────────────────────────────────────────────────
std::vector<PvdEntry> pvd_entries;
DiagBuffer            diag_centroid;
DiagBuffer            diag_energy;
std::vector<char>     vtk_buf;
std::vector<char>     file_io_buf(1 << 20);   // 1 Mo de buffer I/O FILE*

// ─────────────────────────────────────────────────────────────────────────────
//  PVD — timeline ParaView
// ─────────────────────────────────────────────────────────────────────────────
static void write_pvd_file()
{
    char path[256];
    std::snprintf(path, sizeof(path), "%s/vtk/output.pvd", OUTPUT_DIR.c_str());
    std::ofstream pvd(path);
    pvd << "<?xml version=\"1.0\"?>\n"
        << "<VTKFile type=\"Collection\" version=\"0.1\""
        << " byte_order=\"LittleEndian\">\n"
        << "  <Collection>\n";
    for (const auto& e : pvd_entries)
        pvd << "    <DataSet timestep=\""
            << std::scientific << std::setprecision(8) << e.time
            << "\" group=\"\" part=\"0\" file=\"" << e.filename << "\"/>\n";
    pvd << "  </Collection>\n</VTKFile>\n";
}

void init_pvd()  { pvd_entries.clear(); write_pvd_file(); }
void close_pvd() { write_pvd_file(); }

void append_pvd(int fr, int counter, double dt_val)
{
    char name[64];
    std::snprintf(name, sizeof(name), "fr_%04d.vti", fr);
    pvd_entries.push_back({ counter * dt_val, std::string(name) });
    write_pvd_file();
}

// ─────────────────────────────────────────────────────────────────────────────
//  DiagBuffer
// ─────────────────────────────────────────────────────────────────────────────
void DiagBuffer::flush_to_disk()
{
    if (lines.empty()) return;
    FILE* fp = std::fopen(filepath.c_str(), "a");
    if (!fp) return;
    for (const auto& l : lines) std::fputs(l.c_str(), fp);
    std::fclose(fp);
    lines.clear();
}

void init_diag_buffers()
{
    diag_centroid.filepath = OUTPUT_DIR + "/coors_centroid.dat";
    diag_energy.filepath   = OUTPUT_DIR + "/energy.dat";
}

void flush_diag()
{
    diag_centroid.flush_to_disk();
    diag_energy.flush_to_disk();
}

// ─────────────────────────────────────────────────────────────────────────────
//  Primitives d'écriture binaire VTI (raw appended, little-endian)
// ─────────────────────────────────────────────────────────────────────────────

// Scalaire : header UInt32 (nbytes) + N valeurs double
static void vti_write_scalar(FILE* fp, const double* src, int N)
{
    const uint32_t nbytes = static_cast<uint32_t>(N) * sizeof(double);
    std::fwrite(&nbytes, sizeof(uint32_t), 1, fp);
    std::fwrite(src,     sizeof(double),   N, fp);
}

// Vecteur 2D → triplets (vx, vy, 0) entrelacés
static void vti_write_vector(FILE*         fp,
                              const double* vx,
                              const double* vy,
                              int           N)
{
    const uint32_t nbytes = static_cast<uint32_t>(N) * 3u * sizeof(double);
    if (vtk_buf.size() < sizeof(uint32_t) + nbytes)
        vtk_buf.resize(sizeof(uint32_t) + nbytes);

    *reinterpret_cast<uint32_t*>(vtk_buf.data()) = nbytes;
    double* dst = reinterpret_cast<double*>(vtk_buf.data() + sizeof(uint32_t));

    #pragma omp parallel for simd schedule(static)
    for (int k = 0; k < N; ++k) {
        dst[3*k]     = vx[k];
        dst[3*k + 1] = vy[k];
        dst[3*k + 2] = 0.0;
    }
    std::fwrite(vtk_buf.data(), 1, sizeof(uint32_t) + nbytes, fp);
}

// Tenseur symétrique 2D → triplets (c0, c1, c2) entrelacés
static void vti_write_tensor3(FILE*         fp,
                               const double* c0,
                               const double* c1,
                               const double* c2,
                               int           N)
{
    const uint32_t nbytes = static_cast<uint32_t>(N) * 3u * sizeof(double);
    if (vtk_buf.size() < sizeof(uint32_t) + nbytes)
        vtk_buf.resize(sizeof(uint32_t) + nbytes);

    *reinterpret_cast<uint32_t*>(vtk_buf.data()) = nbytes;
    double* dst = reinterpret_cast<double*>(vtk_buf.data() + sizeof(uint32_t));

    #pragma omp parallel for simd schedule(static)
    for (int k = 0; k < N; ++k) {
        dst[3*k]     = c0[k];
        dst[3*k + 1] = c1[k];
        dst[3*k + 2] = c2[k];
    }
    std::fwrite(vtk_buf.data(), 1, sizeof(uint32_t) + nbytes, fp);
}

// ─────────────────────────────────────────────────────────────────────────────
//  Diagnostics
// ─────────────────────────────────────────────────────────────────────────────

// Centroïde pondéré par phi (positions cell-centered)
static void calculate_centroid(double& x_c, double& y_c)
{
    double xloc = 0.0, yloc = 0.0, mass = 0.0;

    #pragma omp parallel for reduction(+:xloc, yloc, mass) schedule(static)
    for (int j = 0; j < NY; ++j)
    for (int i = 0; i < NX; ++i)
    {
        const int    idx = j * NX + i;
        const double m   = phi[idx];
        // x = (i + 0.5) * dx,  y = (j + 0.5) * dx
        double x, y; 
        node_to_phys(i,j,x,y); 
        //x = x + dx/2.0; 
        //y = y + dx/2.0; 
        xloc += x * m;
        yloc += y * m;
        mass += m;
    }

    x_c = (mass > 0.0) ? xloc / mass : 0.0;
    y_c = (mass > 0.0) ? yloc / mass : 0.0;
}

// Énergies cinétique et élastique (en unités physiques)
static void calculate_energy(double& Ek, double& Ep, double& Et)
{
    double Ek_loc = 0.0, Ep_loc = 0.0;

    #pragma omp parallel for reduction(+:Ek_loc, Ep_loc) schedule(static)
    for (int j = 0; j < NY; ++j)
    for (int i = 0; i < NX; ++i)
    {
        const int    idx     = j * NX + i;
        const double phi_loc = phi[idx];
        Ek_loc += 0.5 * rho[idx] * (ux[idx] * ux[idx] + uy[idx] * uy[idx]);
        Ep_loc += 0.5 * mu_lattice * phi_loc * (Bxx[idx] + Byy[idx] - 2.0);
    }

    // Conversion lattice → physique (E ~ ρ·u²·V, ρ en unités de rho_f)
    const double dx2dt2 = dx * dx * dx * dx / (dt * dt);
    Ek = Ek_loc * dx2dt2;
    Ep = Ep_loc * dx2dt2;
    Et = Ek + Ep;
}

// ─────────────────────────────────────────────────────────────────────────────
//  Création du sous-répertoire txt/ (une seule fois)
// ─────────────────────────────────────────────────────────────────────────────
static void ensure_txt_dir()
{
    static bool created = false;
    if (!created) {
        std::string dir = OUTPUT_DIR + "/txt";
        if (mkdir(dir.c_str(), 0777) != 0 && errno != EEXIST)
            std::fprintf(stderr, "Erreur mkdir %s\n", dir.c_str());
        created = true;
    }
}
// ─────────────────────────────────────────────────────────────────────────────
//  div(u) — divergence du champ de vitesse, 3 stencils, unités lattice (Δx=1)
//    (1) différences centrées ordre 2          : O(h²)
//    (2) différences centrées ordre 4          : O(h⁴)
//    (3) gradient isotrope D2Q9                : O(h²) en précision, isotrope à O(h⁴)
//  Bords : indices clampés (estimateur dégradé sur la 1ʳᵉ/2ᵉ rangée — diagnostic bulk).
//  Fichier : OUTPUT_DIR/div/div_u_%04d.dat
//    En-tête : fr NX NY
//    Lignes (row-major, j externe, i interne) : i j div2 div4 div_iso
// ─────────────────────────────────────────────────────────────────────────────
static void ensure_div_dir()
{
    static bool created = false;
    if (!created) {
        std::string dir = OUTPUT_DIR + "/div";
        if (mkdir(dir.c_str(), 0777) != 0 && errno != EEXIST)
            std::fprintf(stderr, "Erreur mkdir %s\n", dir.c_str());
        created = true;
    }
}

static void write_div_u(int fr)
{
    ensure_div_dir();

    auto CL = [](int v, int lo, int hi) { return v < lo ? lo : (v > hi ? hi : v); };
    auto UX = [&](int i, int j) -> double { return ux[CL(j,0,NY-1)*NX + CL(i,0,NX-1)]; };
    auto UY = [&](int i, int j) -> double { return uy[CL(j,0,NY-1)*NX + CL(i,0,NX-1)]; };

    std::vector<double> d2(NX*NY), d4(NX*NY), di(NX*NY);

    #pragma omp parallel for schedule(static)
    for (int j = 0; j < NY; ++j)
    for (int i = 0; i < NX; ++i)
    {
        const int idx = j*NX + i;

        // (1) centré ordre 2
        d2[idx] = 0.5*(UX(i+1,j) - UX(i-1,j))
                + 0.5*(UY(i,j+1) - UY(i,j-1));

        // (2) centré ordre 4
        d4[idx] = (-UX(i+2,j) + 8.0*UX(i+1,j) - 8.0*UX(i-1,j) + UX(i-2,j)) / 12.0
                + (-UY(i,j+2) + 8.0*UY(i,j+1) - 8.0*UY(i,j-1) + UY(i,j-2)) / 12.0;

        // (3) gradient isotrope D2Q9
        //   ∂x f = ⅓(f_E − f_W) + 1/12 (f_NE + f_SE − f_NW − f_SW)
        //   ∂y f = ⅓(f_N − f_S) + 1/12 (f_NE + f_NW − f_SE − f_SW)
        const double dxi = (1.0/3.0)*(UX(i+1,j) - UX(i-1,j))
                         + (1.0/12.0)*(UX(i+1,j+1) + UX(i+1,j-1) - UX(i-1,j+1) - UX(i-1,j-1));
        const double dyi = (1.0/3.0)*(UY(i,j+1) - UY(i,j-1))
                         + (1.0/12.0)*(UY(i+1,j+1) + UY(i-1,j+1) - UY(i+1,j-1) - UY(i-1,j-1));
        di[idx] = dxi + dyi;
    }

    char path[256];
    std::snprintf(path, sizeof(path), "%s/div/div_u_%04d.dat", OUTPUT_DIR.c_str(), fr);
    FILE* fp = std::fopen(path, "w");
    if (!fp) { std::fprintf(stderr, "Erreur : impossible d'écrire %s\n", path); return; }

    std::fprintf(fp, "%d %d %d\n", fr, NX, NY);
    for (int j = 0; j < NY; ++j)
    for (int i = 0; i < NX; ++i) {
        const int idx = j*NX + i;
        std::fprintf(fp, "%d %d %.15e %.15e %.15e\n", i, j, d2[idx], d4[idx], di[idx]);
    }
    std::fclose(fp);
}
// ─────────────────────────────────────────────────────────────────────────────
//  Progression : une ligne réécrite, calée sur le pas courant.
// ─────────────────────────────────────────────────────────────────────────────
void print_progress(int counter, int total_steps, double elapsed_time)
{
    const double f   = static_cast<double>(counter) / std::max(1, total_steps);
    const long   es  = static_cast<long>(elapsed_time);
    const long   rs  = (f > 0.0) ? static_cast<long>(elapsed_time*(1.0 - f)/f) : 0;
    const int    w   = 30, pos = static_cast<int>(w*f);
    std::string bar(pos, '=');  bar.resize(w, ' ');
    char line[160];
    std::snprintf(line, sizeof(line),
        "\r\033[K  [%s] %5.1f %%   t = %.4f / %.4g s   écoulé %ld:%02ld   restant %ld:%02ld",
        bar.c_str(), 100.0*f, counter*dt, t, es/60, es%60, rs/60, rs%60);
    std::cout << line << std::flush;
    if (counter == total_steps) std::cout << "\n";
}

// ─────────────────────────────────────────────────────────────────────────────
//  output() — écriture d'une frame
//
//  TOUS les nœuds [0, NX-1] × [0, NY-1] sont exportés (pas de ghost).
// ─────────────────────────────────────────────────────────────────────────────
void output(int fr, int counter, int /*total_steps*/, int total_outputs,
            double elapsed_time)
{
    // ── Fichier VTI (désactivable : clé cfg `vti_out 0`) ─────────────────
    if (vti_out) {
    // ── Taille du domaine (tout exporté, plus de tri ghost) ──────────────
    const int Nv = NX * NY;

    // ── Tailles des DataArrays (en octets, header UInt32 inclus) ─────────
    const uint32_t sc = 4u + static_cast<uint32_t>(Nv) *  8u;   // scalaire
    const uint32_t vc = 4u + static_cast<uint32_t>(Nv) * 24u;   // vecteur 3D

    // ── Offsets appended ─────────────────────────────────────────────────
    const uint32_t off_pressure = 0u;
    const uint32_t off_detB     = off_pressure + sc;
    const uint32_t off_phi      = off_detB     + sc;
    const uint32_t off_psi      = off_phi      + sc;   // psi = ln(phi/(1-phi))
    const uint32_t off_velocity = off_psi      + sc;
    const uint32_t off_sigma    = off_velocity + vc;
    const uint32_t off_B        = off_sigma    + vc;
    const uint32_t off_normal   = off_B        + vc;   // (nx, ny) MTHINC
    const uint32_t off_kappa    = off_normal   + vc;   // courbure moyenne κ
    const uint32_t off_phidiv   = off_kappa    + sc;   // φ·div(σ) parasite (vecteur)
    const uint32_t off_sgrad    = off_phidiv   + vc;   // σ·∇φ traction   (vecteur)
    const uint32_t off_damier   = off_sgrad    + vc;   // amplitude damier diagonal de F (vecteur)

    // ── Redimensionner vtk_buf pour le plus gros bloc (vecteur 3D) ───────
    if (vtk_buf.size() < static_cast<size_t>(sizeof(uint32_t) + Nv * 24u))
        vtk_buf.resize(sizeof(uint32_t) + Nv * 24u);

    // ── Fichier VTI ──────────────────────────────────────────────────────
    char filename[256];
    std::snprintf(filename, sizeof(filename),
                  "%s/vtk/fr_%04d.vti", OUTPUT_DIR.c_str(), fr);

    FILE* fp = std::fopen(filename, "wb");
    if (!fp) { std::fprintf(stderr, "Impossible d'ouvrir %s\n", filename); return; }
    std::setvbuf(fp, file_io_buf.data(), _IOFBF, file_io_buf.size());

    // ── Header VTK ────────────────────────────────────────────────────────
    //  Origin = position du premier nœud (i=0, j=0) en cell-centered = (0.5, 0.5)
    //  Spacing = (1, 1)  (lattice units)
    //  WholeExtent : 0 .. NX-1  (indices des nœuds)
    std::fprintf(fp,
        "<?xml version=\"1.0\"?>\n"
        "<VTKFile type=\"ImageData\" version=\"0.1\" byte_order=\"LittleEndian\">\n"
        "  <ImageData WholeExtent=\"0 %d 0 %d 0 0\"\n"
        "             Origin=\"%.8e %.8e 0.0\"\n"
        "             Spacing=\"%.8e %.8e 1.0\">\n"
        "    <Piece Extent=\"0 %d 0 %d 0 0\">\n"
        "      <PointData Scalars=\"pressure\" Vectors=\"velocity\">\n"
        "        <DataArray type=\"Float64\" Name=\"pressure\""
        " NumberOfComponents=\"1\" format=\"appended\" offset=\"%u\"/>\n"
        "        <DataArray type=\"Float64\" Name=\"det_B\""
        " NumberOfComponents=\"1\" format=\"appended\" offset=\"%u\"/>\n"
        "        <DataArray type=\"Float64\" Name=\"phi\""
        " NumberOfComponents=\"1\" format=\"appended\" offset=\"%u\"/>\n"
        "        <DataArray type=\"Float64\" Name=\"psi\""
        " NumberOfComponents=\"1\" format=\"appended\" offset=\"%u\"/>\n"
        "        <DataArray type=\"Float64\" Name=\"velocity\""
        " NumberOfComponents=\"3\" format=\"appended\" offset=\"%u\"/>\n"
        "        <DataArray type=\"Float64\" Name=\"sigma\""
        " NumberOfComponents=\"3\" format=\"appended\" offset=\"%u\"/>\n"
        "        <DataArray type=\"Float64\" Name=\"B\""
        " NumberOfComponents=\"3\" format=\"appended\" offset=\"%u\"/>\n"
        "        <DataArray type=\"Float64\" Name=\"normal\""
        " NumberOfComponents=\"3\" format=\"appended\" offset=\"%u\"/>\n"
        "        <DataArray type=\"Float64\" Name=\"curvature\""
        " NumberOfComponents=\"1\" format=\"appended\" offset=\"%u\"/>\n"
        "        <DataArray type=\"Float64\" Name=\"phi_div_sigma\""
        " NumberOfComponents=\"3\" format=\"appended\" offset=\"%u\"/>\n"
        "        <DataArray type=\"Float64\" Name=\"sigma_grad_phi\""
        " NumberOfComponents=\"3\" format=\"appended\" offset=\"%u\"/>\n"
        "        <DataArray type=\"Float64\" Name=\"F_damier\""
        " NumberOfComponents=\"3\" format=\"appended\" offset=\"%u\"/>\n"
        "      </PointData>\n"
        "    </Piece>\n"
        "  </ImageData>\n"
        "  <AppendedData encoding=\"raw\">_",
        NX - 1, NY - 1,
        0.0, 0.0,    // Origin : nœud (0,0) cell-centered → (0.5, 0.5) en lu
        1.0, 1.0,    // Spacing : 1 lu
        NX - 1, NY - 1,
        off_pressure, off_detB, off_phi, off_psi,
        off_velocity, off_sigma, off_B, off_normal, off_kappa,
        off_phidiv, off_sgrad, off_damier);

    // ── Scalaires : on peut écrire directement les tableaux globaux ──────
    //  Le layout en mémoire est déjà row-major (j externe, i interne)
    //  → memcpy équivalent à une copie complète, aucun tri nécessaire.
    // psi = ln(phi/(1-phi)) : logit (level-set lissée) de phi, clampé pour
    // éviter ±inf en φ→0/1 (avec eps=1e-6 → psi ∈ [-13.8, 13.8]).
    {
        constexpr double eps = 1e-6;
        #pragma omp parallel for schedule(static)
        for (int c = 0; c < Nv; ++c) {
            double p = phi[c];
            p = (p < eps) ? eps : (p > 1.0 - eps ? 1.0 - eps : p);
            psi[c] = std::log(p / (1.0 - p));
        }
    }

    vti_write_scalar(fp, pressure.data(), Nv);
    vti_write_scalar(fp, det_B.data(),    Nv);
    vti_write_scalar(fp, phi.data(),      Nv);
    vti_write_scalar(fp, psi.data(),      Nv);

    // ── Vecteur velocity ─────────────────────────────────────────────────
    vti_write_vector(fp, ux.data(), uy.data(), Nv);

    // ── Tenseur sigma (xx, xy, yy) ───────────────────────────────────────
    vti_write_tensor3(fp,
                       Fx.data(),
                       Fy.data(),
                       sigma_s_yy.data(),
                       Nv);

    // ── Tenseur B (Bxx, Bxy, Byy) ────────────────────────────────────────
    vti_write_tensor3(fp,
                       Bxx.data(),
                       Bxy.data(),
                       Byy.data(),
                       Nv);

    // ── Normales MTHINC (nx, ny) et courbure moyenne κ ───────────────────
    vti_write_vector(fp, vof_nx.data(), vof_ny.data(), Nv);
    vti_write_scalar(fp, vof_kappa.data(),             Nv);

    // ── Décomposition diagnostique de la force élastique ──────────────────
    //  F = ∇·(φσ) = φ·div(σ) + σ·∇φ ,  σ = μ·dev(B) (NON pondérée par φ).
    //    phi_div_sigma  = φ·∇·σ  → terme PARASITE (bulk de la jupe φ / reset)
    //    sigma_grad_phi = σ·∇φ   → traction d'interface LÉGITIME
    //  Stencils centrés O2 (Δx=1 lu) ; bords laissés à 0 (comme calculate_force).
    {
        static std::vector<double> pdx, pdy, sgx, sgy;
        if ((int)pdx.size() != Nv) {
            pdx.assign(Nv,0.0); pdy.assign(Nv,0.0); sgx.assign(Nv,0.0); sgy.assign(Nv,0.0);
        } else {
            std::fill(pdx.begin(),pdx.end(),0.0); std::fill(pdy.begin(),pdy.end(),0.0);
            std::fill(sgx.begin(),sgx.end(),0.0); std::fill(sgy.begin(),sgy.end(),0.0);
        }
        // σ = μ·dev(B) (déviateur, non pondéré) : σxx=½μ(Bxx−Byy), σyy=−σxx, σxy=μBxy
        auto Txx=[&](int c){ return mu_lattice*0.5*(Bxx[c]-Byy[c]); };
        auto Tyy=[&](int c){ return mu_lattice*0.5*(Byy[c]-Bxx[c]); };
        auto Txy=[&](int c){ return mu_lattice*Bxy[c]; };
        #pragma omp parallel for schedule(static)
        for (int j = 1; j < NY-1; ++j)
        for (int i = 1; i < NX-1; ++i) {
            const int c = j*NX + i, ip=c+1, im=c-1, jp=c+NX, jm=c-NX;
            // div(σ) centré O2 : (∂xσxx+∂yσxy , ∂xσxy+∂yσyy)
            const double divx = 0.5*(Txx(ip)-Txx(im)) + 0.5*(Txy(jp)-Txy(jm));
            const double divy = 0.5*(Txy(ip)-Txy(im)) + 0.5*(Tyy(jp)-Tyy(jm));
            pdx[c] = phi[c]*divx;
            pdy[c] = phi[c]*divy;
            // σ·∇φ : ∇φ centré O2
            const double dphidx = 0.5*(phi[ip]-phi[im]);
            const double dphidy = 0.5*(phi[jp]-phi[jm]);
            sgx[c] = Txx(c)*dphidx + Txy(c)*dphidy;
            sgy[c] = Txy(c)*dphidx + Tyy(c)*dphidy;
        }
        vti_write_vector(fp, pdx.data(), pdy.data(), Nv);   // phi_div_sigma (parasite)
        vti_write_vector(fp, sgx.data(), sgy.data(), Nv);   // sigma_grad_phi (traction)
    }

    // ── Champ "damier" : amplitude locale du mode Nyquist DIAGONAL de F ───
    //  c_xy = ¼(F[k] − F[k+1] − F[k+NX] + F[k+1+NX]) (Hadamard du bloc 2×2).
    //  |F_damier| = où le vrai 2Δx de la force se concentre (→ coin attendu) ;
    //  = 0 pour une force lisse OU des rayures 1D. Même ordre que diagnostic.hpp.
    {
        static std::vector<double> cdx, cdy;
        if ((int)cdx.size() != Nv) { cdx.assign(Nv,0.0); cdy.assign(Nv,0.0); }
        else { std::fill(cdx.begin(),cdx.end(),0.0); std::fill(cdy.begin(),cdy.end(),0.0); }
        #pragma omp parallel for schedule(static)
        for (int j = 1; j < NY-1; ++j)
        for (int i = 1; i < NX-1; ++i) {
            const int c = j*NX + i;
            cdx[c] = 0.25*(Fx[c] - Fx[c+1] - Fx[c+NX] + Fx[c+1+NX]);
            cdy[c] = 0.25*(Fy[c] - Fy[c+1] - Fy[c+NX] + Fy[c+1+NX]);
        }
        vti_write_vector(fp, cdx.data(), cdy.data(), Nv);   // F_damier
    }

    // ── Fin du fichier VTI ───────────────────────────────────────────────
    std::fprintf(fp, "\n  </AppendedData>\n</VTKFile>\n");
    std::fclose(fp);
    }   // vti_out
        /*
    // ──────────────────────────────────────────────────────────────────────
    //  Fichier texte pour Python (ux, uy, pressure, phi)
    // ──────────────────────────────────────────────────────────────────────
    {
        ensure_txt_dir();

        char txt_path[256];
        std::snprintf(txt_path, sizeof(txt_path),
                      "%s/txt/fr_%04d.txt", OUTPUT_DIR.c_str(), fr);
        FILE* ftxt = std::fopen(txt_path, "w");
        if (!ftxt) {
            std::fprintf(stderr, "Erreur : impossible d'écrire %s\n", txt_path);
        } else {
            // En-tête : frame, taille X, taille Y
            std::fprintf(ftxt, "%d %d %d\n", fr, NX, NY);

            // Parcours row-major (j externe, i interne)
            for (int j = 0; j < NY; ++j) {
                for (int i = 0; i < NX; ++i) {
                    const int idx = j * NX + i;
                    std::fprintf(ftxt, "%d %d %.15e %.15e %.15e %.15e\n",
                                 i, j,
                                 ux[idx], uy[idx],
                                 pressure[idx], phi[idx]);
                }
            }
            std::fclose(ftxt);
        }
    }
*/
    // ── PVD ──────────────────────────────────────────────────────────────
    //append_pvd(fr, counter, dt);
       
    // ── Diagnostics ──────────────────────────────────────────────────────
    double x_c = 0.0, y_c = 0.0;
    calculate_centroid(x_c, y_c);
    {
        char line[128];
        std::snprintf(line, sizeof(line), "%d %g %g %g\n",
        fr, counter * dt, x_c, y_c);
        diag_centroid.push(line);
    }
       
    double Ek = 0.0, Ep = 0.0, Et = 0.0;
    calculate_energy(Ek, Ep, Et);
    {
        char line[128];
        std::snprintf(line, sizeof(line), "%d %.10g %.10g %.10g %.10g\n",
                      fr, counter * dt, Ek, Ep, Et);
        diag_energy.push(line);
    }

    if (fr % DIAG_FLUSH_EVERY == 0 || fr == total_outputs - 1)
        flush_diag();
}