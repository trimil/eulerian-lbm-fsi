// =============================================================================
//  main.cpp — Driver LBM D2Q9-TRT, modèle Liang-LC + MTHINC

#include <iostream>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <cstdlib>
#include <cmath>
#include <algorithm>
#include <filesystem>
#include <random>
#include <omp.h>

#include "globals.hpp"
#include "init.hpp"
#include "boundary.hpp"
#include "lbm_core.hpp"
#include "liang_consistent_mthinc.hpp"
#include "diagnostic.hpp"
#include "profiler.hpp"
#include "output.hpp"
#include "lagrangian.hpp"
#include "solid_mask.hpp"
#include "conservation.hpp"
#include "mm_diagnostics.hpp"
#include "arnoldi.hpp"
// Policy d'obstacle (header-only) : pénalisation volumique Brinkman.
#include "obstacle_brinkman.hpp"
namespace fs = std::filesystem;

// =============================================================================
//  Boucle principale, templatée sur la policy d'obstacle
// =============================================================================
template<class Obstacle>
int run_simulation()
{
    //  Initialisations 
    init_hydro();
    init_phi_vof(); 
    init_lbm();
    if (is_obstacle) {
        std::cout << "[Main] Obstacle method: " << Obstacle::name() << "\n";
    } else {
        std::cout << "[Main] No obstacle.\n";
    }
    
    Obstacle::initialize();
    
    solid_mask_init();
    // Boîte active élastique : confine les solveurs φ/B/σ/F au voisinage du
    
    el_box_enabled = (el_box_cfg < 0) ? is_obstacle : (el_box_cfg != 0);
    if (const char* e = std::getenv("EL_BOX")) el_box_enabled = (std::atoi(e) != 0);
    if (const char* e = std::getenv("EL_BOX_HALO")) el_box_halo = std::atoi(e);
    std::cout << "[Main] Boîte active élastique : "
              << (el_box_enabled ? "ON" : "OFF")
              << " (halo=" << el_box_halo << ")\n";
    // [TEST] SEED_DAMIER=a : ajoute a·(−1)^i à u_x (mode k=(π,0)) puis remet
    // g à l'équilibre. Diagnostic de l'instabilité en damier, sans effet sinon.
    if (const char* e = std::getenv("SEED_DAMIER")) {
        const double amp = std::atof(e);
        for (int c = 0; c < NUM; ++c) {
            ux[c] += ((c % NX) % 2 ? -amp : amp);
            qx_lbm[c] = rho[c]*ux[c];  qx_prev[c] = qx_lbm[c];
            for (int k = 0; k < NPOP; ++k)
                f[c*NPOP+k] = f2[c*NPOP+k] = feq_liang(k, pressure[c], rho[c], ux[c], uy[c]);
        }
        std::cout << "[TEST] damier injecté, amplitude " << amp << "\n";
    }
    // [TEST] SEED_NOISE=a : bruit gaussien d'écart-type a [lu/ts] sur u_x et u_y
    // (graine fixe), puis g à l'équilibre. Étude de stabilité de l'état de base.
    if (const char* e = std::getenv("SEED_NOISE")) {
        const double amp = std::atof(e);
        std::mt19937_64 rng(2026); std::normal_distribution<double> nd(0.0, amp);
        for (int c = 0; c < NUM; ++c) {
            ux[c] += nd(rng);  uy[c] += nd(rng);
            qx_lbm[c] = rho[c]*ux[c];  qy_lbm[c] = rho[c]*uy[c];
            qx_prev[c] = qx_lbm[c];    qy_prev[c] = qy_lbm[c];
            for (int k = 0; k < NPOP; ++k)
                f[c*NPOP+k] = f2[c*NPOP+k] = feq_liang(k, pressure[c], rho[c], ux[c], uy[c]);
        }
        std::cout << "[TEST] bruit injecté sur u, écart-type " << amp << "\n";
    }
    init_pvd();
    diag_init();
    conservation_init(); 
    init_diag_buffers(); 
    mm_diag_init();// diagnostics masse–momentum
    // ∇u dans le transport de B : MÊME stencil que F=∇·σ (force_iso) →
    //   force_iso==1 : isotrope E4 (D2Q9) ; force_iso==0 : centré ordre 2.
    //   grad_L (≥ 0) force le choix : 0 = CD2, 1 = E4.
    const bool l_iso = (grad_L < 0) ? (force_iso != 0) : (grad_L == 1);
    muscl_set_grad_method(l_iso ? GRAD_ISO_E4 : GRAD_CD2);
    //muscl_set_grad_method(GRAD_CD2);
    
    // Points Lagrangiens
    const std::vector<std::pair<double,double>> tracer_coords = {
        { center_obstacle_x + obstacle_radius + a - 0.5*dx,   center_obstacle_y },
        { center_obstacle_x + obstacle_radius + a - 1.0*dx,   center_obstacle_y },
        { center_obstacle_x + obstacle_radius + a - 2.0*dx,   center_obstacle_y },
        { center_obstacle_x + obstacle_radius + a - 4.0*dx,   center_obstacle_y },
        { center_obstacle_x + obstacle_radius + a - 6.0*dx,   center_obstacle_y },
        { center_obstacle_x + obstacle_radius + a - 8.0*dx,   center_obstacle_y }

    };
    const int diag_every = std::max(1, N/std::max(1, NDIAG));   // conservation + Lagrangien
    lagrangian_tracker.init(tracer_coords, diag_every);

    // Couches parallèles (bc 3, shear_omega > 0) : profils x-moyennés sur la
    // dernière période, NPROF+1 instants équirépartis ; écart à l'invariance en x.
    const bool layers = (bc == BCType::SHEAR && shear_omega > 0.0);
    constexpr int NPROF = 20;
    FILE* fp_prof = nullptr;
    int   kprof = 0;
    double xdev = 0.0;                                   // max_ij |u_x(i,j) − u_x(0,j)| [lu]
    auto prof_step = [&](int k) {
        const double P = 2.0*M_PI/shear_omega;
        return std::min(N, static_cast<int>(std::llround((t - P + k*P/NPROF) / dt)));
    };
    if (layers) {
        fp_prof = fopen((OUTPUT_DIR + "/layers_profile.dat").c_str(), "w");
        if (fp_prof)
            fprintf(fp_prof, "# couches parallèles : omega=%.10e U=%.10e rho_1=%.10e rho_2=%.10e"
                    " nu=%.10e G=%.10e b=%.10e cy=%.10e h=%.10e beta=%.6f dx=%.10e\n"
                    "# blocs : '# t' puis  y[m]  ux[m/s]  uy[m/s]  phi  Bxy\n",
                    shear_omega, umax_phys, rho_1, rho_2, nu_phys, mu_phys, b,
                    center_particle_y, h, beta_mthinc, dx);
    }
    auto write_profile = [&](int counter) {
        for (int j = 0; j < NY; ++j)
        for (int i = 1; i < NX; ++i)
            xdev = std::max(xdev, std::abs(ux[j*NX+i] - ux[j*NX]));
        if (!fp_prof) return;
        fprintf(fp_prof, "# t %.12e %d\n", counter*dt, counter);
        for (int j = 0; j < NY; ++j) {
            double u = 0.0, v = 0.0, p = 0.0, bxy = 0.0;
            for (int i = 0; i < NX; ++i) {
                const int c = j*NX + i;
                u += ux[c]; v += uy[c]; p += phi[c]; bxy += Bxy[c];
            }
            fprintf(fp_prof, "%.10e %.12e %.12e %.10e %.10e\n", y_phys(j),
                    u/NX*C_v, v/NX*C_v, p/NX, bxy/NX);
        }
    };
    // ── Boucle temporelle ────────────────────────────────────────────────────
    Profiler prof;
    auto t0 = std::chrono::high_resolution_clock::now();
    // ≥ 1 : plus d'images que de pas ne doit pas donner counter % 0
    skip_out = (NOUTPUT > 1) ? std::max(1, N / (NOUTPUT - 1)) : N + 1;
    // Image fr au pas round(fr·N/(NOUTPUT−1)) : réparties sur toute la durée,
    // la dernière au pas N (un pas fixe skip_out tronquait la fin du run).
    // t_out0 > 0 : image 0 à t = 0, images 1..NOUTPUT−1 sur [t_out0, t] (zoom
    // temporel, ex. déclenchement d'une instabilité). t_out0 = 0 : inchangé.
    const int n_out0 = std::clamp(static_cast<int>(std::llround(t_out0 / dt)), 0, N);
    auto frame_step = [&](int k) {
        if (n_out0 == 0 || k == 0)
            return static_cast<int>(std::llround(static_cast<double>(k) * N / (NOUTPUT - 1)));
        return n_out0 + static_cast<int>(std::llround(static_cast<double>(k - 1) * (N - n_out0)
                                                      / std::max(1, NOUTPUT - 2)));
    };
    int fr = 0;
    const int prog_every = std::max(1, N/1000);                 // barre : pas de 0,1 %
    // Première sortie (t=0)
    { double _t0 = omp_get_wtime();
      mm_diag_output(fr, 0, NOUTPUT);
      output(fr++, 0, N, NOUTPUT, 0.0);
      prof.output_t += omp_get_wtime() - _t0; }
    // [ARNOLDI] spectre du propagateur au pas n0 (env ARNOLDI="n0,K,m,i0,i1,j0,j1")
    int arn_n0 = -1;
    if (const char* e = std::getenv("ARNOLDI")) arn_n0 = std::atoi(e);
    for (int counter = 1; counter <= N; ++counter)
    {
        if (counter == arn_n0) arnoldi::run(counter);
        // MTHINC + collision TRT + stream/BC + élastique + fermeture (pas entier
        // compté dans « collide » du profiler).
        TIME_IT(prof.collide, liang_consistent_advance(counter, &prof));
        
        // Sorties périodiques
        conservation_step(counter, diag_every);
        lagrangian_tracker.step(counter);
        while (layers && kprof <= NPROF && counter == prof_step(kprof)) {
            write_profile(counter);
            ++kprof;
        }
        if (counter % prog_every == 0 || counter == N) {
            std::chrono::duration<double> el = std::chrono::high_resolution_clock::now() - t0;
            print_progress(counter, N, el.count());
        }
        if (NOUTPUT > 1 && fr < NOUTPUT && counter >= frame_step(fr)) {
            double _t0 = omp_get_wtime();
            auto tc = std::chrono::high_resolution_clock::now();
            std::chrono::duration<double> el = tc - t0;
            liang_output_pressure_swap(true);   // p = p* − d_h
            mm_diag_output(fr, counter, NOUTPUT);
            output(fr++, counter, N, NOUTPUT, el.count());
            diag_drag_cylinder<Obstacle>(counter, counter * dt);   // Cd, Cl (no-op sans obstacle)
            liang_output_pressure_swap(false);  // retour à p*
            prof.output_t += omp_get_wtime() - _t0;
        }
    }
    
    if (fp_prof) {
        fclose(fp_prof);
        std::cout << "[couches] " << kprof << " profils, max|u_x(i,j) − u_x(0,j)| = "
                  << xdev*C_v << " m/s\n";
    }
    close_pvd();
    diag_close();
    conservation_close();
    mm_diag_close();
    flush_diag(); 
    auto t1 = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double> el = t1 - t0;
    const long ts = static_cast<long>(el.count());

    std::cout << "\n════════════════════════════════════════\n"
              << " SIMULATION TERMINÉE !\n"
              << "════════════════════════════════════════\n"
              << "  Temps wall : " << ts/60 << "m" << ts%60 << "s\n"
              << "  Fichiers   : " << fr << "/" << NOUTPUT << "\n"
              << "  Maillage   : " << NX << "×" << NY << " = " << NX*NY << " nœuds\n"
              << "  Pas        : " << N << "\n";
    prof.print(N, NX, NY);
    return 0;
}
// =============================================================================
int main(int argc, char* argv[])
{
    if (argc != 2 && (argc != 3 || std::strcmp(argv[1], "-m") != 0)) {
        std::cerr << "Usage: " << argv[0] << " [-m] <cfg>\n"
                  << "  -m  bypass stability checks\n";
        return 1;
    }
    const std::string filename    = argv[argc-1];
    const bool        skip_checks = (argc == 3 && std::strcmp(argv[1], "-m") == 0);
    fs::path cfg_path(filename);
    OUTPUT_DIR = "results/output_" + cfg_path.stem().string();
    fs::create_directories(OUTPUT_DIR);
    fs::create_directories(OUTPUT_DIR + "/vtk");
    fs::create_directories(OUTPUT_DIR + "/txt");
    std::cout << "Sorties dans : " << OUTPUT_DIR << "\n";
    { FILE* fp=fopen((OUTPUT_DIR+"/coors_centroid.dat").c_str(),"w");
      if(fp){ fprintf(fp,"# fr time x_c y_c\n"); fclose(fp); } }
    { FILE* fp=fopen((OUTPUT_DIR+"/energy.dat").c_str(),"w");
      if(fp){ fprintf(fp,"# fr time Ek Ep Et\n"); fclose(fp); } }
    if (!load_cfg(filename, skip_checks)) {
        std::cerr << "Error loading '" << filename << "'\n";
        return 1;
    }
    print_simulation_parameters(filename);
    
    if (solid_method != SolidMethod::BRINKMAN
        && solid_method != SolidMethod::NONE) {
        std::cerr << "[ERROR] solid_method non supporté (seuls NONE=-1 et "
                     "BRINKMAN=0 sont compilés).\n";
        return 1;
    }
    return run_simulation<ObstacleBrinkman>();
}
