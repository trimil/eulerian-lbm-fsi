// =============================================================================
//  lagrangian.cpp — Suivi Lagrangien (RK2 point-milieu)
//
//  Convention (cohérente avec globals.hpp) :
//  ─────────────────────────────────────────────────────────────────────────
//  Nœud (i,j)  ↔  position physique  x = i·dx,  y = j·dx
//
//  Indice lattice réel d'un point physique (x_p, y_p) :
//      i_lat = x_p / dx    ∈ [0, NX-1]
//      j_lat = y_p / dx    ∈ [0, NY-1]
//
//  Retour vers le physique :
//      x_p = i_lat · dx
//      y_p = j_lat · dx
//
//  Avancement RK2 (point-milieu) :
//      ux/uy en [lu/ts] → un pas temporel avance i_lat de ux (sans dt)
//      k1 = u(x^n)
//      k2 = u(x^n + 0.5·k1)
//      x^{n+1} = x^n + k2
//
//  Domaine fluide valide : i_lat ∈ [1, NX-2], j_lat ∈ [1, NY-2]
//  (les nœuds 0 et NX-1/NY-1 sont les parois Zou-He)
// =============================================================================
#include "lagrangian.hpp"
#include "globals.hpp"

#include <iostream>
#include <cmath>
#include <algorithm>

LagrangianTracker lagrangian_tracker;

// ─────────────────────────────────────────────────────────────────────────────
void LagrangianTracker::init(
        const std::vector<std::pair<double,double>>& phys_coords,
        int save_every)
{
    save_every_ = save_every;
    tracers_.clear();

    for (int k = 0; k < static_cast<int>(phys_coords.size()); ++k) {
        TracerPoint p;
        p.id      = k;
        p.x0_phys = phys_coords[k].first;
        p.y0_phys = phys_coords[k].second;
        //phys_to_lat(p.x_lat, p.y_lat, p.x0_phys, p.y0_phys);
        p.x_lat = p.x0_phys / dx_x;
        p.y_lat = p.y0_phys / dx_y;
        // Cible d'ancrage : phi à l'init, plafonné sous 1 pour que le
        // ré-ancrage reste actif même pour un marqueur au cœur du solide
        p.phi0  = std::min(interp_bilinear(phi, p.x_lat, p.y_lat), 0.95);
        tracers_.push_back(p);
    }
    const std::string tip_path = OUTPUT_DIR + "/flag_tip.dat";
    fp_tip_ = fopen(tip_path.c_str(), "w");
    if (fp_tip_) {
        fprintf(fp_tip_,
            "# Pointe du drapeau — estimateur géométrique par colonnes (barycentre des colonnes partielles)\n"
            "# Biaisé vers l'axe quand la pointe tourne : point A matériel = traceur 0 de lagrangian.dat\n"
            "# step  time[s]  x_tip[m]  y_tip[m]\n");
    }

    const std::string path = OUTPUT_DIR + "/lagrangian.dat";
    fp_ = fopen(path.c_str(), "w");
    if (fp_) {
        fprintf(fp_,
            "# Suivi Lagrangien — %d traceurs, tous les %d pas\n"
            "# Convention : x_phys = i_lat * dx,  y_phys = j_lat * dx\n"
            "# step  time[s]  id  x[m]  y[m]  ux[m/s]  uy[m/s]"
            "  phi  in_solid  i_lat  j_lat\n",
            static_cast<int>(tracers_.size()), save_every_);
    }

    std::cout << "LagrangianTracker : " << tracers_.size()
              << " traceurs initialisés, sauvegarde tous les "
              << save_every_ << " pas\n";

    for (const auto& p : tracers_) {
        if (p.x_lat < 1.0 || p.x_lat > NX - 2 ||
            p.y_lat < 1.0 || p.y_lat > NY - 2) {
            std::cerr << "[LagrangianTracker] AVERTISSEMENT : traceur " << p.id
                      << " hors domaine fluide"
                      << " (i_lat=" << p.x_lat
                      << ", j_lat=" << p.y_lat << ")"
                      << " — domaine fluide : i∈[1,"<<NX-2<<"], j∈[1,"<<NY-2<<"]\n";
        }
    }
}
// ─────────────────────────────────────────────────────────────────────────────
void LagrangianTracker::step(int counter)
{
    for (auto& p : tracers_) {
        // Vitesse interpolée en BICUBIQUE : l'erreur bilinéaire O(Δx²·∂²u)
        // est systématique et se rectifie au fil des oscillations → dérive
        // séculaire (~3e-6 cellule/pas observée sur turek_fsi3).
        // Étage 1 : vitesse au point courant (coordonnées lattice)
        const double k1x = interp_bicubic(ux, p.x_lat, p.y_lat);
        const double k1y = interp_bicubic(uy, p.x_lat, p.y_lat);

        // Étage 2 : vitesse au point prédit (milieu de pas)
        const double x_mid = p.x_lat + 0.5 * k1x;
        const double y_mid = p.y_lat + 0.5 * k1y;
        const double k2x   = interp_bicubic(ux, x_mid, y_mid);
        const double k2y   = interp_bicubic(uy, x_mid, y_mid);
        // Mise à jour
        p.x_lat += k2x;
        p.y_lat += k2y;

        // ── Ré-ancrage matériel sur phi ──────────────────────────────────
        // Un traceur passif accumule l'erreur d'interpolation et finit par
        // fuir hors du solide diffus, où l'écoulement moyen l'emporte
        // (dérive horizontale). Correction : si phi(x) < phi0, on projette
        // le marqueur vers l'intérieur le long de ∇phi (Newton amorti),
        // déplacement plafonné à 0.2 cellule par itération.
        for (int it = 0; it < 3; ++it) {
            const double phic = interp_bilinear(phi, p.x_lat, p.y_lat);
            const double dphi = p.phi0 - phic;
            if (dphi <= 0.0) break;   // marqueur toujours dans le solide
            const double h  = 0.5;
            const double gx = (interp_bilinear(phi, p.x_lat + h, p.y_lat)
                             - interp_bilinear(phi, p.x_lat - h, p.y_lat)) / (2.0*h);
            const double gy = (interp_bilinear(phi, p.x_lat, p.y_lat + h)
                             - interp_bilinear(phi, p.x_lat, p.y_lat - h)) / (2.0*h);
            const double g2 = gx*gx + gy*gy;
            if (g2 < 1e-12) break;    // gradient nul : rien à projeter
            double sx = dphi * gx / g2;
            double sy = dphi * gy / g2;
            const double s = std::sqrt(sx*sx + sy*sy);
            const double smax = 0.2;
            if (s > smax) { sx *= smax/s; sy *= smax/s; }
            p.x_lat += sx;
            p.y_lat += sy;
        }

        // Clamp dans le domaine fluide (hors parois)
        p.x_lat = std::max(1.0, std::min(static_cast<double>(NX - 2), p.x_lat));
        p.y_lat = std::max(1.0, std::min(static_cast<double>(NY - 2), p.y_lat));
    }
    if (counter % save_every_ == 0) {
        if (fp_) save(counter);
        track_tip(counter);
    }
}

// ─────────────────────────────────────────────────────────────────────────────
void LagrangianTracker::save(int counter)
{
    const double time_phys = counter * dt;

    for (const auto& p : tracers_) {
        // Retour vers le physique : x_p = i_lat * dx
        double x_phys, y_phys; 
        node_to_phys(p.x_lat, p.y_lat, x_phys, y_phys); 
        x_phys = p.x_lat * dx_x;
        y_phys = p.y_lat * dx_y;
        // Vitesse physique [m/s]
        const double vx = interp_bicubic(ux, p.x_lat, p.y_lat) * C_v;
        const double vy = interp_bicubic(uy, p.x_lat, p.y_lat) * C_v;
        // VOF et détection solide
        const double phi_loc  = interp_bilinear(phi, p.x_lat, p.y_lat);
        const int    in_solid = (phi_loc >= phi_seuil) ? 1 : 0;

        fprintf(fp_,
            "%d  %.8e  %d  %.8e  %.8e  %.8e  %.8e  %.6f  %d  %.6f  %.6f\n",
            counter, time_phys,
            p.id,
            x_phys, y_phys,
            vx, vy,
            phi_loc, in_solid,
            p.x_lat, p.y_lat);
    }

    if (counter % (save_every_ * 50) == 0)
        fflush(fp_);
}


void LagrangianTracker::track_tip(int counter)
{
    if (!fp_tip_) return;

    const double m_nom = b / dx_y;       // épaisseur nominale [cellules]
    static std::vector<double> mcol, ymid;
    if ((int)mcol.size() != NX) { mcol.resize(NX); ymid.resize(NX); }

    for (int i = 1; i < NX - 1; ++i) {
        double m = 0.0, my = 0.0;
        for (int j = 1; j < NY - 1; ++j) {
            const double p = phi[j*NX + i];
            m  += p;
            my += p * j;
        }
        mcol[i] = m;
        ymid[i] = (m > 1e-12) ? my / m : 0.0;
    }

    // Dernière colonne pleine
    int i0 = -1;
    for (int i = NX - 2; i >= 1; --i)
        if (mcol[i] >= 0.8 * m_nom) { i0 = i; break; }
    if (i0 < 0) return;                  // pas de solide trouvé

    // Cap : colonnes partielles au-delà de i0
    double frac = 0.0, mcap = 0.0, ycap = 0.0;
    for (int i = i0 + 1; i < NX - 1; ++i) {
        frac += mcol[i] / m_nom;
        mcap += mcol[i];
        ycap += mcol[i] * ymid[i];
    }
    const double x_tip = static_cast<double>(i0) + frac;
    const double y_tip = (mcap > 1e-12) ? ycap / mcap : ymid[i0];

    fprintf(fp_tip_, "%d  %.8e  %.8e  %.8e\n",
            counter, counter * dt, x_tip * dx_x, y_tip * dx_y);
    if (counter % (save_every_ * 50) == 0)
        fflush(fp_tip_);
}

// ─────────────────────────────────────────────────────────────────────────────
void LagrangianTracker::close()
{
    if (fp_)     { fflush(fp_);     fclose(fp_);     fp_     = nullptr; }
    if (fp_tip_) { fflush(fp_tip_); fclose(fp_tip_); fp_tip_ = nullptr; }
}