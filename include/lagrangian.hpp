// =============================================================================
//  lagrangian.hpp — Suivi Lagrangien (RK2 point-milieu)
//
//  Convention (cohérente avec globals.hpp) :
//    • Position physique du nœud (i,j) : x = i·dx,  y = j·dx
//    • Indice lattice d'un point physique (x_p, y_p) :
//          i_lat = x_p / dx    j_lat = y_p / dx
//    • Pas de décalage (Zou-He sur le nœud, pas bounce-back demi-pas)
//    • La vitesse ux/uy est en [lu/ts] → un pas de temps avance i_lat de ux
// =============================================================================
#pragma once
#include <vector>
#include <string>
#include <cstdio>

struct TracerPoint {
    int    id;
    double x_lat;    // position courante en indice lattice réel  i_lat = x/dx
    double y_lat;    // position courante en indice lattice réel  j_lat = y/dx
    double x0_phys;  // position initiale physique [m]  (pour info)
    double y0_phys;
    double phi0;     // valeur de phi à l'init — cible du ré-ancrage matériel
};

class LagrangianTracker {
public:
    void init(const std::vector<std::pair<double,double>>& phys_coords,
              int save_every);
    void step(int counter);
    void save(int counter);
    void close();

private:
    void track_tip(int counter);   // pointe du drapeau depuis le contour phi=0.5

    std::vector<TracerPoint> tracers_;
    int   save_every_ = 1;
    FILE* fp_         = nullptr;
    FILE* fp_tip_     = nullptr;
};

extern LagrangianTracker lagrangian_tracker;