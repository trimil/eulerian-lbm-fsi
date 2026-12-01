#pragma once
// =============================================================================
//  obstacle_brinkman.hpp — Policy "pénalisation volumique de Brinkman"


#include "obstacle_types.hpp"
#include <cstdio>
#include <omp.h>

struct ObstacleBrinkman {
    static constexpr bool has_collision_modifier = true;
    static constexpr const char* name() { return "Brinkman (volume penalization)"; }

    static void initialize() {
        if (!is_obstacle) return;   // cas sans solide (Couette/ldc/TG) : no-op
        int n_solid = 0;
        for (int j = 0; j < NY; ++j)
        for (int i = 0; i < NX; ++i)
            if (is_inside_cylinder(i, j)) ++n_solid;
        std::printf("[Brinkman] %d solid nodes inside cylinder "
                    "(D_lat ≈ %.1f, eta=%.3e)\n",
                    n_solid, 2.0*obstacle_radius/dx, eta);
    }

    static void apply_after_stream() {
        
    }

   
    static inline double collision_chi(int c) {
        return is_inside_cylinder(c) ? 1.0 : 0.0;
    }

    static void get_force(double& Fx_lat, double& Fy_lat) {
        double Fxs = 0.0, Fys = 0.0;
        #pragma omp parallel for reduction(+:Fxs, Fys) schedule(static)
        for (int j = 1; j < NY - 1; ++j)
        for (int i = 1; i < NX - 1; ++i) {
            if (!is_inside_cylinder(i, j)) continue;
            const int c = idX(i, j);
            Fxs += rho[c] * ux[c] / eta;
            Fys += rho[c] * uy[c] / eta;
        }
        Fx_lat = Fxs;
        Fy_lat = Fys;
    }

    static inline bool is_solid(int c) {
        return is_inside_cylinder(c);
    }
};
