#pragma once
// =============================================================================
//  profiler.hpp — Profilage wall-clock par phase
// =============================================================================
#include <omp.h>

struct Profiler {
    double macro    = 0.0;
    double collide  = 0.0;
    double stream_t = 0.0;
    double obstacle = 0.0;   // bounce-back / Bouzidi
    double bc_t     = 0.0;
    double elastic  = 0.0;
    double el_phi   = 0.0;   // [prof] sous-temps : update_phi
    double el_B     = 0.0;   // [prof] sous-temps : update_B
    double el_sf    = 0.0;   // [prof] sous-temps : sigma + force
    double output_t = 0.0;
    // Détail du pas Liang-LC (inclus dans `collide`), cf. liang_consistent_advance
    double s_box = 0.0, s_mthinc = 0.0, s_coll = 0.0, s_bc = 0.0, s_close = 0.0,
           s_proj = 0.0, s_B = 0.0, s_sigma = 0.0, s_force = 0.0;

    void print(int N, int NX, int NY) const;
};

#define TIME_IT(dest, expr) do {            \
    double _t0 = omp_get_wtime();           \
    (expr);                                 \
    (dest) += omp_get_wtime() - _t0;        \
} while (0)
