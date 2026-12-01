#pragma once
// =============================================================================
//  mm_diagnostics.hpp — Cohérence discrète masse (MTHINC) / momentum (LBM Liang)
//
//  Benchmark : translation uniforme U0 d'une goutte, domaine périodique,
//  F = 0. Solution exacte :
//      u ≡ U0,   q_LBM ≡ ρ_VOF U0.
//
//  Par cellule (Δx = Δt = 1 lu, |C| = 1) :
//      E_mm = q_LBM − ρ_VOF U0                                   (écart d'état)
//      R_mm = (q^{n+1} − q^n) − U0 (ρ^{n+1} − ρ^n)               (écart d'incrément)
//      div_u isotrope D2Q9 périodique, |u − U0|
//      F_ρ,f = ρ1 Q_f + (ρ2−ρ1) F_φ,f   (flux MTHINC réellement utilisés)
//      rho_budget_res = (ρ^{n+1} − ρ^n) + Σ_faces F_ρ,f           (≠ 0 si la mise à
//                       jour de φ n'est pas purement conservative, ex. phi_corr=3)
//
//  Fichiers (OUTPUT_DIR/) :
//      mm_norms.dat           une ligne par frame (colonnes nommées)
//      mm/meta.txt            NX NY rho_1 rho_2 U0x U0y ...
//      mm/fields.txt          noms des champs des cartes, dans l'ordre (B en fin de liste)
//      mm/frame_%04d.npy      float32, shape (nfields, NY, NX), toutes les
//                             mm_map_every frames + 1re et dernière
// =============================================================================

void mm_diag_init();
void mm_diag_output(int fr, int counter, int total_outputs);
void mm_diag_close();
