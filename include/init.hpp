#pragma once
// =============================================================================
//  init.hpp — Chargement de la configuration et initialisations
// =============================================================================

#include "globals.hpp"
#include <string>

bool load_cfg(const std::string& filename, bool skip_checks);
void print_simulation_parameters(const std::string& cfg_file);
void init_hydro();
void init_phi_vof();
