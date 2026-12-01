#pragma once


/// Initialise le module : calcule V0 (volume de référence à t=0), ouvre le
/// fichier de sortie.  À appeler UNE SEULE FOIS après init_phi_vof().
void conservation_init();

/// Calcule et enregistre toutes les grandeurs de conservation au pas `counter`.
/// À appeler à chaque pas (ou tous les N pas via le flag every).
void conservation_step(int counter, int every = 1);

/// Flush final + fermeture du fichier.
void conservation_close();
