// =============================================================================
//  init.cpp — Chargement de la configuration et initialisations
// =============================================================================
#include "init.hpp"
#include <fstream>
#include <sstream>
#include <iostream>
#include <iomanip>
#include <cstdio>
#include <cstring>
#include <omp.h>
#include "thinc_mthinc_POLY.hpp"   // Hpoly : noyau de reconstruction POLY (phi_scheme 2/3)
static double sdf_capsule_horizontal(double x, double y,
                                     double x0, double x1,
                                     double y0, double y1)
{
    const double r  = 0.5*(y1-y0);      // rayon = demi-hauteur
    const double cy = 0.5*(y0+y1);

    const double xa = x0 + r;           // centre du disque gauche
    const double xb = x1 - r;           // centre du disque droit

    const double px = std::clamp(x, xa, xb);
    const double py = cy;

    const double dx = x - px;
    const double dy = y - py;

    return r - std::sqrt(dx*dx + dy*dy);
}
// SDF helpers
static double sdf_rectangle(double x, double y, double x0, double x1, double y0, double y1)
{
    double ddx = 0.0, ddy = 0.0;
    if      (x < x0) ddx = x0 - x;
    else if (x > x1) ddx = x  - x1;
    if      (y < y0) ddy = y0 - y;
    else if (y > y1) ddy = y  - y1;
    if (x >= x0 && x <= x1 && y >= y0 && y <= y1)
        return std::min({x-x0, x1-x, y-y0, y1-y});
    return -std::sqrt(ddx*ddx + ddy*ddy);
}

static double sdf_circle(double x, double y, double cx_, double cy_, double R)
{
    const double dx_ = x - cx_, dy_ = y - cy_;
    return R - std::sqrt(dx_*dx_ + dy_*dy_);
}

// =============================================================================
//  Chargement du fichier .cfg
// =============================================================================
bool load_cfg(const std::string& filename, bool skip_checks)
{
    std::ifstream file(filename);
    if (!file.is_open()) {
        std::cerr << "Cannot open: " << filename << "\n";
        return false;
    }

    double dx_target = 0.0;
    double dt_config = 0.0;

    std::string line;
    while (std::getline(file, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream iss(line);
        std::string key, value;
        if (!std::getline(iss, key, ' ')) continue;
        key.erase(0, key.find_first_not_of(" \t"));
        key.erase(key.find_last_not_of(" \t") + 1);
        std::getline(iss, value);
        // Nettoyer commentaire inline #
        const auto hash_pos = value.find('#');
        if (hash_pos != std::string::npos) value.erase(hash_pos);
        value.erase(0, value.find_first_not_of(" \t"));
        if (!value.empty())
            value.erase(value.find_last_not_of(" \t") + 1);

        if      (key=="niters")           N                 = std::stoi(value);
        else if (key=="nout")             NOUTPUT           = std::stoi(value);
        else if (key=="ndiag")            NDIAG             = std::stoi(value);
        else if (key=="t_out0")           t_out0            = std::stod(value);
        else if (key=="rho_f")            rho_f             = std::stod(value);
        else if (key=="nu_ph")            nu_phys           = std::stod(value);
        else if (key=="tau")              tau_p             = std::stod(value);
        else if (key=="Re")               Re                = std::stod(value);
        else if (key=="w")                w                 = std::stod(value);
        else if (key=="dx")               dx_target         = std::stod(value);
        else if (key=="dt")               dt_config         = std::stod(value);
        else if (key=="l")                l                 = std::stod(value);
        else if (key=="h")                h                 = std::stod(value);
        else if (key=="t")                t                 = std::stod(value);
        else if (key=="npart")            Npart             = std::stoi(value);
        else if (key=="particle_type")    particle_type     = std::stoi(value);
        else if (key=="rho_s")            rho_s             = std::stod(value);
        else if (key=="r")                r                 = std::stod(value);
        else if (key=="cx")               center_particle_x = std::stod(value);
        else if (key=="cy")               center_particle_y = std::stod(value);
        else if (key=="a")                a                 = std::stod(value);
        else if (key=="b")                b                 = std::stod(value);
        else if (key=="radius_obstacle")  obstacle_radius   = std::stod(value);
        else if (key=="cx_obstacle")      center_obstacle_x = std::stod(value);
        else if (key=="cy_obstacle")      center_obstacle_y = std::stod(value);
        else if (key=="mu_s")             mu_phys           = std::stod(value);
        else if (key=="u_max")            umax_phys         = std::stod(value);
        else if (key=="bc")               bc                = static_cast<BCType>(std::stoi(value));
        else if (key=="shear_t_stop")     shear_t_stop      = std::stod(value);
        else if (key=="shear_omega")      shear_omega       = std::stod(value);
        else if (key=="outlet_bc")        outlet_bc         = static_cast<OutletBC>(std::stoi(value));
        else if (key=="phi_seuil_sigma")  phi_seuil_sigma   = std::stod(value);
        else if (key=="phi_seuil_B")      phi_seuil_B       = std::stod(value);
        else if (key=="B_scheme")         B_scheme          = std::stoi(value);
        else if (key=="B_face_vel")       B_face_vel        = std::stoi(value);
        else if (key=="beta")             beta_mthinc       = std::stod(value);
        else if (key=="phi_scheme")       phi_scheme        = std::stoi(value);
        else if (key=="phi_corr")         phi_corr          = std::stoi(value);
        else if (key=="phi_corr_div")     phi_corr_div      = std::stoi(value);
        else if (key=="mthinc_face_vel") mthinc_face_vel = std::stoi(value);
        else if (key=="mthinc_quad")      mthinc_quad       = std::stoi(value);
        else if (key=="f_smooth")         f_smooth          = std::stoi(value);
        else if (key=="force_iso")        force_iso         = std::stoi(value);
        else if (key=="force_term_guo_order") force_term_guo_order = std::stoi(value);
        else if (key=="galilean_corr")    galilean_corr     = std::stoi(value);
        else if (key=="link_term")        link_term         = std::stoi(value);
        else if (key=="link_vel")         link_vel          = std::stoi(value);
        else if (key=="s_ghost")          s_ghost           = std::stod(value);
        else if (key=="link_div")         link_div          = std::stoi(value);
        else if (key=="reg_kinetic")      reg_kinetic       = std::stoi(value);
        else if (key=="lbm_model") {      // seul Liang-LC (0, ancienne valeur 2)
            const int m = std::stoi(value);
            if (m != 0 && m != 2) {
                std::fprintf(stderr, "Error: lbm_model=%d : seul le modèle Liang-LC (0) "
                                     "existe, le D2Q9 standard a été retiré.\n", m);
                return false;
            }
        }
        else if (key=="elastic_model")    elastic_model     = std::stoi(value);
        else if (key=="sigma_model")      sigma_model       = std::stoi(value);
        else if (key=="grad_L")           grad_L            = std::stoi(value);
        else if (key=="foot_extend")      foot_extend       = std::stoi(value);
        else if (key=="el_box")           el_box_cfg        = std::stoi(value);
        else if (key=="el_box_halo")      el_box_halo       = std::stoi(value);
        else if (key=="solid_method")     solid_method      = static_cast<SolidMethod>(std::stoi(value));
        else if (key=="force_method")     force_method      = static_cast<ForceMethod>(std::stoi(value));
        else if (key=="eta")              eta               = std::stod(value);
        else if (key=="x_min")            x_min             = std::stod(value);
        else if (key=="y_min")            y_min             = std::stod(value);
        else if (key=="rho_1")            rho_1             = std::stod(value);
        else if (key=="rho_2")            rho_2             = std::stod(value);
        else if (key=="U0x")              U0x               = std::stod(value);
        else if (key=="U0y")              U0y               = std::stod(value);
        else if (key=="acoustic_amp")     acoustic_amp      = std::stod(value);
        else if (key=="vti_out")          vti_out           = std::stoi(value);
        else if (key=="mm_map_every")     mm_map_every      = std::stoi(value);
        else if (key=="diag_B_bands")     diag_B_bands      = std::stoi(value);
        // Clés des anciens modèles hydro : seule la valeur du modèle conservé
        // (Liang-LC TRT) est acceptée, pour qu'un vieux .cfg échoue bruyamment.
        else if (key=="elastic_solver")   elastic_solver    = std::stoi(value);
        else if (key=="lbm_col" || key=="liang_transport"
              || key=="liang_cmt_variant") {
            const int want = key=="lbm_col" ? 1
                           : key=="liang_transport" ? 2 : 4;
            if (std::stoi(value) != want) {
                std::fprintf(stderr, "Error: %s=%s n'est plus supporté (seul le modèle "
                                     "Liang-LC TRT existe, %s=%d).\n",
                             key.c_str(), value.c_str(), key.c_str(), want);
                return false;
            }
        }
    }
    file.close();

    // Flag interne wy_corr lu par le sweep THINC-POLY (do_wy). La correction
    // utilisée est la dilatation BE/FE (phi_corr==3), qui n'active PAS wy_corr.
    wy_corr = (phi_corr == 1) ? 1 : 0;

    if (dx_target <= 0.0) {
        std::fprintf(stderr, "Error: dx (cible) doit être > 0.\n");
        return false;
    }
    if (l <= 0.0 || h <= 0.0) {
        std::fprintf(stderr, "Error: l et h doivent être > 0.\n");
        return false;
    }
    // ── Géométrie ────────────────────────────────────────────────────────────
    x_max = x_min + l;
    y_max = y_min + h;

    // ------------------------------------------------------------------------
    // Construction d'une grille STRICTEMENT isotrope.
    // On prend h comme référence car c'est généralement la plus petite dimension.
    //
    // Le dx demandé est une cible.
    // Le dx retenu est ajusté pour que NY soit entier.
    // Puis NX est calculé avec le même dx.
    //
    // Direction périodique (x : TG, bc 3, bc 4 ; y : TG, bc 4) : N nœuds
    // x_i = i·dx, i = 0..N−1, et dx = L/N, le nœud N−1 ayant pour voisin le
    // nœud 0 → période exactement L.
    // Sinon : N+1 nœuds de x = 0 à x = L (les parois sont des nœuds).
    // ------------------------------------------------------------------------
    const int  end_node_x = per_x() ? 0 : 1;     // nœud supplémentaire en x = L
    const int  end_node   = per_y() ? 0 : 1;     // nœud supplémentaire en y = h

    NY = static_cast<int>(std::round(h / dx_target)) + end_node;

    if (NY < 2) {
        std::fprintf(stderr, "Error: grille trop petite.\n");
        return false;
    }

    // dx unique imposé partout
    dx = h / static_cast<double>(NY - end_node);

    // nombre de points en x compatible avec ce dx
    NX = static_cast<int>(std::round(l / dx)) + end_node_x;

    if (NX < 2) {
        std::fprintf(stderr, "Error: grille trop petite.\n");
        return false;
    }

    lx  = NX - end_node_x;
    ly  = NY - end_node;
    NUM = NX * NY;

    // ------------------------------------------------------------------------
    // Domaine effectivement représenté
    // ------------------------------------------------------------------------

    const double l_effectif = (NX - end_node_x) * dx;
    const double h_effectif = (NY - end_node) * dx;

    // dx isotrope
    dx_x = dx;
    dx_y = dx;

    Cx = dx;

    // ------------------------------------------------------------------------
    // Diagnostics
    // ------------------------------------------------------------------------

    std::fprintf(stdout,
        "\n"
        "[Mesh]\n"
        "  dx_target = %.10e\n"
        "  dx_exact  = %.10e\n"
        "  NX x NY   = %d x %d\n"
        "  Lx exact  = %.10e (err = %.6f %%)\n"
        "  Ly exact  = %.10e (err = %.6f %%)\n",
        dx_target,
        dx,
        NX, NY,
        l_effectif,
        100.0 * (l_effectif - l) / l,
        h_effectif,
        100.0 * (h_effectif - h) / h
    );

    // ------------------------------------------------------------------------
    // On remplace les dimensions par celles réellement représentées.
    // Ainsi toutes les conversions physiques/lattice restent cohérentes.
    // ------------------------------------------------------------------------

    l = l_effectif;
    h = h_effectif;

    x_max = x_min + l;
    y_max = y_min + h;
    // ── Paramètres LBM (τ, ν, dt) ────────────────────────────────────────────
    if (tau_p > 0.0) {
        if (nu_phys <= 0.0) {
            std::fprintf(stderr, "Error: nu_phys doit être > 0.\n");
            return false;
        }
        dt = (tau_p - 0.5) * dx * dx / (3.0 * nu_phys);
    } else {
        if (dt_config <= 0.0) {
            std::fprintf(stderr, "Error: il faut fournir tau ou dt.\n");
            return false;
        }
        dt = dt_config;
        tau_p = 0.5 + 3.0 * nu_phys * dt / (dx * dx);
    }
    Ct = dt;
    nu_fluid = (tau_p - 0.5) / 3.0;
    tau_m    = LAMBDA_MAGIC / (tau_p - 0.5) + 0.5;
    lambda_p = 1.0 / tau_p;
    lambda_m = 1.0 / tau_m;

    // ── Conversions ──────────────────────────────────────────────────────────
    Cr  = rho_f;
    Cu  = Cx / Ct;
    Cn  = Cx * Cx / Ct;
    Cf  = Cr * Cx / (Ct * Ct);
    Cp  = Cr * Cu * Cu;
    C_v = Cu;
    
    // ── U_max ────────────────────────────────────────────────────────────────
    umax_lbm = (umax_phys != 0.0) ? u_phys_to_lat(umax_phys) : 0.0;
    if (umax_lbm == 0.0 && Re != 0.0) {
        const double L_lat = static_cast<double>(NY - 1);
        umax_lbm = Re * nu_fluid / L_lat;
        umax_phys = Re * nu_phys / h;
    }
    if (bc == BCType::POISEUILLE && obstacle_radius > 0.0) {
        // Turek-like : Re basé sur diamètre + facteur 1.5 (U_max = 1.5·U_mean)
        const double D_lat = 2.0 * obstacle_radius / dx;
        umax_phys = 1.5 * Re * nu_phys / (2.0 * obstacle_radius);
     
        umax_lbm  = 1.5 * Re * nu_fluid / D_lat;
    }
    if (bc == BCType::PERIODIC && umax_lbm == 0.0)
        umax_lbm = std::sqrt(U0x*U0x + U0y*U0y);      // translation uniforme [lu/ts]
    Ma = umax_lbm / std::sqrt(cs2);

    // ── Solide ───────────────────────────────────────────────────────────────
    if (a == b) {
        ball_radius         = a;
        ball_radius_lattice = len_to_lat(a);
    }
    obstacle_radius_lattice = len_to_lat(obstacle_radius);
    is_obstacle             = (obstacle_radius > 0.0) && (solid_method != SolidMethod::NONE);

    mu_lattice = mu_phys * Ct * Ct / (Cr * Cx * Cx);
    gravity    = gravity * Ct * Ct / Cx;

    // Durée : `t` (physique) prioritaire ; sinon `niters` (nombre de pas).
    if (t > 0.0) N = static_cast<int>(std::round(t / dt));
    else         t = N * dt;

    switch (bc) {
        case BCType::TAYLOR_GREEN: bc_type = "taylor-green";      break;
        case BCType::LID_DRIVEN:   bc_type = "lid-driven cavity"; break;
        case BCType::POISEUILLE:   bc_type = "poiseuille inlet";  break;
        case BCType::SHEAR:        bc_type = "shear (couette)";   break;
        case BCType::PERIODIC:     bc_type = "fully periodic";    break;
        default:
            std::fprintf(stderr, "Error: bc=%d invalide.\n", static_cast<int>(bc));
            return false;
    }

    // ── Modèle Liang-LC : périmètre validé ──────────────────────────────────
    // bc 3 : seul le cas des couches parallèles (parois oscillantes, couche
    // solide invariante en x) est branché. B, σ et F ne sont pas périodiques
    // en x : leurs colonnes de bord sont recopiées des colonnes intérieures
    // (cf. elastic.hpp), ce qui n'est exact que pour des champs invariants en x.
    if (bc == BCType::SHEAR && (shear_omega <= 0.0 || (elastic_solver && particle_type != 3))) {
        std::fprintf(stderr, "Error: bc=3 : couches parallèles seulement (shear_omega > 0, particle_type 3).\n");
        return false;
    }
    const bool periodic = (bc == BCType::PERIODIC || bc == BCType::TAYLOR_GREEN);
    if (is_obstacle && (periodic || solid_method != SolidMethod::BRINKMAN || eta <= 0.0)) {
        std::fprintf(stderr, "Error: obstacle : canal (bc 1/2), solid_method 0 (Brinkman) et eta > 0.\n");
        return false;
    }
    if (link_vel != 0 && link_vel != 1) {
        std::fprintf(stderr, "Error: link_vel doit valoir 0 ou 1.\n");
        std::exit(1);
    }
    if (s_ghost != 1.0 && reg_kinetic != 3) {
        std::fprintf(stderr, "Error: s_ghost ≠ 1 n'est implémenté que pour reg_kinetic 3 (MRT).\n");
        std::exit(1);
    }
    if (!(s_ghost > 0.0 && s_ghost < 2.0)) {
        std::fprintf(stderr, "Error: s_ghost doit être dans ]0, 2[.\n");
        std::exit(1);
    }
    if (mthinc_face_vel != 0 && mthinc_face_vel != 1) {
        std::fprintf(stderr, "Error: mthinc_face_vel doit valoir 0 ou 1.\n");
        return false;
    }
    if (sigma_model < 0 || sigma_model > 2) {
        std::fprintf(stderr, "Error: sigma_model vaut 0 (dev B), 1 (B − I) ou 2 (dev B̄ isochore).\n");
        return false;
    }
    if (grad_L < -1 || grad_L > 1) {
        std::fprintf(stderr, "Error: grad_L vaut -1 (auto = force_iso), 0 (CD2) ou 1 (E4).\n");
        return false;
    }
    if (phi_corr != 0 && phi_corr != 3) {
        std::fprintf(stderr, "Error: le modèle Liang-LC exige phi_corr 0 (forme flux) ou 3 "
                             "(dilatation BE/FE).\n");
        return false;
    }
    if (force_term_guo_order != 1 && force_term_guo_order != 2) {
        std::fprintf(stderr, "Error: force_term_guo_order vaut 1 (Guo ordre 1) ou 2 (Guo ordre 2).\n");
        return false;
    }
    if (periodic && el_box_cfg == 1) {
        std::fprintf(stderr, "Error: pas de boîte active (el_box 1) en domaine périodique.\n");
        return false;
    }
    if (rho_1 <= 0.0 || rho_2 <= 0.0) {
        std::fprintf(stderr, "Error: rho_1 et rho_2 doivent être > 0.\n");
        return false;
    }

    // Vérif outlet
    if (bc == BCType::POISEUILLE) {
        const int oi = static_cast<int>(outlet_bc);
        if (oi != 1 && oi != 3) {
            std::fprintf(stderr, "Error: outlet_bc=%d : sorties disponibles : 1 (Neumann), "
                                 "3 (extrapolation, p = 0).\n", oi);
            return false;
        }
    }

    dt1_shear = (mu_phys > 0.0) ? std::sqrt(rho_s / mu_phys) * dx
                                : std::numeric_limits<double>::infinity();
    if (dt > dt1_shear && !skip_checks) {
        std::fprintf(stderr,
            "Error: dt=%g > shear wave limit dt1=%g. Use -m to bypass.\n",
            dt, dt1_shear);
        return false;
    }

    return true;
}
// =============================================================================
//  print_simulation_parameters  —  affichage unifié des paramètres
//
//  Améliorations vs version précédente :
//    - Palette ANSI plus douce (couleurs atténuées, moins de gras agressif)
//    - Affichage CONDITIONNEL selon le type de BC :
//        * Outlet BC, U_mean, diagnostics de canal  →  POISEUILLE uniquement
//        * Taylor-Green / Lid-Driven = domaine fermé → "pas de sortie"
//    - Sections cohérentes, alignement régulier, séparateurs légers
// =============================================================================
void print_simulation_parameters(const std::string& cfg_file)
{
    using std::cout;
    using std::string;

    // Le canal (entrée/sortie) n'a de sens que pour Poiseuille.
    // TG et LDC sont des domaines fermés (parois ou périodiques) : pas d'outlet.
    const bool is_channel = (bc == BCType::POISEUILLE);
        
    // ── Palette ANSI adoucie ───────────────────────────────────────────────
    const string CY = "\033[36m";     // cyan doux    — titres de section
    const string GR = "\033[32m";     // vert doux    — OK
    const string YL = "\033[33m";     // jaune doux   — avertissement
    const string BL = "\033[34m";     // bleu doux    — bannière
    const string GY = "\033[90m";     // gris         — unités / notes
    const string DIM= "\033[2m";      // atténué      — séparateurs
    const string RS = "\033[0m";      // reset

    // ── Gabarit de colonnes ────────────────────────────────────────────────
    constexpr int NW = 44, SW = 18, VW = 30;
    constexpr int TW = NW + SW + VW;

    // ── Helpers d'affichage ─────────────────────────────────────────────────
    // Largeur d'affichage réelle d'une chaîne UTF-8 : on compte les "code points"
    // visibles, pas les octets. Les octets de continuation UTF-8 valent 10xxxxxx
    // (0x80–0xBF) et ne comptent pas comme un nouveau caractère.
    auto disp_width = [](const string& s) -> int {
        int w = 0;
        for (unsigned char ch : s)
            if ((ch & 0xC0) != 0x80) ++w;   // ignore les octets de continuation
        return w;
    };
    // Padding à droite jusqu'à une largeur d'affichage donnée (accent-safe).
    auto padr = [&](const string& s, int width) -> string {
        const int pad = width - disp_width(s);
        return pad > 0 ? s + string(pad, ' ') : s;
    };
    // Padding à gauche (pour les symboles alignés à droite).
    auto padl = [&](const string& s, int width) -> string {
        const int pad = width - disp_width(s);
        return pad > 0 ? string(pad, ' ') + s : s;
    };

    auto hline = [&](char c = '-') {
        cout << DIM << string(TW, c) << RS << '\n';
    };

    auto fmt = [&](double v, int prec) {
        std::ostringstream o; o << std::fixed << std::setprecision(prec) << v;
        return o.str();
    };

    // Ligne "nom │ symbole │ valeur"  (padding accent-safe)
    auto row = [&](const string& name, const string& sym, const string& val) {
        cout << "  " << padr(name, NW)
             << GY << "│ " << RS << padl(sym, SW - 2)
             << GY << " │ " << RS << val << '\n';
    };

    // Valeur flottante + unité
    auto rowf = [&](const string& name, const string& sym,
                    double val, const string& unit, int prec = 4) {
        string s = fmt(val, prec);
        if (!unit.empty()) s += "  " + GY + "[" + unit + "]" + RS;
        row(name, sym, s);
    };

    // Deux valeurs (physique / lattice)
    auto rowfl = [&](const string& name, const string& sym,
                     double vp, const string& up,
                     double vl, const string& ul, int prec = 4) {
        string s = fmt(vp, prec) + "  " + GY + "[" + up + "]" + RS
                 + GY + "  /  " + RS
                 + fmt(vl, prec) + "  " + GY + "[" + ul + "]" + RS;
        row(name, sym, s);
    };

    // Ligne booléenne ✓ / ✗
    auto rowb = [&](const string& name, const string& sym,
                    bool ok, const string& ok_msg, const string& ko_msg) {
        row(name, sym, ok ? GR + "✓ " + ok_msg + RS
                          : YL + "✗ " + ko_msg + RS);
    };

    // En-tête de section
    auto section = [&](const string& title) {
        cout << '\n' << CY << "  ▸ " << title << RS << '\n';
        hline();
    };

    // Sous-titre léger à l'intérieur d'une section
    auto subtitle = [&](const string& title) {
        cout << GY << "    " << title << RS << '\n';
    };

    // ── Bannière ────────────────────────────────────────────────────────────
    cout << '\n';
    hline('=');
    cout << "  " << BL << "PARAMÈTRES DE SIMULATION" << RS
         << "  —  LBM D2Q9 TRT\n";
    cout << "  " << GY << "Configuration : " << cfg_file << RS << '\n';
    cout << "  " << GY << "Cas           : " << bc_type << RS << '\n';
    hline('=');

    // =========================================================================
    //  [1]  DOMAINE & TEMPS
    // =========================================================================
    section("Domaine & temps");

    row  ("Maillage (nœuds)", "NX × NY",
          std::to_string(NX) + " × " + std::to_string(NY)
          + "  " + GY + "(" + std::to_string(NX * NY) + " nœuds)" + RS);
    rowfl("Pas d'espace",     "dx", dx, "m",  dx,  "lu");
    rowfl("Pas de temps",     "dt", dt, "s",  1.0, "lu/ts");
    rowf ("Longueur domaine", "l",  l,  "m");
    rowf ("Hauteur domaine",  "h",  h,  "m");
    rowf ("Temps physique",   "T",  t,  "s");
    row  ("Nombre de pas",    "N",
          std::to_string(N) + "  " + GY + "[ts]" + RS);
    row  ("Sorties VTK",      "NOUTPUT",
          std::to_string(NOUTPUT) + "  " + GY
          + "(Δ = " + std::to_string(NOUTPUT > 1 ? N / (NOUTPUT - 1) : 0)
          + " ts)" + RS);
    row  ("Diagnostics (cons. + Lagr.)", "ndiag",
          std::to_string(NDIAG) + "  " + GY
          + "(Δ = " + std::to_string(std::max(1, N / std::max(1, NDIAG))) + " ts)" + RS);
    
    // =========================================================================
    //  [2]  FLUIDE / LBM
    // =========================================================================
    section("Fluide / LBM");
    rowfl("Viscosité cinématique", "nu",    nu_phys, "m²/s",  nu_fluid, "lu²/ts", 6);
    rowfl("Densité fluide",        "rho_f", rho_f,   "kg/m³", rho_f,    "lu",     4);
    rowfl("Vitesse max",           "U_max", umax_phys, "m/s", umax_lbm, "lu/ts",  6);

    // U_mean : seulement pertinent pour un écoulement de canal (profil parabolique)
    if (is_channel)
        rowf("Vitesse moyenne", "U_mean", umax_phys * 2.0 / 3.0, "m/s", 6);

    rowf ("Relaxation τ+", "tau_p", tau_p, "lu", 4);
    rowf ("Relaxation τ-", "tau_m", tau_m, "lu", 4);
    rowf ("Reynolds",      "Re",    Re,    "—",  2);
    rowf ("Mach",          "Ma",    Ma,    "—",  4);

    // Facteurs de conversion
    subtitle("Facteurs de conversion");
    rowf("Cx (longueur)",  "Cx = dx",     Cx, "m/lu",       8);
    rowf("Ct (temps)",     "Ct = dt",     Ct, "s/ts",       8);
    rowf("Cu (vitesse)",   "Cu = Cx/Ct",  Cu, "m·ts/(lu·s)",8);
    rowf("Cr (densité)",   "Cr = rho_f",  Cr, "kg/lu³",     4);
    rowf("Cp (pression)",  "Cp = Cr·Cu²", Cp, "Pa/lu",      6);
    rowf("Cf (force surf.)","Cf = Cr·Cu²",Cf, "N/m²/lu",    6);

    // Conditions aux limites
    subtitle("Conditions aux limites");
    row("Type de BC", "bc", bc_type);

    if (is_channel) {
        string outlet_name;
        switch (outlet_bc) {
            case OutletBC::PRESSURE: outlet_name = "Zou-He pression imposée"; break;
            case OutletBC::NEUMANN:  outlet_name = "Neumann (∂u/∂x = 0)";     break;
            case OutletBC::ORLANSKI: outlet_name = "Orlanski (convectif)";    break;
            case OutletBC::MODE_EXTRAP: outlet_name = "Extrapolation";    break;
            case OutletBC::DO_NOTHING: outlet_name = "Do Nothing (sigma.n=0)";    break;
            default:                 outlet_name = "inconnu";                 break;
        }
        row("Entrée",  "inlet",  "profil de Poiseuille imposé");
        row("Sortie",  "outlet", outlet_name);
    } else {
        // TG / LDC : domaine fermé, aucune condition de sortie
        row("Sortie", "outlet",
            GY + "— sans objet (domaine fermé)" + RS);
    }
    subtitle("Modèle LBM");
    row ("Modèle",            "—", "Liang 2018 link-consistent (LC), ρ(φ) MTHINC");
    row ("Collision",         "—", rho_1 == rho_2 ? "TRT" : "TRT + régularisation cinétique Liang");
    row ("Régularisation cinétique", "reg_kinetic",
         reg_kinetic == 3 ? (s_ghost == 1.0 ? "MRT, S = diag(s_ν,0,0,0,s_ν,s_ν,1,1,1), forçage I − S/2" : "MRT, S = diag(s_ν,0,0,0,s_ν,s_ν,1,s_g,s_g), s_g = s_ghost, forçage I − S/2") : reg_kinetic == 2 ? "R_ρ (toujours)" : reg_kinetic ? "R_ρ (si ρ1 ≠ ρ2)" : "DÉSACTIVÉE (test)");
    row ("Terme de lien", "link_term",
         link_term ? "différence exacte sur le lien" : "ABLATION : Taylor ordre 2 (forme continue)");
    row ("Vitesse de lien", "link_vel",
         link_vel ? "diagonales : maille 2×2 pondérée masse" : "deux points pondérée masse");
    row ("Correction galiléenne", "galilean_corr",
         galilean_corr == 2 ? "projection du mode pression (d_h + N_ρ)"
         : galilean_corr ? "projection du mode pression (d_h)" : "DÉSACTIVÉE (d_h = 0)");
    rowf("Densité phase 0 (φ=0)", "rho_1", rho_1, "lu", 4);
    rowf("Densité phase 1 (φ=1)", "rho_2", rho_2, "lu", 4);
    rowf("Translation U0x",       "U0x",   U0x,   "lu/ts", 5);
    rowf("Translation U0y",       "U0y",   U0y,   "lu/ts", 5);
    row ("Couplage élastique",    "elastic_solver",
         elastic_solver ? "B/σ/F actifs" : "off (transport de φ seul)");
    
    // =========================================================================
    //  [3]  OBSTACLE   (uniquement si présent — typiquement canal Poiseuille)
    // =========================================================================
    if (is_obstacle) {
        section("Obstacle");

        string method_name;
        switch (solid_method) {
            case SolidMethod::BRINKMAN:   method_name = "Brinkman (pénalisation volumique)"; break;
            case SolidMethod::BOUNCEBACK: method_name = "Bounce-Back (halfway)";             break;
            case SolidMethod::BOUZIDI:    method_name = "Bouzidi (IBB quadratique)";         break;
            default:                      method_name = "none";                              break;
        }
        string force_name;
        switch (force_method) {
            case ForceMethod::BRINKMAN_VOLUME:   force_name = "Intégrale volumique (Brinkman)"; break;
            case ForceMethod::MOMENTUM_EXCHANGE: force_name = "Échange de qté de mouvement (MEX)"; break;
            default:                             force_name = "none"; break;
        }

        row  ("Méthode solide",        "solid_method", method_name);
        row  ("Méthode force (Cd/Cl)", "force_method", force_name);
        rowfl("Rayon obstacle",        "R",
              obstacle_radius,         "m",
              obstacle_radius_lattice, "lu", 4);
        rowfl("Centre obstacle",       "cx, cy",
              center_obstacle_x,       "m",
              center_obstacle_y,       "m",  4);

        const double D_lat = 2.0 * obstacle_radius_lattice;
        rowf("Diamètre (lattice)",    "D_lat", D_lat, "lu", 2);
        rowf("Paramètre Brinkman η",  "eta",   eta,   "lu", 4);

        // Dénominateur Cd/Cl : sens uniquement avec écoulement de canal établi
        if (is_channel) {
            const double U_mean_lbm = (2.0 / 3.0) * umax_lbm;
            const double denom_lat  = rho_f * D_lat * U_mean_lbm * U_mean_lbm;
            rowf("Dénominateur Cd/Cl", "ρ·D·U²", denom_lat, "lu", 6);
        }
    }

    // =========================================================================
    //  [4]  SOLIDE ÉLASTIQUE   (uniquement si activé)
    // =========================================================================
    if (Npart > 0 && particle_type >= 0) {
        section("Solide élastique");

        string ptype_name;
        switch (particle_type) {
            case 0:  ptype_name = "disque / sphère";  break;
            case 1:  ptype_name = "ellipse";          break;
            case 2:  ptype_name = "polygone convexe"; break;
            case 3:  ptype_name = "couche |y − cy| < b/2 (invariante en x)"; break;
            default: ptype_name = "inconnu (" + std::to_string(particle_type) + ")"; break;
        }
        row  ("Type de particule",    "particle_type", ptype_name);
        row  ("Nombre de particules", "Npart",         std::to_string(Npart));

        rowfl("Densité solide", "rho_s", rho_s, "kg/m³", rho_s / Cr,    "lu", 4);
        rowfl("Rayon",          "r",     r,     "m",     len_to_lat(r), "lu", 6);
        rowfl("Demi-axe a",     "a",     a,     "m",     len_to_lat(a), "lu", 6);
        rowfl("Demi-axe b",     "b",     b,     "m",     len_to_lat(b), "lu", 6);
        rowf ("Centre x",       "cx_part", center_particle_x, "m", 4);
        rowf ("Centre y",       "cy_part", center_particle_y, "m", 4);

        subtitle("Rhéologie");
        rowfl("Viscosité dynamique",   "mu_s",        mu_phys, "Pa·s", mu_lattice, "lu", 6);
        rowfl("Module de cisaillement","G (= mu_s)",  mu_phys, "Pa",   mu_lattice, "lu", 6);

        const double cs_phys = (rho_s > 0.0 && mu_phys > 0.0)
                             ? std::sqrt(mu_phys / rho_s) : 0.0;
        const double cs_lat  = cs_phys * Ct / Cx;
        rowfl("Vitesse onde cisaillement", "c_s = √(G/ρ_s)",
              cs_phys, "m/s", cs_lat, "lu/ts", 6);

        rowf("Limite dt onde cis.", "dt1_shear", dt1_shear, "s", 8);
        rowb("dt ≤ dt1_shear", "dt / dt1", dt <= dt1_shear,
             "stable (onde cisaillement)",
             "INSTABLE — utiliser -m pour forcer");
    }

    // =========================================================================
    //  [5]  THINC / VOF   (paramètres de reconstruction d'interface)
    // =========================================================================
    section("THINC / VOF");

    rowf("Raideur β (tanh/poly)", "beta",  beta_mthinc, "—", 4);
    row ("Advection φ",         "phi_scheme", "THINC-POLY (φ)");
    row ("Correction advection φ", "phi_corr",
         phi_corr == 0 ? "aucune (forme flux conservative)"
                       : "dilatation BE/FE implicite/explicite (POLY)");
    row ("Vitesses de face MTHINC", "mthinc_face_vel",
         mthinc_face_vel == 1 ? "E4 (FCT si phi_corr=3, phi_corr_div=0)" : "moyenne deux points");
    row ("Surface MTHINC",      "mthinc_quad",
         mthinc_quad == 1 ? "quadratique (courbure)" : "plane (linéaire)");
    rowf("Seuil interface (B)", "phi_seuil_B", phi_seuil_B, "—", 4);

    // ── Schéma de transport/intégration de B ─────────────────────────────────
    row("Schéma / intégrateur B", "B_scheme", "AB2 (Adams-Bashforth 2 advectif)");
    row("Étalement IB des forces", "f_smooth",
        f_smooth > 0 ? std::to_string(f_smooth) + " passe(s) 1-2-1" : (GY + "off" + RS));
    row("Calcul F = ∇·σ", "force_iso",
        force_iso == 1 ? "isotrope E4 (D2Q9)" : "centré O2");
    {
        const bool l_iso = (grad_L < 0) ? (force_iso == 1) : (grad_L == 1);
        row("∇u du transport de B", "grad_L",
            std::string(l_iso ? "isotrope E4 (D2Q9)" : "centré O2")
            + (grad_L < 0 ? " (auto = force_iso)" : ""));
    }
    if (elastic_model == 0)
        row("Contrainte néo-hookéenne", "sigma_model",
            sigma_model == 1 ? "σ = φG(B − I)"
          : sigma_model == 2 ? "σ = φG(B̄ − ½tr B̄ I), B̄ = B/√det B"
                             : "σ = φG(B − ½tr B I)");
    row("Forçage de Guo", "force_term_guo_order",
        force_term_guo_order == 1 ? "ordre 1 (c·F, sans u·F dans p)"
                                  : "ordre 2 (Hermite, u·F dans p)");
    row("Pied rigide étendu", "foot_extend",
        foot_extend > 0 ? std::to_string(foot_extend) + " cellule(s)" : (GY + "off" + RS));
    // =========================================================================
    //  [6]  STABILITÉ
    // =========================================================================
    section("Stabilité");

    rowb("τ+ > 0.5  (viscosité positive)", "tau_p",
         tau_p > 0.5,
         "τ+ = " + fmt(tau_p, 4),
         "τ+ ≤ 0.5 → instable");

    rowb("Ma ≤ 0.3  (faible compressibilité)", "Ma",
         Ma <= 0.3,
         "Ma = " + fmt(Ma, 4),
         "Ma > 0.3 → effets compressibles");

    rowb("CFL ≤ 1", "CFL",
         (umax_lbm * dt / dx) <= 1.0,
         "CFL = " + fmt(umax_lbm * dt / dx, 4),
         "CFL > 1 → instabilité advective");

    rowb("λ_m ∈ (0, 2)  (TRT magic param.)", "lambda_m",
         lambda_m > 0.0 && lambda_m < 2.0,
         "λ_m = " + fmt(lambda_m, 4),
         "λ_m hors (0,2) → instable");

    // ── Pied de page ──────────────────────────────────────────────────────
    cout << '\n';
    hline('=');
    cout << "  " << BL << "Simulation prête" << RS
         << GY << "  —  " << N << " pas  —  "
         << NX << "×" << NY << " nœuds" << RS << '\n';
    hline('=');
    cout << '\n';
}
// =============================================================================
//  Initialisation des champs hydrodynamiques
// =============================================================================
void init_hydro()
{
    pressure.assign(NUM, 0.0);          // jauge de Liang : p0 = 0
    rho.assign(NUM, rho_f);
    ux.assign(NUM, (bc == BCType::PERIODIC) ? U0x : 0.0);   // translation uniforme
    uy.assign(NUM, (bc == BCType::PERIODIC) ? U0y : 0.0);
    fx.assign(NUM, 0.0); fy.assign(NUM, 0.0);
    Fx.assign(NUM, 0.0); Fy.assign(NUM, 0.0);

    if (bc == BCType::PERIODIC && acoustic_amp != 0.0) {
        // Onde acoustique stationnaire : p = A cos(kx), u = 0. Solution linéaire
        // p = A cos(kx) cos(c_a k t), énergie cinétique ∝ sin²(c_a k t).
        const double k = 2.0 * M_PI / (NX * dx_x);
        #pragma omp parallel for schedule(static)
        for (int j = 0; j < NY; ++j)
        for (int i = 0; i < NX; ++i)
            pressure[j*NX + i] = acoustic_amp * std::cos(k * x_phys(i));
    }

    if (bc == BCType::TAYLOR_GREEN) {
        // Périodique sur NX nœuds (nœud NX−1 voisin du nœud 0) : période NX·dx.
        // Domaine carré requis (champ à divergence nulle si kx = ky).
        // Pression de Liang (écart à p0) : p = ρ1 U²/4 [cos 2kx x + cos 2ky y].
        // Test galiléen : U0x, U0y [lu/ts] = vitesse uniforme superposée (la
        // pression est invariante), et le motif est centré sur le disque
        // (cx, cy). U0 = 0 et disque au centre (défaut) : cas de référence.
        // B et F ne sont pas périodiques (cf. elastic.hpp) : le solide ne doit
        // pas atteindre le bord du domaine pendant le run.
        const double kx = 2.0 * M_PI / (NX * dx_x);
        const double ky = 2.0 * M_PI / (NY * dx_y);
        const double U  = 2.0 * M_PI * umax_lbm;
        #pragma omp parallel for schedule(static)
        for (int j = 0; j < NY; ++j)
        for (int i = 0; i < NX; ++i) {
            const int c = j * NX + i;
            const double x = x_phys(i) - (center_particle_x - 0.5 * NX * dx_x);
            const double y = y_phys(j) - (center_particle_y - 0.5 * NY * dx_y);
            ux[c] = U0x + U * std::sin(kx*x) * std::cos(ky*y);
            uy[c] = U0y - U * std::cos(kx*x) * std::sin(ky*y);
            pressure[c] = 0.25 * rho_1 * U * U
                        * (std::cos(2.0*kx*x) + std::cos(2.0*ky*y));
        }
    }

}

// =============================================================================
//  Initialisation du VOF élastique (phi). Conservé pour usage futur.
// =============================================================================
void init_phi_vof()
{
    auto sdf = [&](double x, double y) -> double {
        if (particle_type == 3)                       // couche solide d'épaisseur b (> 0 dedans)
            return b/2.0 - std::abs(y - center_particle_y);
        if (bc == BCType::TAYLOR_GREEN || bc == BCType::LID_DRIVEN
            || bc == BCType::SHEAR || bc == BCType::PERIODIC)
            return sdf_circle(x, y, center_particle_x, center_particle_y,
                              ball_radius);
                              
        return sdf_rectangle(x, y,
                             center_obstacle_x ,
                             center_obstacle_x + obstacle_radius + a,
                             center_obstacle_y - b/2.0,
                             center_obstacle_y + b/2.0);
    };
        
    phi.assign(NUM, 0.0);
    // Le profil sous-maille de φ doit être COHÉRENT avec le noyau de reconstruction
    // du schéma de transport (cf. elastic::update_phi) : sinon le 1er sweep
    // « redresse » le profil et injecte une perturbation parasite à t=0.
    //   THINC-POLY : φ = H(β·s/dx)  (Heaviside polynomial, support compact).
    #pragma omp parallel for schedule(static)
    for (int j = 0; j < NY; ++j)
    for (int i = 0; i < NX; ++i) {

        const double x = x_phys(i) ; // +dx_y/2.0;
        const double y = y_phys(j) ; //+dx_y/2.0;
        const double s = beta_mthinc * sdf(x, y) / dx_y;   // distance signée normalisée
        phi[j*NX + i] = thinc_mthinc_poly_detail::Hpoly(s);
    }

}
