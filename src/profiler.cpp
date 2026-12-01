// =============================================================================
//  profiler.cpp — Affichage du profilage en fin de simulation
// =============================================================================
#include "profiler.hpp"
#include <cstdio>
#include <string>
#include <algorithm>

static std::string repeat_(const char* s, int n) {
    std::string out;
    for (int i = 0; i < n; ++i) out += s;
    return out;
}

void Profiler::print(int N_, int NX_, int NY_) const
{
    const double lbm   = macro + collide + stream_t + bc_t + obstacle;
    const double total = lbm + elastic + output_t;
    auto pct = [&](double t) -> double {
        return (total > 0.0) ? 100.0 * t / total : 0.0;
    };

    constexpr int W = 70;
    constexpr const char* PU = "\033[1;35m";
    constexpr const char* GR = "\033[1;32m";
    constexpr const char* YL = "\033[1;33m";
    constexpr const char* CY = "\033[1;36m";
    constexpr const char* GY = "\033[0;90m";
    constexpr const char* RS = "\033[0m";
    constexpr const char* FULL  = "█";
    constexpr const char* HLINE = "═";
    constexpr const char* MLINE = "─";

    auto bar = [&](double frac, int width = 30) -> std::string {
        const int n = std::max(0, std::min(width,
                      static_cast<int>(frac*width + 0.5)));
        return repeat_(FULL, n) + std::string(width - n, ' ');
    };

    auto row = [&](const char* color, const char* name, double t) {
        printf("%s%-28s%s  %8.4f s  %9.2f %%   %s%s%s\n",
               color, name, RS, t, pct(t), GY,
               bar(total > 0.0 ? t/total : 0.0).c_str(), RS);
    };

    printf("\n%s\n", repeat_(HLINE, W).c_str());
    printf("%sPROFILING (wall-clock, OpenMP)%s\n", PU, RS);
    printf("  Grid %d x %d = %d nodes | %d steps\n", NX_, NY_, NX_*NY_, N_);
    printf("%s\n", repeat_(HLINE, W).c_str());

    printf("%s[LBM]%s\n", GR, RS);
    row(GR, "  Macroscopic",    macro);
    row(GR, "  Pas Liang-LC (total)", collide);
    if (s_coll > 0.0) {
        row(GR, "    A  boîte active",      s_box);
        row(GR, "    A  MTHINC (prédict.)", s_mthinc);
        row(GR, "    B  collision+stream",  s_coll);
        row(GR, "    C  BC",                s_bc);
        row(GR, "    E  fermeture u,p",     s_close);
        row(GR, "    E' projection gal.",   s_proj);
        row(GR, "    F  update_B",          s_B);
        row(GR, "    F  update_sigma",      s_sigma);
        row(GR, "    F  calculate_force",   s_force);
    }
    row(GR, "  Stream",         stream_t);
    row(GR, "  Obstacle BC",    obstacle);
    row(GR, "  Wall BC",        bc_t);

    if (elastic > 0.0) {
        printf("%s[Elastic / VOF]%s\n", YL, RS);
        row(YL, "  Total elastic", elastic);
        row(YL, "    update_phi", el_phi);
        row(YL, "    update_B",   el_B);
        row(YL, "    sigma+force", el_sf);
    }

    printf("%s[Misc]%s\n", CY, RS);
    row(CY, "  Output", output_t);

    printf("%s\n", repeat_(MLINE, W).c_str());
    printf("%s%-28s%s  %8.4f s  (100.00 %%)\n", PU, "TOTAL", RS, total);
    printf("%-28s  %8.4f s  %9.2f %%\n", "  -> LBM", lbm, pct(lbm));

    const double mlups = 1.0e-6 * static_cast<double>(NX_)
                       * static_cast<double>(NY_)
                       * static_cast<double>(N_) / ((total > 0.0) ? total : 1.0);
    printf("%s\n", repeat_(HLINE, W).c_str());
    printf("  MLUPS : %.2f\n", mlups);
    printf("%s\n\n", repeat_(HLINE, W).c_str());
}
