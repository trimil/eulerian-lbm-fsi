#pragma once
// ─────────────────────────────────────────────────────────────────────────────
//  output.hpp — Gestion des sorties : VTI (ParaView), PVD (timeline),
//               diagnostics scalaires (centroïde, énergie).
// ─────────────────────────────────────────────────────────────────────────────
#include <string>
#include <vector>
#include <fstream>
#include <cstdint>
#include <cstdio>
#include <sys/stat.h>   // pour mkdir()
// ─────────────────────────────────────────────────────────────────────────────
//  PVD — timeline ParaView
//
//  Stratégie : réécriture complète du fichier à chaque frame → le XML est
//  toujours valide, ouvrable dans ParaView en cours de simulation.
// ─────────────────────────────────────────────────────────────────────────────
struct PvdEntry { double time; std::string filename; };
extern std::vector<PvdEntry> pvd_entries;

void init_pvd();
void append_pvd(int fr, int counter, double dt_val);
void close_pvd();

// ─────────────────────────────────────────────────────────────────────────────
//  Buffer diagnostics (centroïde, énergie)
//
//  Accumule les lignes en mémoire et flush tous les DIAG_FLUSH_EVERY outputs
//  pour limiter les fopen/fclose répétés.
// ─────────────────────────────────────────────────────────────────────────────
constexpr int DIAG_FLUSH_EVERY = 50;

struct DiagBuffer
{
    std::vector<std::string> lines;
    std::string              filepath;

    void push(const std::string& line) { lines.push_back(line); }
    void flush_to_disk();
};
extern DiagBuffer diag_centroid;
extern DiagBuffer diag_energy;

void init_diag_buffers();
void flush_diag();

// ─────────────────────────────────────────────────────────────────────────────
//  Buffer VTI binaire pré-alloué
//
//  vtk_buf    : buffer de travail pour l'entrelacement (vecteurs, tenseurs)
//  file_io_buf : buffer FILE 1 Mo pour setvbuf → 1 syscall par champ
// ─────────────────────────────────────────────────────────────────────────────
extern std::vector<char> vtk_buf;
extern std::vector<char> file_io_buf;

void vti_write_scalar (FILE* fp, const std::vector<double>& src, int n);
void vti_write_vector (FILE* fp, const std::vector<double>& vx,
                                  const std::vector<double>& vy, int n);
void vti_write_tensor3(FILE* fp, const std::vector<double>& c0,
                                  const std::vector<double>& c1,
                                  const std::vector<double>& c2, int n);

// ─────────────────────────────────────────────────────────────────────────────
//  Point d'entrée principal
// ─────────────────────────────────────────────────────────────────────────────
void print_progress(int counter, int total_steps, double elapsed_time);
void output(int fr, int counter, int total_steps, int total_outputs,
            double elapsed_time);
