#!/usr/bin/env python3
"""
Generate the gallery images of the README (docs/images/) from simulation
outputs.

Each case is optional; pass the output directory of the corresponding run:

    python tools/make_gallery.py \
        --ldc    results/output_ldc_disk_G10 \
        --tg     results/output_taylor_green_disk \
        --layers results/output_layers_r10 \
        --fsi2   results/output_turek_fsi2 \
        --fsi3   results/output_turek_fsi3 \
        --out    docs/images

Requirements: numpy, matplotlib (and pillow for the animated GIF).
"""
from __future__ import annotations

import argparse
import os
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Circle

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lbmfsi import Run, load_dat  # noqa: E402

# ----------------------------------------------------------------- style
TEXT = "#191919"
TEXT2 = "#666666"
BLUE = "#257de0"
ORANGE = "#f47230"
SOLID = "#191919"           # solid outline on field maps

plt.rcParams.update({
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white",
    "font.size": 10,
    "text.color": TEXT,
    "axes.labelcolor": TEXT,
    "axes.edgecolor": "#bbbbbb",
    "xtick.color": TEXT2,
    "ytick.color": TEXT2,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": False,
    "grid.color": "#e6e6e6",
    "lines.linewidth": 2.0,
})

# one-hue sequential ramp (light -> dark blue) for magnitudes
SPEED_CMAP = LinearSegmentedColormap.from_list(
    "speed", ["#ffffff", "#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e"])
VORT_CMAP = "RdBu_r"        # diverging, neutral midpoint


def _save(fig, out, name):
    path = os.path.join(out, name)
    fig.savefig(path, dpi=160, bbox_inches="tight")
    plt.close(fig)
    print("  wrote", path)


def _solid(ax, run, f, filled=True):
    """Draw the solid region (phi >= 0.5) of a frame."""
    X, Y = run.grid()
    if filled:
        ax.contourf(X, Y, f["phi"], levels=[0.5, 1.01], colors=[ORANGE], alpha=0.35)
    ax.contour(X, Y, f["phi"], levels=[0.5], colors=[SOLID], linewidths=1.2)


# ======================================================== Turek-Hron FSI
def _fsi_axes(run, f, ax, vmax, xlim):
    X, Y = run.grid()
    w = run.vorticity(f)
    ax.imshow(w, origin="lower", extent=run.extent(), cmap=VORT_CMAP,
              vmin=-vmax, vmax=vmax, interpolation="bilinear")
    ax.contourf(X, Y, f["phi"], levels=[0.5, 1.01], colors=["#f2f2f2"])
    ax.contour(X, Y, f["phi"], levels=[0.5], colors=[SOLID], linewidths=1.0)
    ax.add_patch(Circle((0.2, 0.2), 0.05, facecolor="#9c9c9c", edgecolor=SOLID, lw=1.0))
    ax.set_xlim(*xlim)
    ax.set_ylim(run.extent()[2], run.extent()[3])
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)


def fsi_snapshot(path, out, name, title, dx, frame=None, vmax=120.0, xlim=(0.0, 1.5)):
    run = Run(path)
    if "dx_phys" not in run.meta:
        run.set_dx(dx)
    k = frame if frame is not None else run.frames[-1]
    f = run.frame(k, ["phi", "ux", "uy"])
    fig, ax = plt.subplots(figsize=(10, 10 * 0.41 / (xlim[1] - xlim[0]) + 0.5))
    _fsi_axes(run, f, ax, vmax, xlim)
    ax.set_title(f"{title}   —   vorticity, t = {run.time(k):.2f} s",
                 loc="left", fontsize=11, color=TEXT)
    _save(fig, out, name)


def fsi_gif(path, out, name, dx, vmax=120.0, xlim=(0.0, 1.5), skip_first=1):
    from matplotlib.animation import FuncAnimation, PillowWriter
    run = Run(path)
    if "dx_phys" not in run.meta:
        run.set_dx(dx)
    frames = run.frames[skip_first:]
    fig, ax = plt.subplots(figsize=(8, 8 * 0.41 / (xlim[1] - xlim[0]) + 0.3))
    fig.subplots_adjust(0, 0, 1, 0.9)

    def draw(i):
        ax.clear()
        k = frames[i]
        _fsi_axes(run, run.frame(k, ["phi", "ux", "uy"]), ax, vmax, xlim)
        ax.set_title(f"t = {run.time(k):5.2f} s", loc="left", fontsize=10, color=TEXT2)

    anim = FuncAnimation(fig, draw, frames=len(frames))
    p = os.path.join(out, name)
    anim.save(p, writer=PillowWriter(fps=4), dpi=90)
    plt.close(fig)
    print("  wrote", p)


def fsi_tip(paths_labels, out, name):
    """Vertical tip displacement for one or several runs."""
    fig, ax = plt.subplots(figsize=(8, 3))
    colors = [BLUE, ORANGE]
    for (path, label), c in zip(paths_labels, colors):
        d = load_dat(os.path.join(path, "flag_tip.dat"))
        t, y = d[:, 1], d[:, 3]
        ax.plot(t, (y - y[0]) * 1e3, color=c, lw=1.6, label=label)
    ax.axhline(0, color="#cccccc", lw=0.8, zorder=0)
    ax.set_xlabel("t [s]")
    ax.set_ylabel(r"tip displacement $u_y$ [mm]")
    if len(paths_labels) > 1:
        ax.legend(frameon=False, loc="upper left")
    _save(fig, out, name)


# ================================================== lid-driven cavity
def ldc_sequence(path, out, name, n=4):
    run = Run(path)
    if "dx_phys" not in run.meta:
        run.set_dx(1.0 / (run.NX - 1))
    ks = run.frames
    idx = np.linspace(0, len(ks) - 1, n).round().astype(int)
    fig, axes = plt.subplots(1, n, figsize=(3.1 * n, 3.4))
    X, Y = run.grid()
    vmax = max(run.speed(run.frame(ks[i], ["ux", "uy"])).max() for i in idx)
    for ax, i in zip(axes, idx):
        k = ks[i]
        f = run.frame(k, ["phi", "ux", "uy"])
        s = run.speed(f)
        im = ax.imshow(s, origin="lower", extent=run.extent(), cmap=SPEED_CMAP,
                       vmin=0, vmax=vmax, interpolation="bilinear")
        ux, uy = run.u_phys(f)
        ax.streamplot(X[0], Y[:, 0], ux, uy, color="#7a7a7a", density=0.9,
                      linewidth=0.5, arrowsize=0.5)
        _solid(ax, run, f)
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.set_aspect("equal")
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(True)
            sp.set_color("#999999")
        ax.set_title(f"t = {run.time(k):.1f} s", fontsize=10, color=TEXT2)
    cb = fig.colorbar(im, ax=axes, fraction=0.012, pad=0.01)
    cb.set_label("|u| [m/s]")
    cb.outline.set_visible(False)
    _save(fig, out, name)


def ldc_gif(path, out, name):
    from matplotlib.animation import FuncAnimation, PillowWriter
    run = Run(path)
    if "dx_phys" not in run.meta:
        run.set_dx(1.0 / (run.NX - 1))
    ks = run.frames
    if len(ks) < 10:
        print("  (skipped GIF: too few frames, use mm_map_every 1)")
        return
    X, Y = run.grid()
    vmax = max(run.speed(run.frame(k, ["ux", "uy"])).max() for k in ks[len(ks) // 2:])
    fig, ax = plt.subplots(figsize=(4, 4))
    fig.subplots_adjust(0.02, 0.02, 0.98, 0.92)

    def draw(i):
        ax.clear()
        k = ks[i]
        f = run.frame(k, ["phi", "ux", "uy"])
        ax.imshow(run.speed(f), origin="lower", extent=run.extent(), cmap=SPEED_CMAP,
                  vmin=0, vmax=vmax, interpolation="bilinear")
        _solid(ax, run, f)
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.set_aspect("equal")
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_title(f"t = {run.time(k):4.1f} s", loc="left", fontsize=10, color=TEXT2)

    anim = FuncAnimation(fig, draw, frames=len(ks))
    p = os.path.join(out, name)
    anim.save(p, writer=PillowWriter(fps=8), dpi=80)
    plt.close(fig)
    print("  wrote", p)


# ======================================================== Taylor-Green
def tg_panels(path, out, name, n=4):
    run = Run(path)
    if "dx_phys" not in run.meta:
        run.set_dx(1.0 / run.NX)
    ks = run.frames
    idx = np.linspace(0, len(ks) - 1, n).round().astype(int)
    fig, axes = plt.subplots(1, n, figsize=(3.1 * n, 3.4))
    vmax = None
    for ax, i in zip(axes, idx):
        k = ks[i]
        f = run.frame(k, ["phi", "ux", "uy"])
        w = run.vorticity(f)
        vmax = vmax or np.abs(w).max()
        im = ax.imshow(w, origin="lower", extent=run.extent(), cmap=VORT_CMAP,
                       vmin=-vmax, vmax=vmax, interpolation="bilinear")
        X, Y = run.grid()
        ax.contour(X, Y, f["phi"], levels=[0.5], colors=[SOLID], linewidths=1.4)
        ax.set_aspect("equal")
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.set_title(f"t = {run.time(k):.2f} s", fontsize=10, color=TEXT2)
    cb = fig.colorbar(im, ax=axes, fraction=0.012, pad=0.01)
    cb.set_label(r"vorticity [s$^{-1}$]")
    cb.outline.set_visible(False)
    _save(fig, out, name)


def tg_energy(path, out, name, ref_dir=None):
    d = load_dat(os.path.join(path, "energy.dat"))
    t, ek, ep = d[:, 1], d[:, 2], d[:, 3]
    fig, ax = plt.subplots(figsize=(6, 3.2))
    ax.plot(t, ek, color=BLUE, label="kinetic energy (this code)")
    ax.plot(t, ep, color=ORANGE, label="elastic energy (this code)")
    if ref_dir:
        for fname, c, lab in [("jain2019_ke.csv", BLUE, "Jain et al. 2019"),
                              ("jain2019_se.csv", ORANGE, None)]:
            p = os.path.join(ref_dir, fname)
            if os.path.exists(p):
                r = np.loadtxt(p, delimiter=",", comments="#")
                r = r[np.searchsorted(r[:, 0], np.linspace(0, r[-1, 0], 26)).clip(0, len(r) - 1)]
                ax.plot(r[:, 0], r[:, 1], ls="none", marker="o", ms=4, mfc="white",
                        mec=c, mew=1.2, label=lab)
    ax.set_xlabel("t [s]")
    ax.set_ylabel("energy")
    ax.legend(frameon=False, fontsize=8)
    _save(fig, out, name)


# ================================================ oscillating layers
def layers_profiles(path, out, name):
    p = os.path.join(path, "layers_profile.dat")
    blocks, cur, t = [], None, None
    with open(p) as fh:
        for line in fh:
            if line.startswith("# t "):
                if cur:
                    blocks.append((t, np.array(cur)))
                t, cur = float(line.split()[2]), []
            elif line.startswith("#") or not line.strip():
                continue
            elif cur is not None:
                cur.append([float(v) for v in line.split()])
    if cur:
        blocks.append((t, np.array(cur)))
    fig, ax = plt.subplots(figsize=(4.2, 5))
    first = blocks[0][1]
    yphi = first[:, 0][first[:, 3] > 0.5]
    ax.axhspan(yphi.min(), yphi.max(), color=ORANGE, alpha=0.18, lw=0,
               label="elastic layer")
    for i, (t, b) in enumerate(blocks[::2]):
        ax.plot(b[:, 1], b[:, 0], color=BLUE, lw=1.1, alpha=0.35 + 0.65 * i / max(1, len(blocks[::2]) - 1))
    ax.set_xlabel(r"$\langle u_x \rangle$ [m/s]")
    ax.set_ylabel("y [m]")
    ax.legend(frameon=False, loc="upper right", fontsize=8)
    ax.set_title("velocity profiles over one period", loc="left", fontsize=10, color=TEXT2)
    _save(fig, out, name)


# ================================================================ main
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ldc")
    ap.add_argument("--tg")
    ap.add_argument("--tg-ref", default=os.path.join(
        os.path.dirname(__file__), "..", "validation", "reference_data", "tg"))
    ap.add_argument("--layers")
    ap.add_argument("--fsi2")
    ap.add_argument("--fsi3")
    ap.add_argument("--fsi-dx", type=float, default=0.002,
                    help="grid spacing of FSI runs without dx_phys in meta.txt")
    ap.add_argument("--no-gif", action="store_true")
    ap.add_argument("--out", default="docs/images")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    if a.ldc:
        print("lid-driven cavity")
        ldc_sequence(a.ldc, a.out, "ldc_disk.png")
        if not a.no_gif:
            ldc_gif(a.ldc, a.out, "ldc_disk.gif")
    if a.tg:
        print("Taylor-Green")
        tg_panels(a.tg, a.out, "taylor_green_disk.png")
        tg_energy(a.tg, a.out, "taylor_green_energy.png", a.tg_ref)
    if a.layers:
        print("oscillating layers")
        layers_profiles(a.layers, a.out, "layers_profiles.png")
    if a.fsi2:
        print("Turek-Hron FSI2")
        fsi_snapshot(a.fsi2, a.out, "turek_fsi2.png", "Turek–Hron FSI2", a.fsi_dx)
        if not a.no_gif:
            fsi_gif(a.fsi2, a.out, "turek_fsi2.gif", a.fsi_dx)
    if a.fsi3:
        print("Turek-Hron FSI3")
        fsi_snapshot(a.fsi3, a.out, "turek_fsi3.png", "Turek–Hron FSI3", a.fsi_dx)
    tips = [(p, lab) for p, lab in [(a.fsi2, "FSI2"), (a.fsi3, "FSI3")] if p]
    if tips:
        fsi_tip(tips, a.out, "turek_tip_displacement.png")


if __name__ == "__main__":
    main()
