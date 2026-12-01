#!/usr/bin/env python3
"""
Plot one field of one output frame.

    python tools/plot_frame.py RESULTS_DIR [--field F] [--frame K] [-o out.png]

F is any field listed in RESULTS_DIR/mm/fields.txt, or one of the derived
fields: speed, vorticity. The solid boundary (phi = 0.5) is overlaid.
"""
import argparse
import os
import sys

import numpy as np
import matplotlib

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lbmfsi import Run  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run", help="output directory, e.g. results/output_ldc_quickstart")
    ap.add_argument("--field", default="speed")
    ap.add_argument("--frame", type=int, default=None, help="frame index (default: last)")
    ap.add_argument("--dx", type=float, default=None,
                    help="grid spacing [m] for runs whose meta.txt lacks dx_phys")
    ap.add_argument("-o", "--output", default=None, help="save to file instead of showing")
    a = ap.parse_args()

    if a.output:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    run = Run(a.run)
    if a.dx:
        run.set_dx(a.dx)
    k = a.frame if a.frame is not None else run.frames[-1]
    f = run.frame(k)

    if a.field == "speed":
        data, cmap, label, sym = run.speed(f), "Blues", "|u| [m/s]", False
    elif a.field == "vorticity":
        data, cmap, label, sym = run.vorticity(f), "RdBu_r", "vorticity [1/s]", True
    elif a.field in f:
        data, cmap, label = f[a.field], "viridis", f"{a.field} [lattice units]"
        sym = a.field in ("ux", "uy", "Bxy", "pressure", "div_u")
        if sym:
            cmap = "RdBu_r"
    else:
        sys.exit(f"unknown field '{a.field}'. Available: speed, vorticity, "
                 + ", ".join(run.fields))

    vmin = vmax = None
    if sym:
        vmax = float(np.nanmax(np.abs(data))) or 1.0
        vmin = -vmax

    ratio = run.NY / run.NX
    fig, ax = plt.subplots(figsize=(8, max(2.5, 8 * ratio)))
    im = ax.imshow(data, origin="lower", extent=run.extent(), cmap=cmap,
                   vmin=vmin, vmax=vmax, interpolation="bilinear")
    X, Y = run.grid()
    ax.contour(X, Y, f["phi"], levels=[0.5], colors="k", linewidths=1.0)
    ax.set_aspect("equal")
    ax.set_xlabel("x [m]")
    ax.set_ylabel("y [m]")
    ax.set_title(f"{os.path.basename(os.path.normpath(a.run))} — frame {k}, "
                 f"t = {run.time(k):.4g} s", fontsize=10)
    fig.colorbar(im, ax=ax, label=label, shrink=0.8)
    fig.tight_layout()
    if a.output:
        fig.savefig(a.output, dpi=150)
        print("wrote", a.output)
    else:
        plt.show()


if __name__ == "__main__":
    main()
