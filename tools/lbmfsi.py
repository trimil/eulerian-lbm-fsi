"""
lbmfsi — minimal reader for the outputs of the `lbm` solver.

A run writes its outputs in ``results/output_<cfg name>/``:

    mm/meta.txt         run metadata (grid size, dt, densities, dx_phys, ...)
    mm/fields.txt       names of the fields stored in each frame
    mm/frame_XXXX.npy   field maps, float32 array of shape (n_fields, NY, NX)
    mm_norms.dat        one line per output frame (frame index, step, time, ...)
    energy.dat          kinetic / elastic / total energy per output frame
    flag_tip.dat        flag tip position (Turek-Hron cases)
    diag/drag_cylinder.dat  drag and lift of the cylinder (channel cases)

Fields in the ``.npy`` maps are in lattice units (dx = dt = 1). Use
``Run.u_phys`` to convert velocities to m/s.

Example
-------
>>> from lbmfsi import Run
>>> run = Run("results/output_ldc_quickstart")
>>> run.frames                     # available frame indices
>>> f = run.frame(run.frames[-1])  # dict: field name -> 2D array (NY, NX)
>>> X, Y = run.grid()              # physical coordinates [m]
>>> run.time(run.frames[-1])       # physical time of that frame [s]
"""
from __future__ import annotations

import glob
import os
import re

import numpy as np


def load_dat(path, usecols=None):
    """Load a whitespace-separated ``.dat`` file, skipping ``#`` comment lines.

    Non-numeric columns (e.g. the method name in drag_cylinder.dat) are
    dropped unless ``usecols`` selects them explicitly.
    """
    rows = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            vals = []
            for tok in line.split():
                try:
                    vals.append(float(tok))
                except ValueError:
                    pass
            rows.append(vals)
    if not rows:
        return np.empty((0, 0))
    n = min(len(r) for r in rows)
    data = np.array([r[:n] for r in rows])
    return data[:, usecols] if usecols is not None else data


class Run:
    """Handle on one simulation output directory."""

    def __init__(self, path):
        self.path = os.path.abspath(path)
        mm = os.path.join(self.path, "mm")
        if not os.path.isdir(mm):
            raise FileNotFoundError(f"{mm} not found (run with mm_map_every > 0)")
        self.meta = self._read_meta(os.path.join(mm, "meta.txt"))
        with open(os.path.join(mm, "fields.txt")) as fh:
            self.fields = [l.strip() for l in fh if l.strip()]
        self.NX = int(self.meta["NX"])
        self.NY = int(self.meta["NY"])
        self.dt = float(self.meta["dt_phys"])
        # dx_phys is written by recent versions of the solver; older runs can
        # pass it explicitly through Run.set_dx().
        self.dx = float(self.meta.get("dx_phys", 1.0))
        self.x_min = float(self.meta.get("x_min", 0.0))
        self.y_min = float(self.meta.get("y_min", 0.0))
        self._times = self._read_times()

    # ------------------------------------------------------------------ meta
    @staticmethod
    def _read_meta(path):
        meta = {}
        with open(path) as fh:
            for line in fh:
                parts = line.split()
                if len(parts) >= 2:
                    meta[parts[0]] = parts[1]
        return meta

    def _read_times(self):
        p = os.path.join(self.path, "mm_norms.dat")
        if not os.path.exists(p):
            return {}
        d = load_dat(p)
        return {int(r[0]): float(r[3]) for r in d}

    def set_dx(self, dx, x_min=0.0, y_min=0.0):
        """Override the physical grid spacing (for runs without dx_phys)."""
        self.dx, self.x_min, self.y_min = dx, x_min, y_min

    # ---------------------------------------------------------------- frames
    @property
    def frames(self):
        files = glob.glob(os.path.join(self.path, "mm", "frame_*.npy"))
        return sorted(int(re.search(r"frame_(\d+)\.npy", f).group(1)) for f in files)

    def frame(self, k, fields=None):
        """Return ``{name: 2D array (NY, NX)}`` for output frame ``k``."""
        arr = np.load(os.path.join(self.path, "mm", f"frame_{k:04d}.npy"), mmap_mode="r")
        names = fields or self.fields
        return {n: np.asarray(arr[self.fields.index(n)]) for n in names}

    def time(self, k):
        """Physical time [s] of output frame ``k`` (NaN if unknown)."""
        return self._times.get(k, float("nan"))

    def grid(self):
        """Physical node coordinates ``X, Y`` of shape (NY, NX) [m]."""
        x = self.x_min + self.dx * np.arange(self.NX)
        y = self.y_min + self.dx * np.arange(self.NY)
        return np.meshgrid(x, y)

    def extent(self):
        """``imshow`` extent in physical units."""
        return (self.x_min, self.x_min + self.dx * (self.NX - 1),
                self.y_min, self.y_min + self.dx * (self.NY - 1))

    # ----------------------------------------------------------- derived
    @property
    def u_scale(self):
        """Lattice -> physical velocity factor dx/dt [m/s]."""
        return self.dx / self.dt

    def u_phys(self, f):
        """Physical velocity components (ux, uy) [m/s] of a frame dict."""
        return f["ux"] * self.u_scale, f["uy"] * self.u_scale

    def vorticity(self, f):
        """Vorticity dv/dx - du/dy [1/s] (centred differences)."""
        ux, uy = self.u_phys(f)
        return np.gradient(uy, self.dx, axis=1) - np.gradient(ux, self.dx, axis=0)

    def speed(self, f):
        ux, uy = self.u_phys(f)
        return np.hypot(ux, uy)
