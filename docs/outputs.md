# Outputs

Running `./lbm path/to/case.cfg` creates `results/output_case/`:

```
results/output_case/
├── vtk/                    ParaView files (if vti_out 1): one .vti per frame + a .pvd time series
├── mm/
│   ├── meta.txt            grid size, time step, densities, dx_phys, ...
│   ├── fields.txt          names of the fields stored in the .npy maps
│   └── frame_XXXX.npy      field maps (every mm_map_every frames)
├── mm_norms.dat            one line per frame: frame, step, time, mass and momentum budgets
├── energy.dat              kinetic, elastic and total energy per frame
├── conservation.dat        solid volume and momentum conservation
├── coors_centroid.dat      centroid of the solid
├── lagrangian.dat          Lagrangian tracers (material points near the flag tip)
├── flag_tip.dat            flag tip position (channel cases)
├── diag/drag_cylinder.dat  drag and lift of the cylinder: Fx, Fy (lattice and physical), Cd, Cl
└── layers_profile.dat      x-averaged profiles over the last period (bc 3)
```

All `.dat` files are whitespace-separated text with `#` header lines that
describe the columns.

## Field maps (`mm/frame_XXXX.npy`)

Standard NumPy arrays (float32, shape `(n_fields, NY, NX)`, index `[field, j, i]`
with x = x<sub>min</sub> + i·dx, y = y<sub>min</sub> + j·dx). Fields are in **lattice
units**. Main fields:

| Field | Meaning |
|:--|:--|
| `phi` | solid volume fraction φ |
| `rho_vof` | density ρ(φ) |
| `ux`, `uy` | velocity (multiply by dx/dt for m/s) |
| `pressure` | pressure |
| `Bxx`, `Bxy`, `Byy` | left Cauchy–Green tensor **B** |
| `div_u` | velocity divergence |
| `Emm_*`, `Rmm_*`, `Frho_*`, `rho_budget_res`, ... | mass–momentum consistency diagnostics |

## Reading outputs in Python

[`tools/lbmfsi.py`](../tools/lbmfsi.py) provides a small reader:

```python
import sys; sys.path.insert(0, "tools")
from lbmfsi import Run, load_dat

run = Run("results/output_ldc_disk_G10")
k   = run.frames[-1]                  # last available map
f   = run.frame(k)                    # {"phi": array, "ux": array, ...}
X, Y = run.grid()                     # physical coordinates [m]
w   = run.vorticity(f)                # [1/s]
print("t =", run.time(k), "s")

tip = load_dat("results/output_turek_fsi2/flag_tip.dat")   # step, t, x_tip, y_tip
```

Quick plots from the command line:

```bash
python tools/plot_frame.py results/output_ldc_disk_G10                 # speed, last frame
python tools/plot_frame.py results/output_ldc_disk_G10 --field vorticity --frame 16
python tools/plot_frame.py results/output_ldc_disk_G10 --field pressure -o p.png
```

## ParaView

With `vti_out 1`, open `vtk/*.pvd` in ParaView. Each `.vti` contains pressure,
velocity, φ, **B**, σ, det **B**, interface normal and curvature, and the
elastic force terms. VTK output is large for long runs on fine grids (several
GB for the Turek–Hron cases); it is disabled in the heavy examples.
