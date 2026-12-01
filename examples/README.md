# Examples

Each folder contains one or more ready-to-run configurations. Run them from
the repository root:

```bash
./lbm examples/01_lid_driven_cavity/ldc_quickstart.cfg
```

Outputs go to `results/output_<config name>/` (see
[`docs/outputs.md`](../docs/outputs.md)). `scripts/run_examples.sh` runs all
the light cases in sequence.

| Folder | Config | Grid | Steps | Typical cost* |
|:--|:--|:--|:--|:--|
| [01_lid_driven_cavity](01_lid_driven_cavity) | `ldc_quickstart.cfg` | 101 × 101 | 8 000 | ~15 s |
| | `ldc_disk_G10.cfg` | 201 × 201 | 48 000 | ~3 min |
| [02_taylor_green](02_taylor_green) | `taylor_green_disk.cfg` | 128 × 128 | 4 096 | seconds |
| [03_turek_hron](03_turek_hron) | `turek_fsi2.cfg` | 1251 × 206 | ~560 000 | hours |
| | `turek_fsi3.cfg` | 1251 × 206 | ~375 000 | hours |
| | `turek_fsi2_animation.cfg` | 751 × 206 | ~450 000 | ~1 h |
| [04_heavy_disk_translation](04_heavy_disk_translation) | `translation_r1000.cfg` | 128 × 128 | 12 800 | ~20 s |
| [05_oscillating_layers](05_oscillating_layers) | `layers_r10.cfg` | 4 × 129 | — | ~1 min |
| [06_acoustic_wave](06_acoustic_wave) | `acoustic_N64.cfg` | 64 × 4 | 1 600 | ~1 s |

\* on a 16-core workstation.

## 01 — Lid-driven cavity with an elastic disk

A neo-Hookean disk (radius 0.2, centre (0.6, 0.5), G = 10) in a unit cavity at
Re = 100, same density as the fluid. The disk is carried around by the main
vortex and deforms strongly near the lid. Trajectories and shapes from the
literature are in [`validation/reference_data/ldc`](../validation/reference_data/ldc).
`ldc_quickstart.cfg` is a coarse, short version used to check an installation.

## 02 — Taylor–Green vortex with an elastic disk

A disk of radius 0.2 at the centre of a periodic Taylor–Green vortex. Kinetic
energy is transferred to the solid, which stretches and recoils. Compare
`energy.dat` with the curves in [`validation/reference_data/tg`](../validation/reference_data/tg).

## 03 — Turek–Hron FSI2 and FSI3

The classical benchmark of Turek & Hron (2006): a flexible flag
(0.35 × 0.02 m) attached to a rigid cylinder (radius 0.05 m) in a 2.5 × 0.41 m
channel with parabolic inflow. FSI2 (ρ<sub>s</sub>/ρ<sub>f</sub> = 10, Re = 100)
develops large periodic oscillations; FSI3 (ρ<sub>s</sub> = ρ<sub>f</sub>, Re = 200)
oscillates faster with a smaller amplitude. The tip position is written to
`flag_tip.dat`, and the cylinder drag and lift to `diag/drag_cylinder.dat`.
`turek_fsi2_animation.cfg` is a cheaper variant (shortened channel, 12 s) that
writes 40 frames over the last second; it produces the animation of the main
README.

## 04 — Uniform translation of a heavy disk

A disk 1000 times denser than the surrounding fluid, in a periodic box where
everything moves at the same uniform velocity. The exact solution is a rigid
translation; the scheme reproduces it to machine precision after a full
crossing of the domain (see `max|u−U0|` at the end of the log). This tests the
consistency between the LBM and the interface transport at large density ratio.

## 05 — Oscillating parallel layers

A periodic strip with tangentially oscillating walls and a horizontal elastic
layer (density ratio 10). The flow is one-dimensional: shear waves propagate
through fluid and solid. The x-averaged profiles of the last period are written
to `layers_profile.dat`.

## 06 — Acoustic wave

A single-phase standing pressure wave in a periodic domain, to measure the
sound speed and the acoustic damping of the scheme.

## Writing your own case

Copy the closest example and edit it. The full list of keys is in
[`docs/configuration.md`](../docs/configuration.md). Things to check:

* the start-up table printed by `./lbm` (grid, Δt, lattice velocities, Mach number);
* the lattice Mach number stays small (< 0.1);
* the shear-wave check Δt ≤ Δx √(ρ<sub>s</sub>/G) passes;
* as a rule of thumb, about 10 cells or more across the thinnest part of the solid.
