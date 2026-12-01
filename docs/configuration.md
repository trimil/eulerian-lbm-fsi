# Configuration files

A simulation is fully described by a plain-text `.cfg` file:

```
key  value      # inline comment
# full-line comment
```

* one `key value` pair per line, separated by **spaces** (a tab between key and
  value is not recognised);
* lines starting with `#` and blank lines are ignored;
* unknown keys are silently ignored, so check the parameter table printed at
  start-up;
* all lengths, times and velocities are in **physical units** (SI) unless
  stated otherwise; the solver converts them to lattice units.

Run with

```bash
./lbm [-m] path/to/case.cfg
```

Outputs go to `results/output_<case>/` (relative to the current directory).
`-m` bypasses the elastic shear-wave stability check.

---

## Domain, grid and time

| Key | Default | Meaning |
|:--|:--|:--|
| `l`, `h` | — | domain length (x) and height (y) [m] |
| `x_min`, `y_min` | 0 | coordinates of the lower-left corner [m] |
| `dx` | — | *target* grid spacing [m]. The grid is isotropic; dx is adjusted so that `h` is an integer number of cells, then NX follows |
| `tau` | — | TRT symmetric relaxation time τ<sub>+</sub>; with `nu_ph` it fixes Δt = (τ − ½) Δx² / (3ν) |
| `dt` | — | alternative to `tau`: physical time step [s] |
| `t` | — | physical duration [s] (takes precedence over `niters`) |
| `niters` | — | number of time steps (if `t` is not given) |

## Fluid

| Key | Default | Meaning |
|:--|:--|:--|
| `rho_f` | 1 | reference fluid density (unit conversion) |
| `nu_ph` | — | kinematic viscosity [m²/s] |
| `Re` | — | Reynolds number; sets the lid velocity (`bc 1`) or the inflow (`bc 2`, based on the obstacle diameter and the mean velocity, U<sub>max</sub> = 1.5 U<sub>mean</sub>) |
| `u_max` | — | velocity scale [m/s] (alternative to `Re`; Taylor–Green amplitude, wall velocity of `bc 3`) |
| `U0x`, `U0y` | 0 | uniform initial velocity, **lattice units** (`bc 4`) |
| `acoustic_amp` | 0 | amplitude of an initial standing pressure wave (`bc 4`), lattice units |
| `reg_kinetic` | 1 | 1: regularise kinetic modes when ρ<sub>1</sub> ≠ ρ<sub>2</sub>; 2: always; 3: MRT collision; 0: off |
| `s_ghost` | 1 | MRT relaxation rate of the ghost moments (`reg_kinetic 3` only) |
| `force_term_guo_order` | 2 | Guo forcing: 2 (second order, Hermite) or 1 |
| `galilean_corr` | 1 | Galilean pressure projection: 1 on, 0 off, 2 on + variable-density terms |
| `link_term` | 1 | 1: exact link term; 0: Taylor expansion (comparison only) |

## Boundary conditions

| Key | Default | Meaning |
|:--|:--|:--|
| `bc` | — | 0 Taylor–Green (periodic), 1 lid-driven cavity, 2 channel, 3 oscillating parallel walls, 4 fully periodic |
| `outlet_bc` | 1 | channel outlet: 3 pressure extrapolation p = 0 (recommended), 1 Neumann |
| `shear_omega` | 0 | angular frequency of the oscillating walls (`bc 3`) [rad/s] |

## Rigid obstacle (Brinkman penalisation)

| Key | Default | Meaning |
|:--|:--|:--|
| `radius_obstacle` | 0 | cylinder radius [m] (0 = no obstacle) |
| `cx_obstacle`, `cy_obstacle` | — | cylinder centre [m] |
| `solid_method` | −1 | 0 = Brinkman (the only method compiled), −1 = none |
| `force_method` | −1 | drag/lift evaluation: 0 = integral of the Brinkman volume force |
| `eta` | 1e-3 | penalisation permeability; use a very small value (e.g. 1e-12) for a fixed obstacle |

Obstacles are available in the channel and the cavity (not in periodic domains).

## Two-phase and elastic solid

| Key | Default | Meaning |
|:--|:--|:--|
| `rho_1`, `rho_2` | 1, 1 | densities of phase φ = 0 (fluid) and φ = 1 (solid) |
| `rho_s` | — | solid density used in the shear-wave stability check |
| `elastic_solver` | 0 | 1 = elastic coupling (**B**, σ, **F** = ∇·σ); 0 = passive phase |
| `mu_s` | 1e-4 | shear modulus G (divided by the fluid density, i.e. in m²/s² when ρ<sub>f</sub> = 1) |
| `elastic_model` | 0 | 0 neo-Hookean, 1 Saint-Venant–Kirchhoff |
| `sigma_model` | 1 | neo-Hookean stress: 1 σ = φG(**B** − **I**); 0 deviatoric; 2 isochoric deviatoric |
| `particle_type` | 0 | initial shape. Default: a disk (`bc` 0, 1, 4) or a flag attached to the cylinder (`bc 2`); 3 = horizontal layer \|y − cy\| < b/2 |
| `a`, `b` | — | disk radius (`a` = `b`), or flag length (from the cylinder centre) and thickness |
| `cx`, `cy` | 0 | centre of the disk / layer [m] |
| `phi_seuil_B` | 0 | **B** is reset to **I** where φ < this threshold |
| `force_iso` | 0 | **F** = ∇·σ with 0 centred differences, 1 isotropic E4 (D2Q9) stencil |
| `grad_L` | −1 | ∇**u** in the transport of **B**: −1 same as `force_iso`, 0 centred, 1 isotropic E4 |
| `B_face_vel` | 0 | upwinding of **B**: 0 nodal velocity, 1 MTHINC face velocities |
| `f_smooth` | 0 | number of 1-2-1 smoothing passes on the elastic force |
| `el_box` | −1 | elastic solver restricted to the bounding box of the solid: −1 auto (on with an obstacle), 0 off, 1 on |
| `el_box_halo` | 8 | halo of the active box [cells] |

## Interface transport (MTHINC)

| Key | Default | Meaning |
|:--|:--|:--|
| `beta` | 1.5 | interface steepness, β = 2/ε with ε the thickness in cells (0.5 ≈ 4 cells) |
| `phi_corr` | 3 | 3 dilatation term φ∇·**u** (implicit/explicit split); 0 pure flux form |
| `phi_corr_div` | 0 | divergence used by the dilatation term: 0 face differences, 1 isotropic E4, 2 fourth-order centred |
| `mthinc_face_vel` | 1 | face velocities: 1 fourth-order, 0 two-point average |
| `mthinc_quad` | 0 | interface surface: 0 planar, 1 quadratic (curvature) |

## Output

| Key | Default | Meaning |
|:--|:--|:--|
| `nout` | 1000 | number of output frames, evenly spaced over the run (including t = 0) |
| `t_out0` | 0 | if > 0: frame 0 at t = 0, the others evenly spaced on [`t_out0`, `t`] |
| `ndiag` | 2000 | number of samples of conservation and Lagrangian diagnostics |
| `vti_out` | 1 | write ParaView `.vti` files + a `.pvd` time series |
| `mm_map_every` | 8 | write a `.npy` field map every k frames (0 = never) |
| `diag_B_bands` | 0 | statistics of **B** per band of φ (`B_bands.dat`) |

## Environment variables

| Variable | Effect |
|:--|:--|
| `OMP_NUM_THREADS` | number of OpenMP threads |
| `EL_BOX`, `EL_BOX_HALO` | override `el_box` / `el_box_halo` |
| `SEED_NOISE=a` | add Gaussian noise of standard deviation *a* (lattice units) to the initial velocity — stability studies |
| `ARNOLDI=...` | Arnoldi analysis of the linearised one-step propagator (advanced; see `include/arnoldi.hpp`) |

## Legacy keys

`lbm_model`, `lbm_col`, `liang_transport` and `liang_cmt_variant` belong to
older versions with several hydrodynamic models. They are accepted only with
the value of the model kept in this code, so that an outdated configuration
fails explicitly instead of silently running a different scheme.
