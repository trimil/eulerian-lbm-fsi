# Numerical method

This page summarises the model implemented in the code. Lattice units are used
throughout (Δx = Δt = 1, c<sub>s</sub>² = 1/3), D2Q9 velocity set with weights
w<sub>i</sub> and velocities **c**<sub>i</sub>.

## 1. Continuum model

Fluid and solid are treated as a single continuum on a fixed Eulerian grid.
A volume fraction φ ∈ [0, 1] marks the solid (φ = 1) and the fluid (φ = 0):

* density: ρ(φ) = ρ<sub>1</sub> + (ρ<sub>2</sub> − ρ<sub>1</sub>) φ
  (keys `rho_1`, `rho_2`);
* momentum: ∂<sub>t</sub>(ρ**u**) + ∇·(ρ**u**⊗**u**) = −∇p + ∇·[ρν(∇**u** + ∇**u**<sup>T</sup>)] + ∇·σ + **F**<sub>obstacle</sub>;
* incompressibility: ∇·**u** ≈ 0 (weakly compressible LBM);
* interface: ∂<sub>t</sub>φ + ∇·(φ**u**) = φ∇·**u**;
* solid deformation, through the left Cauchy–Green tensor **B**:
  ∂<sub>t</sub>**B** + **u**·∇**B** = **L B** + **B L**<sup>T</sup>, with **L** = ∇**u**;
* elastic stress (neo-Hookean, default): σ = φ G (**B** − **I**), G = `mu_s`.
  Alternatives: deviatoric σ = φG dev(**B**), isochoric deviatoric, or
  Saint-Venant–Kirchhoff (keys `sigma_model`, `elastic_model`).

The solid reference configuration is never stored: the deformation is carried
entirely by **B**, advected with the same velocity as the fluid. This makes the
method *monolithic* (one velocity field, no interface conditions to enforce)
and *fully Eulerian* (no markers, no remeshing).

## 2. Hydrodynamics: link-consistent variable-density LBM

The populations g<sub>i</sub> follow the momentum-based formulation of
Liang et al. (2014, 2018): Σ<sub>i</sub> **c**<sub>i</sub> g<sub>i</sub> = ρ**u**, while the density is *not* a
moment of g but is imposed by the interface, ρ = ρ(φ). The pressure p is
recovered from the zeroth-order moment through Liang's closure.

The original model contains a source term proportional to ∇ρ. In this code it
is replaced by an exact **link term**

Δ<sub>i</sub> = s<sub>i</sub>(**u**<sub>ℓ</sub>) [ ρ<sup>n+1</sup>(**x** + **c**<sub>i</sub>) − ρ<sup>n</sup>(**x**) ],

evaluated along each lattice link with the density *after* interface
transport. The populations therefore carry exactly the mass that MTHINC
moves, which makes the scheme consistent with the interface transport
(“link-consistent”): a uniformly translating body of arbitrary density ratio
is reproduced to round-off (example 04). Key `link_term 0` replaces the exact
link difference by its second-order Taylor expansion (for comparison only).

**Collision.** Two-relaxation-time (TRT) operator (Ginzburg), τ<sub>+</sub> = `tau`
sets the viscosity ν = (τ<sub>+</sub> − ½)/3, τ<sub>−</sub> follows from the
magic parameter Λ = 1/12. For ρ<sub>1</sub> ≠ ρ<sub>2</sub>, the higher-order (kinetic)
modes are regularised after collision; pressure, momentum, shear stress and
forcing are preserved, so the shear viscosity is unchanged while the low-τ
regime is stabilised (`reg_kinetic`). An MRT collision is also available
(`reg_kinetic 3`).

**Forcing.** Second-order Guo forcing (Hermite projection)
S<sub>i</sub> = w<sub>i</sub> [ **c**<sub>i</sub>·**F**/c<sub>s</sub>² + (**c**<sub>i</sub>·**u**)(**c**<sub>i</sub>·**F**)/c<sub>s</sub>⁴ − **u**·**F**/c<sub>s</sub>² ],
with **F** = ∇·σ + Brinkman penalisation (`force_term_guo_order`).

**Galilean pressure projection.** After streaming, the leading Galilean
defect of the pressure mode is removed:
d<sub>h</sub> = 9/5 **u**·∇p + 4/5 ρ **u**·∇K − 4/5 **u**·∇·[ρν(∇**u** + ∇**u**<sup>T</sup>)],
then g<sub>i</sub> ← g<sub>i</sub> − (w<sub>i</sub> − δ<sub>i0</sub>) d<sub>h</sub>/c<sub>s</sub>², p ← p − d<sub>h</sub>
(velocity unchanged; `galilean_corr`).

## 3. Interface transport: MTHINC

φ is advanced with the multi-dimensional THINC scheme (Ii et al. 2012): in
each cell the interface is reconstructed as a smoothed Heaviside of a planar
(or quadratic, `mthinc_quad 1`) surface, of steepness β (`beta`; β = 2/ε with
ε the interface thickness in cells). Face fluxes are integrated exactly and
directionally split; the same face fluxes are used for φ and for the link term.

The φ∇·**u** dilatation term (`phi_corr 3`) is integrated implicitly / explicitly
in the two split sweeps, which removes spurious volume fraction (“flotsam”) in
the bulk phases. With `phi_corr 0` the transport is in pure flux form and the
solid volume is conserved to round-off.

## 4. Elastic solid

1. **B** is advected by the updated velocity with a second-order MUSCL scheme
   and Adams–Bashforth 2 time integration; the stretching term **LB** + **BL**<sup>T</sup>
   uses either centred or isotropic (E4, D2Q9-weighted) gradients (`grad_L`).
2. In the fluid (φ < `phi_seuil_B`) **B** is reset to **I**, so that no spurious
   elastic memory accumulates outside the solid.
3. σ(φ, **B**) is evaluated, and the body force **F** = ∇·σ is computed with
   centred or isotropic E4 differences (`force_iso`) and used in the next
   collision.

An optional *active box* restricts the elastic solver to the bounding box of
{φ > 0} plus a halo (`el_box`), which is exact and saves time when the solid is
small compared with the domain.

## 5. One time step

`liang_consistent_advance()` in
[`include/liang_consistent_mthinc.hpp`](../include/liang_consistent_mthinc.hpp):

1. MTHINC(φ<sup>n</sup>, **u**<sup>n</sup>) on a copy → candidate φ<sup>n+1</sup> and ρ<sup>n+1</sup> = ρ(φ<sup>n+1</sup>).
2. Local TRT collision (Liang equilibrium, Guo forcing with **F**<sup>n</sup>), kinetic
   regularisation, then the link term Δ<sub>i</sub>.
3. Streaming and boundary conditions.
4. φ ← φ<sup>n+1</sup> (with the same face fluxes).
5. Closure: ρ, **q** = Σ**c**<sub>i</sub>g<sub>i</sub> + ½**F**, **u** = **q**/ρ, p; Galilean pressure projection.
6. Elastic update: **B**<sup>n+1</sup> transported by **u**<sup>n+1</sup>, σ(φ<sup>n+1</sup>, **B**<sup>n+1</sup>), **F**<sup>n+1</sup> = ∇·σ.

## 6. Boundary conditions and obstacles

| `bc` | Domain | Notes |
|:-:|:--|:--|
| 0 | Taylor–Green, periodic | initial vortex of amplitude `u_max` |
| 1 | lid-driven cavity | Zou–He walls, lid velocity U = Re ν / L |
| 2 | channel | Poiseuille inlet with a start-up ramp; outlet `outlet_bc 3` (p = 0 extrapolation, recommended) or `1` (Neumann) |
| 3 | oscillating parallel walls | x-invariant layered configurations only |
| 4 | fully periodic | uniform initial velocity `U0x`, `U0y` |

Wall boundary conditions use ρ = ρ(φ) rather than Σg<sub>i</sub>; corners are set
at the Liang equilibrium.

**Rigid obstacles** (channel and cavity) use Brinkman penalisation: a drag
−ρχ**u**/η is added to the force, with χ the obstacle mask, and the velocity
closure becomes semi-implicit, **u** = (Σ**c**g + ½**F**) / (ρ(1 + ½χ/η)). With
η → 0 the obstacle is immobile; in the Turek–Hron cases it also clamps the foot
of the flag. Drag and lift coefficients are written to `diag/drag_cylinder.dat`.

## 7. Stability constraints

* Lattice Mach number: keep the lattice velocity well below c<sub>s</sub> ≈ 0.577
  (typically < 0.1).
* Elastic shear waves: the time step must satisfy Δt ≤ Δx √(ρ<sub>s</sub>/G)
  (checked at start-up; `./lbm -m` bypasses the check).
* Large density ratios with very small τ may require the kinetic regularisation
  (on by default when ρ<sub>1</sub> ≠ ρ<sub>2</sub>) or a larger `tau`.

## References

* H. Liang, B. C. Shi, Z. L. Guo, Z. H. Chai, *Phase-field-based
  multiple-relaxation-time lattice Boltzmann model for incompressible multiphase
  flows*, Phys. Rev. E 89 (2014) 053320.
* H. Liang, J. Xu, J. Chen, H. Wang, Z. Chai, B. Shi, *Phase-field-based lattice
  Boltzmann modeling of large-density-ratio two-phase flows*, Phys. Rev. E 97
  (2018) 033309.
* S. Ii, K. Sugiyama, S. Takeuchi, S. Takagi, Y. Matsumoto, F. Xiao, *An
  interface capturing method with a continuous function: the THINC method with
  multi-dimensional reconstruction*, J. Comput. Phys. 231 (2012) 2328–2358.
* I. Ginzburg, F. Verhaeghe, D. d'Humières, *Two-relaxation-time lattice
  Boltzmann scheme: about parametrization, velocity, pressure and mixed
  boundary conditions*, Commun. Comput. Phys. 3 (2008) 427–478.
* Z. Guo, C. Zheng, B. Shi, *Discrete lattice effects on the forcing term in the
  lattice Boltzmann method*, Phys. Rev. E 65 (2002) 046308.
* Q. Zou, X. He, *On pressure and velocity boundary conditions for the lattice
  Boltzmann BGK model*, Phys. Fluids 9 (1997) 1591–1598.
* K. Sugiyama, S. Ii, S. Takeuchi, S. Takagi, Y. Matsumoto, *A full Eulerian
  finite difference approach for solving fluid–structure coupling problems*,
  J. Comput. Phys. 230 (2011) 596–627.
* S. S. Jain, K. Kamrin, A. Mani, *A conservative and non-dissipative Eulerian
  formulation for the simulation of soft solids in fluids*, J. Comput. Phys. 399
  (2019) 108922.
* S. Turek, J. Hron, *Proposal for numerical benchmarking of fluid–structure
  interaction between an elastic object and laminar incompressible flow*, in
  Fluid–Structure Interaction, Lecture Notes in Computational Science and
  Engineering 53, Springer (2006) 371–385.
