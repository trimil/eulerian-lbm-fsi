# Taylor–Green vortex with a neo-Hookean disk: reference energies

Data digitised from Figure 14(b) of

> S. S. Jain, K. Kamrin, A. Mani, *A conservative and non-dissipative Eulerian
> formulation for the simulation of soft solids in fluids*,
> J. Comput. Phys. 399 (2019) 108922 — arXiv:1902.08361,

which compares that method (“present method”, 128²) with the results of
Zhao, Freund & Moser (J. Comput. Phys. 227, 2008) and Robinson-Mosher et al.
(J. Comput. Phys. 230, 2011) on the same case.

## Case

| Parameter | Value |
|---|---|
| Domain | [0,1]², periodic |
| Solid | disk of radius r = 0.2, stress-free at t = 0 |
| Initial velocity | ψ = ψ₀ sin(kₓx) sin(k_y y), ψ₀ = 5·10⁻², kₓ = k_y = 2π, over the whole domain |
| Fluid | μ_f = 10⁻³, ρ_f = 1 |
| Solid | μ_s = 0.5 in the sense of Jain et al., i.e. **G = 2μ_s = 1**; ρ_s = 1, fluid viscosity also in the solid |
| Duration | t ∈ [0, 1] |

## Definitions: no conversion needed

Jain et al. write ψ = μ_s (tr C − 3) and σ_s = 2μ_s b − P I (their Eqs. 8 and
54): their μ_s is **half the shear modulus**, G = 2μ_s = 1.

- ke = ∫ ½ u·u dΩ (kinetic energy);
- se = ∫ μ_s (tr B − 2) dΩ = ∫ ½ G (tr B − 2) dΩ (elastic energy, as in
  `energy.dat`).

The curves therefore compare directly with `mu_s 1` in the configuration.

## Files

One file per curve, columns `t,E`, values as published:
`jain2019_{ke,se}.csv`, `zhao2008_{ke,se}.csv`, `robinson_mosher2011_{ke,se}.csv`.

## Extraction and accuracy

The figure is vector graphics in the PDF: the paths were read directly
(page 21 converted to SVG with `pdftocairo`) and mapped to physical
coordinates using the axis ticks (t = 0…1, E = 0…0.025). Continuous curves
(E_k of the three methods, E_s of Jain) give the exact plotted points; the E_s
of Zhao and Robinson-Mosher are plotted with markers and correspond to their
centres.

Check: ke(0) read on Jain's curve = 0.02467, versus the analytical value
(ψ₀k)²/4 = 0.024674; the reading uncertainty is about 10⁻⁵.
