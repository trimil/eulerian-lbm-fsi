<h1 align="center">Eulerian LBM-FSI</h1>

<p align="center">
  <b>A monolithic, fully Eulerian lattice Boltzmann solver for fluid–structure interaction<br>
  with large deformations and large density ratios (2D, C++17 / OpenMP)</b>
</p>

<p align="center">
  <img src="docs/images/turek_fsi2.gif" alt="Turek-Hron FSI2: an elastic flag oscillating behind a cylinder" width="85%">
</p>

---

**Eulerian LBM-FSI** simulates elastic solids immersed in an incompressible
viscous fluid on a single fixed Cartesian grid. There is no body-fitted mesh, no
Lagrangian marker and no remeshing: the fluid and the solid are two phases of
the same continuum, distinguished by a volume fraction φ.

* **Fluid** — D2Q9 lattice Boltzmann, momentum-based formulation of Liang et
  al. for variable density, with a *link-consistent* coupling to the
  interface transport, TRT collision (optional MRT) and second-order Guo
  forcing.
* **Interface** — φ is advected by the conservative MTHINC scheme (multi-dimensional
  THINC), which keeps a sharp interface of a few cells and conserves the solid
  volume.
* **Solid** — neo-Hookean hyperelastic material described in Eulerian form by
  the left Cauchy–Green tensor **B**, transported with the fluid velocity
  (MUSCL), giving an elastic stress σ(φ, **B**) whose divergence is fed back to
  the LBM as a body force.
* **Rigid obstacles** — Brinkman volume penalisation (e.g. the clamped cylinder
  of the Turek–Hron benchmark).

The link-consistent coupling between the LBM and the interface transport makes
the scheme Galilean-consistent at large density contrast: a heavy solid in
uniform translation is reproduced exactly for solid/fluid density ratios up to
1000 (example 04).

## Gallery

| | |
|:--:|:--:|
| <img src="docs/images/turek_fsi2.png" width="100%"> | <img src="docs/images/turek_fsi3.png" width="100%"> |
| **Turek–Hron FSI2** — elastic flag, ρ<sub>s</sub>/ρ<sub>f</sub> = 10, Re = 100 | **Turek–Hron FSI3** — ρ<sub>s</sub> = ρ<sub>f</sub>, Re = 200 |

<p align="center">
  <img src="docs/images/ldc_disk.gif" width="32%"><br>
  <img src="docs/images/ldc_disk.png" width="95%"><br>
  <b>Lid-driven cavity</b> — a soft neo-Hookean disk carried and deformed by the recirculation
  (colour: speed, lines: streamlines, outline: solid boundary φ = ½).
</p>

<p align="center">
  <img src="docs/images/taylor_green_disk.png" width="95%"><br>
  <b>Taylor–Green vortex</b> — an elastic disk stretched by the vortex then recoiling.
</p>

| | |
|:--:|:--:|
| <img src="docs/images/turek_tip_displacement.png" width="100%"> | <img src="docs/images/layers_profiles.png" width="62%"> |
| Vertical displacement of the flag tip (FSI2, FSI3) | Shear waves through fluid / elastic layer / fluid (density ratio 10) |

All images are produced by [`tools/make_gallery.py`](tools/make_gallery.py)
from the outputs of the configurations in [`examples/`](examples/) (the
Turek–Hron images use a channel shortened to 1.5 m, as in
`turek_fsi2_animation.cfg`).

## Quick start

Requirements: a C++17 compiler with OpenMP (GCC ≥ 9 recommended), `make`.
Python ≥ 3.8 with `numpy` and `matplotlib` for post-processing.

```bash
git clone https://github.com/trimil/eulerian-lbm-fsi.git
cd eulerian-lbm-fsi
make                                                   # builds ./lbm
./lbm examples/01_lid_driven_cavity/ldc_quickstart.cfg # runs in a few seconds
```

Outputs are written to `results/output_<config name>/`. Plot the last frame:

```bash
pip install -r tools/requirements.txt
python tools/plot_frame.py results/output_ldc_quickstart --field speed
```

Run all the light examples (a few minutes) and rebuild the gallery:

```bash
scripts/run_examples.sh            # add --all for the Turek-Hron cases (hours)
python tools/make_gallery.py --ldc    results/output_ldc_disk_G10 \
                             --tg     results/output_taylor_green_disk \
                             --layers results/output_layers_r10 \
                             --out docs/images
# Turek-Hron images (after the --all runs):
python tools/make_gallery.py --fsi2 results/output_turek_fsi2_animation \
                             --fsi3 results/output_turek_fsi3 --out docs/images
```

> **Note on performance.** The default build uses `-march=native`; rebuild on each
> machine, or use `make ARCH=-march=x86-64-v3` for a portable binary. The number
> of threads is set with `OMP_NUM_THREADS`. On macOS, use Homebrew GCC
> (`make CXX=g++-15`), Apple clang has no OpenMP.

## Examples

| # | Case | What it shows | Cost |
|:-:|:--|:--|:--|
| 01 | [Lid-driven cavity with an elastic disk](examples/01_lid_driven_cavity) | large deformation of a soft solid, wall boundaries | seconds – minutes |
| 02 | [Taylor–Green vortex with an elastic disk](examples/02_taylor_green) | energy exchange fluid ↔ solid, periodic domain | minutes |
| 03 | [Turek–Hron FSI2 / FSI3](examples/03_turek_hron) | the reference FSI benchmark: flag behind a cylinder | hours |
| 04 | [Translation of a heavy disk](examples/04_heavy_disk_translation) | Galilean consistency at density ratio 1000 | minutes |
| 05 | [Oscillating parallel layers](examples/05_oscillating_layers) | fluid / solid / fluid shear waves, density ratio 10 | seconds |
| 06 | [Acoustic wave](examples/06_acoustic_wave) | sound speed and acoustic damping of the scheme | seconds |

See [`examples/README.md`](examples/README.md) for details.

## Documentation

* [`docs/model.md`](docs/model.md) — the numerical method, step by step.
* [`docs/configuration.md`](docs/configuration.md) — every key of the `.cfg` files.
* [`docs/outputs.md`](docs/outputs.md) — output files and how to read them.
* [`validation/`](validation/) — reference data from the literature.

## Repository layout

```
include/   headers: model, MTHINC transport, elastic solver, boundary conditions
src/       implementation + main.cpp (driver)
examples/  ready-to-run configurations, one folder per test case
tools/     Python post-processing (reader, frame plotter, gallery generator)
scripts/   helper scripts (run all examples)
validation/reference_data/   digitised reference curves from published work
docs/      documentation and images
```

## Citing

If you use this code in your research, please cite it using the metadata in
[`CITATION.cff`](CITATION.cff) (GitHub shows a *“Cite this repository”* button).
A journal article describing the method is in preparation; this section will
be updated once it is published.

## License

Distributed under the MIT License — see [`LICENSE`](LICENSE).

## Acknowledgements

Developed at LaSIE (UMR CNRS 7356), La Rochelle Université.
The method builds on the work of Liang et al. (variable-density LBM),
Ii et al. (MTHINC), Ginzburg (TRT), Guo et al. (forcing) and Turek & Hron
(benchmark); full references are given in [`docs/model.md`](docs/model.md).
