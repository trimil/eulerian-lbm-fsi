# Reference data

Curves digitised from published figures, used to compare the examples with
the literature. Digitised data carry the uncertainty of the extraction; see
the header of each file for the source and extraction notes.

## `reference_data/tg/` — Taylor–Green vortex with an elastic disk

Kinetic and elastic energies, digitised from Fig. 14(b) of
S. S. Jain, K. Kamrin, A. Mani, *J. Comput. Phys.* 399 (2019) 108922, which
also reproduces the results of Zhao et al. (2008) and Robinson-Mosher et al.
(2011). Compare with `energy.dat` of `examples/02_taylor_green`.
Details in [`reference_data/tg/README.md`](reference_data/tg/README.md).

## `reference_data/ldc/` — elastic disk in a lid-driven cavity

* `ldc_Sugiyama_512.csv`, `ldc_Sugiyama_1024.csv` — centroid trajectory,
  Sugiyama et al., *J. Comput. Phys.* 230 (2011) 596–627;
* `traj_plic.csv`, `patate_plic/` — trajectory and shapes (PLIC-based full
  Eulerian method);
* `patate_zhao/G_0p1`, `patate_zhao/G_10` — shapes for two shear moduli,
  Zhao et al. (2008);
* `patate_ibm/`, `patate_rath/`, `patate_valizadeh/` — shapes and trajectories
  from immersed-boundary and other fully Eulerian methods.

`patate` (French for “potato”) denotes the deformed disk shape; file names
`tXpYY.csv` give the time t = X.YY s. Columns are `x, y` in metres.
