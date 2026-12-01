# Contributing

Bug reports, questions and pull requests are welcome.

* **Issues** — please include the `.cfg` file, the compiler and OS, and the
  relevant part of the log (the start-up parameter table and the last lines).
* **Pull requests** — keep changes focused, make sure `make` builds without new
  warnings, and run at least

  ```bash
  ./lbm examples/01_lid_driven_cavity/ldc_quickstart.cfg
  ./lbm examples/04_heavy_disk_translation/translation_r1000.cfg
  ```

  The second case must end with `max|u−U0|` at round-off level (~1e-14):
  it is a sensitive test of the consistency of the scheme.
* **New test cases** — add a commented configuration under `examples/` and a
  short description in `examples/README.md`.

Source comments are mostly in French; English contributions are welcome.
