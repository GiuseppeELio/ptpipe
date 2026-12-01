# COMSOL outputs

Text outputs of the COMSOL runs used in the paper and its revision, copied from `results/`
(which is not tracked: `.mph` models are several GB). One prefix per case of `comsol/configs/`:

- `<case>_spectra.txt`: cross sections (PT_Particle); `<case>_RTA.txt`: R, T, absorption (PT_Cell, PT_Multilayer);
- `<case>_thermal.txt`, `<case>_particles.txt`: absorbed power and temperatures (total and per particle);
- `<case>_E2_xline.txt`, `<case>_T_xline.txt`: |E|² and temperature along the line through the particles;
- `<case>_log.txt`: configuration, selections, mesh, solver and built-in checks.

`flower17_glass` is an interrupted run (500-600 nm only, see the comment in its case file); the
paper uses `flower17_glass_532`. Validation against the references: `python validation/validate.py <case>`
and `docs/VALIDATION.md`.
