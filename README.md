# OpenCFD-FWH MATLAB Port

A documented serial MATLAB port of the permeable-surface OpenCFD-FWH solver,
with revised monopole, dipole, and manufactured-quadrupole benchmarks in a
uniform subsonic mean flow.

> [!IMPORTANT]
> This repository is derived from Keli Zhang's MIT-licensed
> [OpenCFD-FWH](https://github.com/Z-K-L/OpenCFD-FWH) Fortran 90 project and
> its MATLAB monopole/dipole tutorials. The governing formulation and original
> validation cases must be credited to Zhang and co-authors. See
> [Attribution and citation](#attribution-and-citation).

## What is different in this port

- Select the source with `FWH_Solver('monopole')`, `('dipole')`, or
  `('quadrupole')`; no manual path editing is needed.
- All benchmark flow/source conditions differ from the upstream tutorials and
  from the earlier water/low-Mach MATLAB conversion.
- Shared configuration and I/O remove three duplicated writer implementations.
- Validation reports RMS, relative $L_2$, and fundamental-frequency phase
  errors at every observer.
- Figures use a restrained, colour-blind-friendly palette and are exported as
  300-dpi PNG only.
- Paths are relative to the repository, so scripts work from any MATLAB
  working directory.
- Generated multi-gigabyte-prone snapshot folders are excluded by `.gitignore`.

## Revised benchmark matrix

All three cases use dry air with $c_0=343$ m/s and
$\rho_0=1.225$ kg/m³. The amplitude is the manufactured Green-function scale
used by each formulation; its dimensions differ by multipole order.

| Case | Mach | Flow angle | Frequency | Amplitude | FW-H radius | Observer radius | Observers |
|---|---:|---:|---:|---:|---:|---:|---:|
| Monopole | 0.18 | 22° | 14 Hz | 0.75 | 2.5 m | 60 m | 48 |
| Dipole, $x_2$ axis | 0.28 | −17° | 11 Hz | 0.90 | 3.0 m | 75 m | 48 |
| Quadrupole, $Q_{11}=-Q_{22}$ | 0.22 | 33° | 9 Hz | 2.00 | 3.5 m | 80 m | 72 |

Edit these values only in
[`src/config/fwh_case_config.m`](src/config/fwh_case_config.m). Data generation,
validation, and figure annotations all consume that same source.

## Requirements

- MATLAB R2020a or newer
- No optional toolbox is required
- Enough disk space for 1,000 formatted surface snapshots per case

The MATLAB implementation is serial. `NUM_THREADS` remains in `control.fwh`
only for file compatibility and does not parallelise this port.

## Quick start

Run a complete case from the repository directory:

```matlab
setup_project
summary = run_case('monopole');
```

The equivalent explicit sequence is:

```matlab
setup_project
MonopoleData
FWH_Solver('monopole')
summary = MonopoleValidation;
```

Replace `Monopole`/`monopole` with `Dipole`/`dipole` or
`Quadrupole`/`quadrupole`. To execute every benchmark:

```matlab
summaries = run_all_cases;
```

Generated data and results appear under `outputs/FWH-<case>/`. Validation
figures are written as PNG files to `outputs/FWH-<case>/figures/`.

## Workflow

1. A `*Data.m` function samples an analytical acoustic field on a spherical
   permeable FW-H surface and writes dimensionless OpenCFD-FWH inputs.
2. `FWH_Solver.m` evaluates thickness and loading surface terms, applies
   convected retarded time, interpolates each surface signal, and integrates
   it at the observer ring.
3. A `*Validation.m` function evaluates the analytical field at the same
   observers, computes quantitative errors, and exports directivity and time
   history plots.

## Repository layout

```text
.
├── src/
│   ├── solver/FWH_Solver.m
│   ├── config/fwh_case_config.m
│   ├── io/
│   │   ├── fwh_write_case_files.m
│   │   ├── fwh_read_control.m
│   │   └── fwh_load_results.m
│   ├── validation/fwh_validation_metrics.m
│   └── plotting/fwh_plot_validation.m
├── cases/
│   ├── monopole/MonopoleData.m + MonopoleValidation.m
│   ├── dipole/DipoleData.m + DipoleValidation.m
│   └── quadrupole/QuadrupoleData.m + QuadrupoleValidation.m
├── tests/validate_setup.m
├── outputs/                 # generated and ignored by Git
├── setup_project.m
├── run_case.m
├── run_all_cases.m
├── CITATION.cff
├── references.bib
├── NOTICE
└── LICENSE
```

## Numerical notes and limitations

- The solver implements the nondimensional permeable-surface thickness and
  loading formulation used by OpenCFD-FWH, including convection and mean-flow
  angle corrections.
- A nonzero subsonic Mach number is required because the nondimensional source
  formulation contains `1/Ma`.
- Spatial derivatives in the manufactured fields use second-order centred
  finite differences. Step sizes are case-specific in
  `src/config/fwh_case_config.m`.
- All surface frames are held in memory by this serial port. The upstream
  Fortran MPI/OpenMP code is the appropriate choice for production CFD data.
- The quadrupole case prescribes a quadrupolar acoustic field that crosses a
  permeable surface. Successful reconstruction does **not** demonstrate an
  explicit volume-quadrupole integral; none is implemented here.

## Attribution and citation

The upstream repository identifies Keli Zhang as the original code author and
ships the Fortran solver plus MATLAB monopole/dipole tutorials under the MIT
License. The method and original validations are described in:

> K. Zhang, C. Yu, P. Liu, and X. Li, “An MPI-OpenMP mixing parallel open
> source FW-H code for aeroacoustics calculation,” arXiv:2312.16263, 2023.

If you use this port, cite that work and retain [`NOTICE`](NOTICE) and
[`LICENSE`](LICENSE). Copy-ready BibTeX is provided in
[`references.bib`](references.bib), and GitHub citation metadata is provided in
[`CITATION.cff`](CITATION.cff).

## License

MIT. The original 2023 Keli Zhang copyright notice is retained alongside the
MATLAB port and extension notice.
