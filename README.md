# Monte Carlo Simulation of the Schwinger Model

[Versión en español](README_ES.md) · [Thesis / arXiv](https://arxiv.org/abs/2611.05402) · [Source code](src/) · [Build and smoke test](.github/workflows/windows-build.yml)

**C implementation of Monte Carlo algorithms for the (1+1)-dimensional Schwinger model in its dual monomer–dimer–loop formulation.** Developed for a Bachelor's thesis in Physics at the University of Zaragoza (2025–2026), this project explores gauge-field and fermionic observables as functions of the mass, gauge coupling and topological angle.

[![Build and repeatability checks](https://github.com/Lukazzz-RZ/Monte-Carlo-Simulation-for-the-Schwinger-Model/actions/workflows/windows-build.yml/badge.svg)](https://github.com/Lukazzz-RZ/Monte-Carlo-Simulation-for-the-Schwinger-Model/actions/workflows/windows-build.yml) [![Statistical analysis checks](https://github.com/Lukazzz-RZ/Monte-Carlo-Simulation-for-the-Schwinger-Model/actions/workflows/analysis.yml/badge.svg)](https://github.com/Lukazzz-RZ/Monte-Carlo-Simulation-for-the-Schwinger-Model/actions/workflows/analysis.yml)

## Representative result

![Heatmap of the topological response versus topological angle and fermion mass](docs/figures/topological_response_heatmap.svg)

*Topological-response estimator ⟨q⟩ as a function of θ/π and m/g, at β = 14.4 on a 12 × 12 lattice. Each coloured cell represents a sampled angle for one of four discrete masses. [Rounded thesis data](docs/data/topological_response_preview.csv); the thesis provides the corresponding statistical analysis and physical interpretation.*

## Key features

- **Dual lattice representation:** gauge plaquette occupation numbers, fermionic loops, dimers and monomers.
- **Monte Carlo updates:** local plaquette moves and open/closed worm algorithms.
- **Measurements:** plaquette, dimer and monomer densities, topological-response estimator, and a chiral-condensate estimator.
- **Sign reweighting:** configuration signs and sign-weighted observables saved for subsequent statistical analysis.
- **Build verification:** CMake build and fixed-seed repeatability checks in GitHub Actions.

## Build and run

Build with CMake ≥ 3.20 and a C11 compiler (GCC/Clang on Linux, MSVC on Windows).

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release
ctest --test-dir build -C Release --output-on-failure
python -m pip install -r analysis/requirements.txt
python scripts/smoke-test.py build/SchwingerWorm
```

On Windows use `build/Release/SchwingerWorm.exe` for the smoke test. Linux and Windows are supported and verified by CI.

For a short demonstration, run the executable with `--quick --seed 12345` in a fresh working directory. Running without flags retains the original full scan. Use a fresh directory for each run to avoid overwriting output files.

The command-line interface provides a short demonstration and a full production sweep configured in `src/Main.c`.

### Current default parameters

| Setting | Value |
| --- | --- |
| Lattice size | `Nx = Nt = 10` |
| Gauge coupling | `β = 10` |
| Fermion mass | `m/g = 1` |
| Topological angles | `θ/π = 0, 0.25, …, 2` |
| Thermalisation | 100,000 Monte Carlo steps per point |
| Measurements | 50,176 per point |
| Steps between measurements | 10 |

The simulation settings and scan arrays live in [`src/Main.c`](src/Main.c); lattice dimensions are in [`include/Lattice.h`](include/Lattice.h). To run a shorter study, change those constants and rebuild. Each Monte Carlo step consists of one plaquette sweep, `max(1, V/10)` worm attempts, and another plaquette sweep.

## Independent-chain pilot scans

The optional pilot mode runs one mass/angle point at fixed beta = 10, with 512 thermalization steps and 1,024 measurements separated by two Monte Carlo steps. Production defaults are unchanged.

```bash
cmake -S . -B build8 -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=OFF -DSCHWINGER_NX=8 -DSCHWINGER_NT=8
cmake --build build8 --parallel
python analysis/pilot_scan.py build8/SchwingerWorm --output pilot8
```

The [pilot workflow](.github/workflows/pilot.yml) compares two lattice sizes, two masses, three angles and independent seeds; raw series, run logs, blocked uncertainties, autocorrelation estimates and effective samples per wall-clock second are retained as artifacts. The mean sign squared is reported as a sign-only cost proxy, not a correlation-adjusted effective sample size. These short chains diagnose the simulation and motivate longer production runs; they do not establish equilibration, physical finite-size scaling or algorithmic superiority.

For a literature baseline, Gattringer, Kloiber and Sazonov derive positive dual weights for the massless model ([arXiv:1502.05479](https://arxiv.org/abs/1502.05479)); Göschl et al. discuss simulation strategies ([arXiv:1708.00649](https://arxiv.org/abs/1708.00649)). A quantitative reproduction requires matched action, boundary conditions, lattice size, parameters, observable normalization and sufficiently long chains. The pilot does not claim that agreement. Historical preview figures are separately reproducible with `python analysis/plot_preview.py --output preview` from rounded thesis values, not from complete original chains.

## Simulation output

Running from the repository root creates a `Results/` directory containing:

| File | Contents |
| --- | --- |
| `Series_*.dat` | Parameters, Monte Carlo step, ten observables, configuration sign, and ten sign-weighted observables |
| `Thermalization_*.txt` | Thermalisation history of the mean plaquette and dimer density |

The output contains the raw measurements used for statistical estimation. The full topological susceptibility combines the fluctuations of the topological estimator with the explicit derivative contribution to the free-energy curvature.

## Statistical analysis

Install `analysis/requirements.txt` with pip and follow [the analysis guide](analysis/README.md) for sign reweighting, blocked jackknife, autocorrelation diagnostics and historical preview figures.

## Validation and reproducibility

The [CI workflow](.github/workflows/windows-build.yml) builds on Linux and Windows and executes [a portable smoke test](scripts/smoke-test.py) that checks 256 finite measurements, expected column count and identical rows in two fixed-seed runs of the same executable.

CTest additionally checks modified Bessel values, exact dimer and monomer states, plaquette-weight derivatives and reflection symmetry. The smoke test also runs the analysis pipeline on generated files. Together, these tests cover local analytical identities, data integrity and numerical repeatability.

The implementation uses PCG32 with seed metadata in the output header. Repeated runs with the same executable and seed produce identical measurements.

## Project structure

```text
include/       Lattice declarations and parameters
src/           C source code: updates, measurements, initialisation, output
docs/data/     Rounded data for the README figure
docs/figures/  Scientific overview figures
analysis/      Statistical analysis and figure reproduction
tests/         Local physics and statistical tests
scripts/       Isolated repeatability test
CMakeLists.txt Portable C11 build
```

## Academic context

This repository accompanies **_Worm Algorithms for the Schwinger Model_**, a Bachelor's thesis in Physics at the University of Zaragoza (2025–2026). The dual formulation builds on previous lattice-field-theory literature; the purpose of this repository is to share the implementation and numerical study.

**Reference:** Lucas Ramírez Zalduendo, *Worm Algorithms for the Schwinger Model*, Bachelor's thesis, University of Zaragoza (2026), supervised by Alejandro Vaquero Avilés-Casco. [arXiv:2611.05402 (hep-lat)](https://arxiv.org/abs/2611.05402) · [DOI](https://doi.org/10.48550/arXiv.2611.05402).

If you use this work, please cite the thesis and identify the software commit used. See [CITATION.cff](CITATION.cff) for citation metadata.

## Version and citation provenance

The [archived thesis-era implementation](https://github.com/Lukazzz-RZ/Monte-Carlo-Simulation-for-the-Schwinger-Model/tree/archive/pre-portability) preserves the original random-number implementation. The current edition provides portable C11 builds, seeded demonstrations and statistical analysis. The validation suite covers local observables and reproducibility; equilibrium studies use production-length runs and the statistical methodology in the thesis.
