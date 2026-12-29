# Profile surface-wave tomography

Fortran code for profile-based surface-wave tomography. This package contains the active inversion and postprocessing programs, an editable input template, and a reproducible synthetic checkerboard validation. It does **not** include observed dispersion curves, station/path files, topography data, or binary inversion outputs.

## Related studies

The Bayesian surface-wave tomography method is described in the original manuscript:

- Gosselin, J. M., Audet, P., Schaeffer, A. J., Darbyshire, F. A., & Estève, C. (2021). Azimuthal anisotropy in Bayesian surface wave tomography: application to northern Cascadia and Haida Gwaii, British Columbia. *Geophysical Journal International*, 224(3), 1724–1741. [https://doi.org/10.1093/gji/ggaa561](https://doi.org/10.1093/gji/ggaa561) (published online 2020)

Related applications:

- [Shallow structural and geothermal characteristics of the Denali fault near Burwash Landing, Yukon, from ambient noise tomography](https://doi.org/10.26443/seismica.v5i2.3245)
- [Water Resources Research, DOI: 10.1029/2025WR041016](https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2025WR041016)

## Package layout

```text
LICENSE
Tomo_Inversion_profile/Tomo_Inversion_profile/
├── codes/                     # Active Fortran solver, postprocessor, Makefile, config
├── data/README.md             # Local user-input format and organization
└── generate_checkerboard.py   # Synthetic path/truth generator
tests/
├── run_checkerboard_smoke.py
└── run_full_scale_checkerboard.py
validation/
└── synthetic_checkerboard_recovery.png
```

Generated paths, raw dispersion picks, topography and inversion output files are excluded. Build products, local result files, the supplied source archive, and operating-system metadata are ignored by `.gitignore`. The nested source directory is retained to keep changes to the established Fortran layout small.

## Requirements and build

- GNU Make
- GNU Fortran (`gfortran`) with OpenMP support
- Python 3, NumPy and Matplotlib for synthetic generation, tests, and plotting

On Debian/Ubuntu, install the compiler tools with `sudo apt install build-essential gfortran`. Install the plotting/test dependencies into your chosen Python environment with `python -m pip install numpy matplotlib`.

Build the active Fortran programs:

```sh
cd Tomo_Inversion_profile/Tomo_Inversion_profile/codes
make
```

This creates `trans_D_tomo_profile` and `grid_models`. To remove generated executables, object files and module files, run `make clean` from this directory.

## Configure and run an inversion

The Fortran solver reads processed **path-integral files**, not raw dispersion-curve files. Put your local inputs in the layout described in [data/README.md](Tomo_Inversion_profile/Tomo_Inversion_profile/data/README.md): a topography matrix, a `path_measurements/contents.txt` manifest, and one derived path file per ray. No example path or output files are distributed.

The data instructions describe the topography grid schema, the exact path-file records, how to organize raw curves before conversion, period/uncertainty requirements, and manifest conventions. A raw-curve-to-path conversion script is not included; this release's real-data interface begins at the processed ray/path-integral files. Your separate preprocessing should convert accepted group-velocity picks to travel times and generate path-length sensitivities on the same grid as the topography file. Use the same ordered periods in every path file; mark a rejected/missing pick with a negative travel-time value. Verify your station coordinates, ray lengths, uncertainty units, and configured `npath`/`nfreq` before running.

Edit [codes/tomo_input.dat](Tomo_Inversion_profile/Tomo_Inversion_profile/codes/tomo_input.dat) for each dataset. It is line-oriented and positional: keep records in order. Paths resolve relative to the current working directory; run both programs from `codes/`. This template is not runnable until you provide its referenced files.

| Record | Setting | Meaning |
|---:|---|---|
| 1 | Maximum iterations | MCMC iteration limit; larger values require more compute. |
| 2 | Save interval | Write a posterior model every N iterations. |
| 3 | Temperature chains | Number of parallel-tempering chains. |
| 4 | Temperature multiplier | Geometric ratio used to construct chain temperatures. |
| 5 | OpenMP threads | Threads used to run chains concurrently; coordinate with record 3 and available cores. |
| 6 | Random seed | Negative integer seed. Each temperature chain receives its own random stream derived from it, so results for a given seed do not depend on the thread count. |
| 7 | Velocity min, max, proposal sigma | Bounds and perturbation scale for group velocity, in km/s. |
| 8 | Error mode | `1` uses per-pick uncertainty; `0` estimates error parameters. |
| 9–11 | Error parameter priors | Min, max and proposal sigma for the three error terms; used if record 8 is `0`. |
| 12 | Node movement | Minimum, maximum and proposal sigma for node moves. |
| 13 | Node-count bounds | Minimum and maximum model nodes. |
| 14 | Topography matrix | File containing dimensions, cell coordinates and layer thicknesses. |
| 15 | Grid spacing | Nominal model-grid spacing, in km. |
| 16 | Path-data directory | Contains `contents.txt` and the listed path files. |
| 17 | Path count | Must equal the number of manifest entries. |
| 18 | Period count | Period picks in each path file. |
| 19 | Burn-in cutoff | Saved model records excluded by `grid_models`. |
| 20 | Results directory | Existing directory for binary chains and summaries. |

```sh
./trans_D_tomo_profile tomo_input.dat
./grid_models tomo_input.dat
```

Run `grid_models` only after a successful inversion. It reads the saved binary chain and writes summary products under the configured results directory. Keep these outputs local; they are reproducible artifacts, not source files.

## Synthetic validation

The synthetic example approximates a 15.45 km, 65-cell profile grid and creates 90 station-pair paths at 38 periods. It has a 15-cell by 12-period checkerboard with 10% contrast, 2% Gaussian travel-time noise, and deliberate station-spacing imbalance: 11 stations are concentrated over the first 48% of the line, while four span the remainder. The one-wavelength QC used in the study preprocessing is applied: a pick is rejected if $L < T c_g$. This retains 2,871 of 3,420 picks.

Run a short end-to-end smoke test:

```sh
python3 tests/run_checkerboard_smoke.py
```

Run the larger validation (approximately 4 hours on the tested 16-thread system):

```sh
python3 tests/run_full_scale_checkerboard.py --iterations 2000000 --threads 16
```

The test overwrites `validation/synthetic_checkerboard_recovery.png`. It creates a temporary topography/config, generates noisy paths and a manifest, builds and runs both Fortran programs, and removes all intermediate data afterward. Only the comparison figure is retained. The figure below is from a 2,000,000-iteration, 16-thread run that took 230.4 minutes; posterior-mean velocity RMSE was 0.0368 km/s and correlation with truth was 0.877. That run predates the current random-number routines and per-chain seeding, so a new run will differ in detail; the figure and these values will be updated after the full validation is repeated. Distance is on the top x-axis; all panels share a period axis with 0 s at the top; station locations are marked and titles are omitted.

![Synthetic checkerboard truth and recovery, with uneven station spacing and 1-wavelength QC](validation/synthetic_checkerboard_recovery.png)

This tests the synthetic pipeline only; the geometry, station layout, and observations are simulated, not the study's measured dataset.

## License and citation

Released under the [MIT License](LICENSE). If you use this code, please cite [Gosselin et al. (2021)](https://doi.org/10.1093/gji/ggaa561) and the relevant studies listed above.

Uniform random numbers use the Park–Miller "minimal standard" generator with multiplier 48271; normal deviates use the Box–Muller transform.
