# FEROS-pipeline

FEROS-pipeline adapts [CERES](https://github.com/rabrahm/ceres) to reduce
spectra from the FEROS spectrograph on the MPG/ESO 2.2-m telescope at
La Silla. [Jaime Villaseñor](https://github.com/jvillasr) maintains this
adaptation for use at the Max Planck Institute for Astronomy (MPIA).

The pipeline can reduce multiple targets in parallel, reuse calibrations
across a night and check spectra for gaps in wavelength coverage and
other artefacts.

## Citation and licence

CERES was developed by **Rafael Brahm, Andrés Jordán and Néstor Espinoza**.
If you use FEROS-pipeline in your research, please cite
[Brahm, Jordán & Espinoza (2017), PASP, 129, 034002](https://doi.org/10.1088/1538-3873/aa5455).

See [License.md](License.md) for the original CERES MIT licence.

## Environment

Install [uv](https://docs.astral.sh/uv/getting-started/installation/). The
pipeline targets Python 3.14. `uv` selects the interpreter and
installs the versions recorded in `uv.lock`.

```bash
uv sync --locked
uv run python scripts/build_extensions.py
uv run python scripts/check_environment.py
```

On Linux, the native build uses GCC, GFortran, the active Python development
headers and the GSL development libraries. The lockfile includes the build
tools. FEROS uses the CCF extension to align calibration-lamp lines. If PycURL
needs to build from source, libcurl development files and `curl-config` are
also required.
`uv sync` alone does not build the CERES modules; use the build helper shown
above. Compiled binaries are kept local and must be rebuilt for the active
Python version and platform.
The helper places build work under `FEROS_BUILD_ROOT` when set, then `TMPDIR`,
or otherwise the normal user cache. Build work is retained for inspection;
the printed directory can be removed after it is no longer needed.
The Python 3.14 installation completed a one-target Linux reduction. Its
wavelength solution differs from the Python 3.9 reference. See the
[validation results](docs/validation.md#python-314-candidate) before treating
the two environments as interchangeable.

## Run a FEROS reduction

From the repository root:

```bash
./feros-reduce /path/to/raw/4k_directory --dry-run
./feros-reduce /path/to/raw/4k_directory
```

The first command displays the plan. The second reduces all discovered FEROS
science targets and writes products under `outputs/<raw-dir-name>_red/` by
default. It builds calibrations once, checks their compatibility and reuses them
through `-calibdir`. Target workers have isolated output directories, followed
by an explicit collection step.

The runner suggests worker settings from CPU count and current load. In an
interactive shell, prompts let you adjust calibration pools, target workers,
target pools and the output directory. To accept the suggestions without prompts:

```bash
./feros-reduce /path/to/raw/4k_directory --yes
```

Use a named `tmux` session for long reductions. Inspect `./feros-reduce --help`
for the available options. The lower-level interfaces remain
`scripts/reduce_targets_parallel.py` and `feros/ferospipe.py`.

### Barycentric correction

The pipeline evaluates the telescope velocity at the UTC exposure
midpoint using the 2.2-m telescope location. It prefers a supplied reference
position, then the ESO target coordinates. Check any `BERVCOOR=POINTING`
fallback before using the velocities. The arrival time in `BJD_TDB`,
`BJD_OUT` and `results.txt` is BJD(TDB). Use a fresh output directory and
pin `--iers-file /path/to/finals2000A.all` for repeatability.

Use `--legacy-barycentric` to reproduce the earlier convention.
`--barycentric-midpoint` explicitly requests the new default. Check
`BERVTIME`, `BERVCOOR` and `BERVSITE` before combining reductions. Existing
spectra need an individual recalculation to move to the new convention.
See [timing validation](docs/validation.md#barycentric-correction).

### Detector settings, Earth orientation and saturated flats

Both `feros-reduce` and `ferospipe.py` support three further opt-in settings.
For a new reduction, use a fresh output directory and a local IERS-A file
covering the observation dates. This example previews a reduction with
experimental flat combination and lamp checks enabled.

```bash
./feros-reduce /path/to/4k_raw outputs/flat_trial --dry-run \
  --header-readout --iers-file /path/to/finals2000A.all \
  --saturation-aware-flats --scale-profile-columns --direct-wavelength-fit \
  --check-lamp-quality --check-lamp-reliability
```

- `--header-readout` reads electrons per ADU from `ESO DET OUT1 CONAD`
  and read noise from `ESO DET OUT1 RON`. The two settings apply throughout
  the extraction. The existing read-mode lookup remains the default.
- `--iers-file` loads a local Earth orientation table, disables automatic
  IERS downloads and checks UT1 and polar motion coverage before processing
  the night. The manifest and science headers record the file hash.
- `--saturation-aware-flats` combines flats using their measured relative
  brightness. It flags apertures with missing flat coverage and excludes
  them from normalisation and merging. This experimental option can remove
  substantial wavelength coverage. Check the per-order `FLAT_BAD` mask
  and the merged weights before use. Pair it with `--header-readout` for
  high-gain observations.

Generate a coverage plot from a spectrum produced in this mode with
`uv run python scripts/diagnose_flat_coverage.py spectrum_sp.fits outputs/coverage.png`.
See [detector validation and limitations](docs/validation.md#detector-and-flat-checks).

### Testing scaled extraction profiles

The experimental `--scale-profile-columns` option fits the light profile in
each order using column coordinates between −1 and 1. This reduces numerical
sensitivity to the choice of maths library. Detector pixels, polynomial
degree, aperture and wavelength grid keep their existing definitions.

Rebuild the extensions as described above and use a fresh output directory.
Preview the settings before running the reduction.

```bash
./feros-reduce /path/to/raw/4k_directory outputs/scaled_trial --scale-profile-columns --dry-run
```

The flag is independent of lamp selection. It applies to both fibres, the
calibration run and all target workers. Scaled runs record their mode in
`marsh_profile_mode.txt` and in the final FITS keyword `HIERARCH MARSH PROFILE`.
Keep the marker with its products. The pipeline rejects reuse across modes.
Omitting the flag retains the original fit. See the [validation notes](docs/validation.md#experimental-scaled-profiles)
before using this option for science.

### Testing the direct wavelength fit

Use `--direct-wavelength-fit` to fit the global Chebyshev coefficients by
weighted linear least squares. The option applies to both reference fibres,
the simultaneous lamp's global fit and all target workers. The original
solver remains the default. The per-order line measurements, rejection rule,
scalar drift estimator and order merging are unchanged.

```bash
./feros-reduce /path/to/raw/4k_directory outputs/direct_trial --direct-wavelength-fit --check-lamp-quality --dry-run
```

Use a separate calibration directory for each solver. New direct solutions
and shift rankings carry `wavelength_solver=direct-chebyshev-v1`. The final
FITS header records `HIERARCH WAVSOL SOLVER`. Unmarked calibrations use the
original solver. The pipeline refuses mismatched cached solutions and
rankings. See the [four-night trial](docs/validation.md#experimental-direct-wavelength-fit)
for the limits of the current validation.

### Experimental constrained Gaussian fitting

Use `--constrained-gaussian-fit` to fit lamp lines with positive areas,
bounded centres and a shared width for each blend. It applies to both
reference fibres and the simultaneous comparison lamp. The option works
independently of `--direct-wavelength-fit`. Both are off by default.

```bash
./feros-reduce /path/to/raw/4k_directory outputs/line_trial --constrained-gaussian-fit --direct-wavelength-fit --dry-run
```

Use a fresh output directory. The calibration solution and shift ranking
record `line_fit=bounded-gaussian-v1`. Science FITS headers record
`HIERARCH WAVSOL LINE FIT`. Unmarked calibrations use the original line fit.
The pipeline rejects incompatible calibration modes. See the
[seven-night comparison](docs/validation.md#experimental-constrained-gaussian-fitting)
before using this option for science.

### Checking lamp reliability

Add `--check-lamp-reliability` to a 4k reduction to compare the
selected lamp with the rest of the night before processing science targets.
The experimental check is off by default. It leaves the reference, accepted
lines, wavelength solution, merge weights and science quality flag unchanged.

```bash
./feros-reduce /path/to/raw/4k_directory outputs/lamp_review --check-lamp-reliability --dry-run
```

Omit `--dry-run` to run the reduction. Open
`outputs/lamp_review/calibration/lamp_reliability/summary.json` first.
The night runners check the calibration once. A direct `ferospipe.py` run
writes the report under `-dirout`, including when reading an external
`-calibdir`. Repeat runs preserve existing reports by adding a numeric
suffix. See [how to read the warnings](docs/validation.md#experimental-lamp-reliability-checks).

### Choosing a wavelength reference

The default keeps the original CERES ranking. To require a global wavelength
fit scatter below 90 m/s in **both** fibres before accepting a lamp, run

```bash
./feros-reduce /path/to/raw/4k_directory --check-lamp-quality
```

This takes the highest ranked eligible exposure. If none qualify the run
stops before science processing. With six or fewer lamps, the core pipeline
uses the earliest eligible one because CERES has no shift ranking for that case.
The filter reads the retained line residuals, including for old calibration
products. It leaves the stored scores, line rejection and 5 m/s WAVSOL cut unchanged.

For a diagnostic run, pass an exact archive ID or FITS basename from the
night's lamp list. For example, to require a specific exposure to pass both checks, use

```bash
./feros-reduce /path/to/raw/4k_directory --reference-lamp FEROS.2024-01-01T10:00:00.123 --check-lamp-quality
```

Using `--reference-lamp` alone allows a poor fit with a warning. A missing
or ambiguous ID stops the run. Both options also work on the two lower-level
interfaces. The parallel manifest records the requested options and the
seed spectrum's `THAR REF` in `reference_used`. The shift compatibility report
still describes the original ranking. Use a fresh output directory for each run.

## Validation and outputs

Target-level parallel reduction and calibration reuse are **optional** workflows,
validated on the recorded 2026-06-27 night. Full-range wavelength and artefact
diagnostics remain **experimental**. See [scope and validation](docs/validation.md)
for the retained dependencies, evidence and limitations. The supported workflow
uses the existing Astropy timing-correction path. Stellar radial-velocity
measurements and spectral classification are disabled.

Final collected products include extracted spectra and an exposure summary in
`results.txt`. The summary keeps its existing columns and marks unmeasured
stellar quantities with `nan` and the absent plot path with `-`. The inherited
merged spectrum uses a 3900–6770 Å grid; per-order spectra can cover a wider
range. The scientific wavelength grid, blaze correction and normalisation use
the existing defaults.

Raw observations, reduction products, local environments and caches should stay
outside version control. Git ignores generated files in `outputs/`.
