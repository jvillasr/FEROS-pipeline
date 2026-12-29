# FEROS scope and validation

## Barycentric correction

The original Astropy branch adds the heliocentric light travel delay
before evaluating the motion of the telescope. This shifts the time at
which Earth’s velocity is evaluated by an amount that depends on the
target. The legacy `MBJD` and `BJD_OUT` contain a heliocentric date on a
UTC basis. Do not treat those dates as BJD(TDB).

By default the pipeline takes the UTC exposure start
from `MJD-OBS` and adds half of `EXPTIME` in SI seconds. Missing or invalid
values and explicit time scales other than UTC fail preflight. The correction
is applied once as a factor of `1 + v/c` to each order. The lamp solution,
drift timing and existing `MJD` field retain their previous definitions.

The [ESO FEROS release notes, p. 6](https://www.eso.org/rm/api/v1/public/releaseDescriptions/94#page=6)
warn of offsets in the telescope pointing. A supplied CERES reference
position has priority. Otherwise use the J2000 `ESO TEL TARG ALPHA/DELTA`
pair (HHMMSS.s and signed DDMMSS.s). Missing, malformed, non-J2000 or
empty targets and offsets over two arcminutes trigger a warning and
fallback to `RA/DEC`. This is a conservative screening rule. Check offset
acquisitions, moving targets and high proper motion stars individually.
There is no automatic Gaia query or motion propagation for header positions.

The site comes from `ESO TEL GEOLON/GEOLAT/GEOELEV`. Preflight rejects
values differing by 0.02 degrees or more on either axis or by at least
100 m from the FEROS nominal site. The data match the [ESO 2.2-m description](https://www.eso.org/sci/facilities/lasilla/telescopes/national/2p2.html)
to header precision. Use `--legacy-barycentric` for previous results,
including the original time argument, coordinate selection and site.

| Output in midpoint mode | Meaning |
|---|---|
| `BERVTIME`, `BERVMJD` | `UTC-MID` and the UTC MJD used to evaluate the telescope velocity |
| `BERVCOOR`, `BERVSITE` | Coordinate source (`REFFILE`, `ESO-TARG` or `POINTING`) and site source (`ESO-GEO`) |
| `BJD_TDB`, `BJD_OUT`, time in `results.txt` | Midpoint converted to TDB plus the barycentric light travel delay, in Julian days |
| `MBJD` | BJD(TDB) minus 2,400,000.5 days |

The [ESO data interface, §4](https://archive.eso.org/cms/tools-documentation/dicb/ESO-044156_7_DataInterfaceControlDocument.pdf#page=24)
defines the start time. Astropy describes the [velocity correction](https://docs.astropy.org/en/stable/api/astropy.coordinates.SkyCoord.html#astropy.coordinates.SkyCoord.radial_velocity_correction)
and [arrival time](https://docs.astropy.org/en/stable/time/index.html#barycentric-and-heliocentric-light-travel-time-corrections)
separately. For high precision, average the corrections weighted by the
photons received throughout the exposure when an exposure meter is
available ([Tronsgaard et al. 2019](https://arxiv.org/abs/1908.00991)).

For ten exposures of seven stars across three observing nights,
barycorrpy 0.4.4 with JPL DE440s agreed within 0.0021 m/s and 0.17 ms
at matched inputs. The largest difference using Gaia DR3 proper motions
and parallaxes was 0.073 m/s. The combined change from the legacy
correction was +4.16 to +26.88 m/s for this sample. The offline tests
include a synthetic observation checked against barycorrpy. No new runtime
dependency is needed.

In a subset of eight exposures from two consecutive nights, the timing
change alone ranged from −0.36 to +5.97 m/s. A separate orbital and
rotation calculation reproduced these differences within 0.001 m/s.
Corrected arrival times were 68.10–69.45 s later. With constant flux,
averaging over each exposure gave corrections up to 0.27 m/s below the
midpoint values. The actual flux history is unknown. These tests isolate
the time argument and do not establish an absolute RV accuracy.

## Detector and flat checks

The high-gain test data use clock `R 60Kps High Gain`
with read mode `normal`. The mode alone would select 3.2 electrons/ADU and
5.1 electrons read noise. The single-output header values are 0.83 and 2.6.
`ESO DET OUT1 GAIN` has the reciprocal units. Both detector options verify
matching dimensions, pixel scales, chip, read mode, clock, binning, CONAD
and RON on the classified frames. Missing, invalid or mixed settings stop
the run. Check `detector_setup.json` for the inputs and options. Old,
unmarked calibration products cannot establish compatibility. The standard
profile and wavelength-solver checks still apply.

`--iers-file` requires a local Astropy-readable IERS-A table. It accepts
predictions inside coverage, prints the predictive start and records the
SHA-256 as `IERSSHA`. Use a table appropriate for the date and desired
accuracy. Table selection is independent of the correction convention.
For the eight previously reduced spectra the same table in legacy mode
reproduced the previous barycentric corrections exactly. This comparison
checks repeatability only. See [barycentric correction](#barycentric-correction)
for the new default.

### Experimental flat combination

1. Reject raw active-area pixels at or above 60,000 ADU before overscan
   and bias subtraction. This provisional guard is below the digital
   ceiling of 65,535 ADU. It is not a measured linearity limit. Propagate
   rejection from neighbours used in bad-column interpolation.
2. Measure relative brightness from every eighth row and column on a grid
   of at least 100 common, unmasked pixels above 1,000 corrected ADU in
   every frame. Scale each exposure to the brightest common reference
   using the median of pixel ratios. This allows for changes in lamp
   intensity between exposures. Inspect the per-frame exposures, scales,
   clipped and rejected counts and relative scatter in `Flat.fits[FLAT_INPUTS]`.
3. Use the median of available scaled values at each pixel. `FLAT_N`
   records the number of contributing exposures. A zero count retains
   a finite placeholder for tracing and profile estimation only. The
   placeholders may still affect those fits. Marsh still uses a scalar
   flat read noise based on the total stack size. Partial coverage and
   scaling do not yet have a full propagated noise model.
4. Exclude an aperture if any covered detector pixel has no valid flat.
   The sky-subtraction path uses both fibres. Exclude unsupported values
   from the blaze scale, continuum fit and merge, including interpolation
   across the mask boundary. The original wavelength and extracted counts
   remain in their normal extensions. A new final image extension
   `FLAT_BAD` flags unusable order samples with 1. This includes missing
   blaze support. Zero merged weight indicates no contributing order.

The test used two real ten-frame flat stacks on saved
traces, plus a synthetic short/long pair with different lamp intensities.
The three-angstrom half-window around He I 6678 was affected in all eight
spectra even when counting only fully clipped raw pixels. Test a new
extraction with genuinely unsaturated short flats before adopting the
method.

## Experimental lamp reliability checks

`--check-lamp-reliability` is an advisory check for unbinned 4096-pixel
FEROS data, detector traces 8–32 (zero-based), with the standard inverse-order
5 by 7 Chebyshev model. Other geometries report `unsupported_geometry`.
The check uses object-fibre positions before barycentric correction.
All velocities are in m/s. The thresholds are provisional. They were
developed using the same sample as the seven-night replay.

Start with `summary.json`. Look at `regions_for_review`, the measurements
in `pixel_regions`, and the number of eligible alternative maps. The status
`assessed` means the catalogue comparison ran with at least five other
exposures. Check support separately for each measurement. A missing or
insufficient comparison gives no assurance of accuracy.

- **Repeatability** — `lines.tsv` lists individual lines on each trace.
  For each other exposure, remove the median velocity shift measured on
  traces 11–32 using at least 50 lines across three traces. The sign is
  selected wavelength at the other lamp's measured pixel minus catalogue
  wavelength, after removing drift. The catalogue scan uses lines surviving
  per-order rejection, excludes duplicate matches and gross mismatches
  above 20 km/s, and includes retained reference lines with no repeats.
  A line is rare if seen in fewer than half of at least five available
  exposures. This can reflect exposure time or prior clipping. With five
  measurements, flag an absolute median above 200 or robust scatter
  (1.4826 times median absolute deviation) above 100. A strong line can
  have a repeatable offset in both orders. Brightness alone cannot clear it.
- **Overlaps** — `overlaps.tsv` reports first trace minus second for
  the same transition in the same lamp. Positive values mean the first
  trace places the line farther to the red. In addition to the catalogue,
  measure eight transitions directly on the extracted pixels near 4106,
  6398 and 6550 Å, even if they were clipped. Use a pixel-integrated
  Gaussian with free constant background, a second free component near
  6553.516 Å, positive weights, full rank, no active bounds, area
  signal-to-noise at least five and formal centre uncertainty at most
  0.2 pixel. The two sources are reported separately.
- **Regional warnings** — `regions.tsv` groups adjacent-order matches
  in increasing wavelength over spans up to 20 Å. Give each transition
  one vote if it has at least five pairs and its scatter is at most the
  larger of 100 and its absolute median. Require a regional median above
  200 in magnitude and at least two transitions exceeding 200 in the
  same direction. Large offsets of opposite signs give `conflicting`.
  An isolated outlier can remain `unconfirmed`. A single transition
  cannot establish a regional error.
- **Reference shape** — `lamps.tsv` records each exposure's method,
  two global RMS values and missing evidence. Only maps below 90 in both
  fibres contribute to the comparison. `maps.tsv` samples 17 positions
  per trace after removing a common map shift on traces 11–32.
  `map_differences` in the summary gives the predicted change in the
  first-minus-second difference if the other maps replace the reference
  at fixed pixels. A value opposite to the measured gap can support a
  reference error. Fewer than five eligible maps gives insufficient
  support. Maps and line measurements can share transitions.

In the seven-night test, the red interval includes 6543.857 and 6547.527 Å
plus neighbouring lines at 6553.516 and 6560.688 Å. The regional warning
identified nights B, C and D in the comparison below. The same
check found no confirmed red disagreement on the four other nights.
These are relative tests. They cannot establish an absolute wavelength
or justify automatically rejecting a line or an order. The replay used
fixed constrained references with saved comparison products from earlier
fits. An ordinary run retains the pipeline's calibration compatibility
checks.

## Distributed files

| Files | Purpose |
| --- | --- |
| `feros-reduce`, `scripts/reduce_feros_night.py`, `scripts/reduce_targets_parallel.py` | FEROS planning, calibration reuse, isolated target workers and product collection. |
| `feros/ferospipe.py`, `feros/ferosutils.py`, `feros/black_holes.py` | The reduction engine, detector handling and Astropy timing/velocity corrections. |
| `feros/wavcals/` | Wavelength-reference line lists read by the FEROS calibration code. Their inherited filenames contain `harps`; they are required by this FEROS implementation. |
| `data/xc_masks/`, `utils/Correlation/` | Retained stellar-analysis source and reference data. |
| `utils/GLOBALutils/` | Shared CERES routines imported by FEROS. |
| `utils/OptExtract/`, `utils/CCF/CCF.f`, `utils/CCF/CCF.pyf` | Sources and build metadata for the two native extension modules. |
| Remaining `scripts/` tools | Environment checks, extension builds and FEROS reduction diagnostics. |
| Project metadata, README, changelog and licence | Reproducible dependencies, usage, attribution and release scope. |

Build the native extensions locally and supply your own raw observations.

## Supported workflow

The supported FEROS workflow uses the existing Astropy timing-correction path.
The unused SSEphem/SOFA bundle and its inherited alternative backend are not
part of this distribution. Shared CERES modules retain their upstream utility
functions; this release does not claim support for other instruments or unused
legacy options.

Build Marsh and CCF for the active Python version and platform before running a
reduction. Marsh extracts spectra. The CCF extension still aligns lamp lines
for wavelength calibration, including the comparison fibre when it contains
lamp light. Stellar cross-correlation is disabled, including the `-do_class`
classification option. Fresh runs omit stellar velocities, bisectors and
cross-correlation products. The `results.txt` exposure summary keeps the
legacy columns, with `nan` for unmeasured stellar quantities and `-` for the
plot path.

## Experimental constrained Gaussian fitting

The optional fit integrates the Gaussian across each pixel. After catalogue
alignment, centres must lie in the sampled window, within three unbinned
pixels of prediction and on their own side of adjacent catalogue midpoints.
Components have non-negative areas and share a Gaussian sigma between 0.4
and 2.5 unbinned pixels, starting at 1.1. A failed, boundary-limited or
rank-deficient fit excludes the group before polynomial rejection. The
option introduces no minimum signal-to-noise cut. Only 4k binning 1 was
tested. Use separate calibration directories for each choice of options.

With the direct global solver and a fixed reference per night, all 13
science exposures passed the 5 m/s formal WAVSOL cut in both environments
with either Gaussian fitter. Tests reused same-night detector extractions
and ran through merging. Six nights used identical extractions across
Python versions. Night B used the prior original and scaled extractions.

| Night | Spectra | Original peak (m/s) | Constrained peak (m/s) |
|---|---:|---:|---:|
| A | 2 | 30.07 | 1.86 |
| B | 2 | 37.45 | 77.58 |
| C | 1 | 68.94 | 13.49 |
| D | 2 | 57.05 | 0.73 |
| E, independent | 3 | 4.95 | 0.07 |
| F, independent | 1 | 31.54 | 4.20 |
| G, independent | 2 | 30.89 | 0.07 |

Peaks compare Python 3.9 and 3.14 on common usable science pixels. They test
reproducibility. Checks with 201 other lamps show mixed changes in prediction
residuals. Within Python 3.14, changing the fitter moved some wavelengths
near 6540 Å by about 1 km/s. The extracted flux, error arrays and merged
grid were unchanged within each runtime, but the resampled flux changed.
Keep this method experimental and avoid mixing reductions for precision work.

## Experimental direct wavelength fit

The four-night test used one fixed lamp per night, seven science exposures,
both solvers and Python 3.9.25 and 3.14.10. It repeated wavelength calibration
through merging from saved detector extractions. Night B used the earlier
raw runs with their respective profile modes. Both environments used the
same archived extractions for the other three nights. The fixed references
all passed the two-fibre check. The test did not rerank the full lamp sets.

Holding the retained lines fixed gave agreement within 0.000008 m/s over
the entire detector map on both fibres with the direct solver. Allowing
each environment to measure and reject lines independently produced these
maximum differences on common usable science pixels, in m/s.

| Night | Spectra | Original | Direct |
|---|---:|---:|---:|
| A | 2 | 93.92 | 30.07 |
| B | 2 | 57.54 | 37.45 |
| C | 1 | 110.39 | 68.94 |
| D | 2 | 38.35 | 57.05 |

All 28 outputs pass the 5 m/s formal WAVSOL cut. None of the seven direct
cross-version comparisons meets the 1 m/s wavelength agreement limit.
The numerical benefit is clear for identical line lists. Remaining
differences include line measurement, rejection and simultaneous drift.
Keep this method experimental. Run `uv run python scripts/test_direct_wavelength.py`
for the synthetic checks.

## Experimental scaled profiles

The optional `--scale-profile-columns` fit maps the first and last fitted
columns of each order to −1 and 1. Marsh uses this coordinate for both
the fit and evaluation of the spatial profile. The original implementation
uses powers of column indices, including sixth powers in the normal
equations for the cubic fit. The large range of those numbers makes the
solution sensitive to rounding.

On six 4,096-column strips from the same flat and reference lamp (three
orders in each fibre), the following differences were measured between
GSL CBLAS and the host OpenBLAS with one numerical thread. The same
measurements were obtained under Python 3.9.25 and 3.14.10. Within each
library, both Python environments gave identical extraction arrays on
the same inputs.

| Largest difference between libraries | Original | Scaled |
|---|---:|---:|
| Absolute profile difference | 0.00236 | 1.22 × 10⁻¹³ |
| Flux difference divided by peak absolute flux per order | 1.63 × 10⁻⁴ | 5.27 × 10⁻¹⁵ |
| Inverse variance difference divided by peak absolute inverse variance per order | 0.00271 | 6.43 × 10⁻¹⁴ |

A noise-free, pixel-integrated Gaussian model with a varying width, a
continuum and four emission components gave an RMS fractional flux error
of about 0.0022% with either method. That check supports repeatability
without establishing an improvement in absolute accuracy.

For order index 16 the two Python environments retained the same 72
object and 66 comparison lines. With scaling, the maximum difference in
the individual order wavelength fits across columns 100–3899 was 0.204
and 0.159 m/s respectively. These preliminary fits precede the global
solution and rejection.

The test on night B reduced all 47 raw frames on Python 3.14 with
both scaled profiles and lamp quality checks. Two of 24 references passed
the two-fibre check. Their ranking reversed relative to the Python 3.9
run. Both science spectra passed WAVSOL (2.946 and 2.829 m/s). Against
the verified recovery, the largest local wavelength difference was
467 m/s near 6550 Å. Recomputing wavelengths with the earlier reference
on the same extraction reduced the maximum to 147 m/s. Neither result
meets the 1 m/s agreement limit. Extracted flux, uncertainties and merged
flux also failed the numerical comparison. The scaled fit remains
experimental pending investigation of the outer orders and control nights.

Run `uv run python scripts/test_profile_mode.py -v` for option and cache
checks. With the rebuilt module on the Python import path,
`scripts/check_marsh.py record` and `compare` accept
`--scale-profile-columns` for the ordinary and masked profile tests.
Use separate reference files for the two modes.

## Optional reference selection

Run `uv run python scripts/test_lamp_reference.py -v` for the data-free checks.
They cover both fibres, older calibration records, missing or invalid values,
the manual override, short lamp lists and forwarding arguments to workers.

The Python 3.9 test used compatible saved calibrations and extractions
from ten nights. With Earth-rotation tables covering the observations, the
quality filter reproduced the selected reference, WAVSOL error, flag and
15 spectral arrays for 11 previously recovered exposures and five passing
controls. The test did not repeat extraction or generation of the original
daytime fits. It establishes reproducibility on those inputs. The WAVSOL
error alone cannot establish absolute velocity accuracy.

A separate two-exposure test rebuilt all calibrations from 47 raw frames.
The filter selected the same lamp as the earlier recovery. Both exposures
passed the 5 m/s cut. Choosing that lamp manually on the fresh extractions
reproduced every spectral array exactly. The unfiltered ranking rejected
both exposures. Compared with the recovery using archived extractions,
the fresh wavelength maps differed by 10.5–10.7 m/s at the median usable
pixel and up to 182 m/s. The first difference appeared in the extraction
profiles, before lamp selection. The filter remains optional while the
wavelength and flux differences are investigated.

## Historical scientific evidence

The results below were recorded with the previous stellar-analysis workflow.
The extraction and calibration algorithms were carried forward. The Python
3.14 candidate comparison below measures the effect of the newer runtime.

The recorded full-night validation used the 27 June 2026 FEROS dataset with
10 targets and 11 science exposures. Target-parallel processing produced the
same product filenames and result-row count as the serial baseline. Of the
compared numeric result fields, 144 matched and 10 timestamp values differed
as expected because the serial baseline predated the per-spectrum timestamp
fix. These comparisons do not establish performance for every observing night.

The inherited merged wavelength grid remains 3900–6770 Å. Extraction, blaze
correction and normalisation defaults are unchanged. Full-range wavelength and
artefact diagnostics remain experimental.

## Historical Python 3.9 installation verification

On 4 November 2026, GitHub checkout `c980298` was built on Linux with Python
3.9.25, uv 0.13.7, GCC/GFortran and GSL 2.6. Runtime and reduction checks then
used `c56766a`, which adds worker-cache handling without changing scientific
code or dependencies. The test used a new environment,
newly built Marsh/CCF extensions, isolated caches and an empty Astropy
configuration directory. No development-checkout source, binaries or environment
were used by that installation.

The documented dependency/build commands succeeded. All 18 checked imports came
from the fresh checkout or its new environment. All 31 required reference files
were present, and deliberately hiding one velocity mask made the environment
checker fail. Small compiled extraction and correlation calls, Astropy timing
corrections, command help and read-only FEROS-night planning passed.

The initial source release omitted the three velocity masks; the fresh test
caught the omission. The original masks have been restored unchanged and the
environment checker now verifies required runtime data as well as imports.

The fresh checkout also completed a one-target reduction from the 27 June 2026
raw night in 44 minutes 49 seconds, building calibrations from raw. The
compatibility check accepted all 304 required calibration products. The target
worker reused only those new products and collected one spectrum and one result
row. All 15 spectrum data arrays were finite, and the merged wavelength grid was
strictly increasing.

The six main spectrum arrays matched exactly between the calibration-seed
extraction and the target worker. Against the previous validated Python 3.9
reduction, all 14 numeric result-table fields matched at their written precision,
including velocity and timestamp. Extracted and blaze-corrected flux matched
exactly; the largest normalised merged-flux difference was about `7.1e-11`.
The original merged grid and scientific defaults are unchanged.

This verifies a fresh Linux installation and one science exposure, including
calibration generation and reuse. It does not test other observing nights,
concurrent target workers in this installation, other platforms or the optional
external classification grid.

## Python 3.14 candidate

The locked environment installed on Linux x86-64 with Python 3.14.10, NumPy
2.5.4, SciPy 1.18.1 and Astropy 8.0.2. Both native extensions built from
source. The six Marsh routines reproduced all 14,400 values from a synthetic
Python 3.9 reference order exactly. Extraction with one and two workers also
matched exactly. The lamp-fit, timing and command-line preflights passed.

A real one-target reduction completed using calibration products generated
from the same raw inputs under Python 3.14. All 304 required calibration
products passed compatibility checks. The seed and target worker produced
identical data in all 15 spectrum arrays. One exposure summary was collected,
with stellar velocities and classification unmeasured and zero stellar CCF
products.

The 95,667-point merged wavelength grid was identical to the Python 3.9 grid,
and the FITS timestamp differed by 0.040 ms. The per-order wavelengths differed
by 16.8 m/s at the median in velocity units, with a 99th percentile of 205 m/s
and a maximum of 311 m/s. Restricting to the 94,600 pixels with extracted flux
in both versions gives 15.6, 199 and 230 m/s respectively. The pipeline
selected a different lamp reference.
Fitting the same lamp input in both environments also changed some fitted
line centres and which lines survived rejection.

The extracted flux differences were below 0.012 times the reference's
per-pixel uncertainty. On the merged continuum-normalised spectrum, 99% of
absolute flux differences were below 0.00203 and the largest was 0.0148. The
Python 3.14 environment is a working candidate. The reduction exceeded the
numerical agreement limits for wavelengths, extracted flux and its error
array, and merged flux. Assess these differences before promoting the
candidate to replace the Python 3.9 science baseline.
