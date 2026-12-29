# Changelog

## Unreleased

- Make UTC midpoint velocity and BJD(TDB) the FEROS defaults.
  Prefer the ESO target over pointing coordinates when no reference is
  supplied and use the telescope location in the FITS header. Record
  provenance and add a barycorrpy regression case. Both launchers and
  the pipeline support `--legacy-barycentric` for earlier reductions.

- Add optional FEROS detector-header readout, pinned IERS-A input and
  detector cache checks. Add experimental illumination-scaled flat
  combination, coverage masks, a coverage plot and regression tests.

- Add experimental `--check-lamp-reliability` to FEROS and both
  runners. Report line repeatability, adjacent-order discrepancies and
  alternative lamp predictions once per night. Include regression tests
  and guidance on interpretation.

- Add experimental `--constrained-gaussian-fit` to FEROS and both
  night runners, with bounded lamp profiles, calibration compatibility
  checks, science header provenance and regression tests. Retain the
  original Gaussian fit by default.

- Add experimental `--direct-wavelength-fit` to FEROS and both night
  runners. Solve the joint Chebyshev fit directly, preserve the original
  rejection rule and check the solver identity of saved lamp solutions and
  rankings. The existing iterative solver remains the default.

- Add experimental `--scale-profile-columns` to the FEROS reduction commands.
  Marsh now supports a scaled polynomial basis for ordinary and masked
  profiles. Record the mode and reject incompatible cached extractions.
  Existing calls keep the original basis.

- Add opt-in two-fibre quality checks and manual wavelength-reference
  selection to FEROS and both night runners. Warn when no lamp qualifies.
  Store the global object-fibre scatter correctly in new lamp solutions
  and recompute it from retained residuals for older solutions.
- Lock an experimental Python 3.14 environment and build the CCF extension
  with Meson. Preserve inherited arrays in the Linux extraction workers and
  handle modern NumPy and SciPy input requirements in calibration.
- Stop stellar cross-correlation and classification in FEROS reductions.
  Keep the existing lamp alignment for wavelength calibration and preserve
  exposure metadata and results-table columns.
- Build Marsh from source as a standalone experimental Python 3.14 extension
  using NumPy 2, and add a synthetic extraction comparison against Python 3.9.

## Earlier Python 3.9 releases

- Restore the required G2, K5 and M2 velocity masks omitted from the initial
  source snapshot, and check all 31 required data files during environment
  validation.
- Respect external build storage and retain build work for inspection instead
  of creating and deleting scratch directories in the source tree.
- Let reduction workers honour the caller's uv cache configuration.
- Document build prerequisites and the independent GitHub installation and
  one-target reduction checks.

This FEROS-specific MPIA adaptation derives from CERES by Rafael Brahm,
Andrés Jordán and Néstor Espinoza. See README.md and License.md for attribution
and source provenance.

- Add `feros-reduce` for planning and running FEROS reductions with suggested
  worker settings and isolated output directories for each target.
- Build calibration products once, verify compatibility and reuse them through
  an explicit calibration directory before collecting science products.
- Correct result-table timestamp writing to use the current spectrum's value.
- Add FEROS diagnostics for reduction comparisons, wavelength coverage, spectral
  artefacts, calibration compatibility and timing.
- Provide pinned Python 3.9 dependencies and source build support for the Marsh
  and CCF extensions.
- Publish the FEROS source, required reference tables, diagnostics and build
  support. See [validation](docs/validation.md) for the scope of the tests.
