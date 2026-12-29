"""Experimental, read-only FEROS lamp checks. Velocities are in m/s.

All trace numbers are zero-based detector indices. Only the object fibre
enters the science overlap tests. Both fibres gate the comparison maps.
"""
import csv
import json
from pathlib import Path
import pickle
from collections import Counter, defaultdict

import numpy as np
from astropy.io import fits
from scipy.optimize import least_squares
from scipy.special import ndtr

import GLOBALutils as gu
from lamp_reference import fibre_rms


C = 299792458.
GEOMETRY = (1, 8, 26, 25, 4096, 5, 7, True, True)
MIN_REPEATS = 5
OFFSET = 200.
SCATTER = 100.
# The supplementary fits do not use CERES's line acceptance decisions.
# Each tuple gives the first trace, second trace and catalogue wavelengths.
PROBES = ((10, 9, (6391.894825, 6396.497571, 6398.378424)),
          (8, 9, (6543.857136, 6547.527167, 6553.515529, 6560.687619)),
          (30, 29, (4105.995935,)))
COLUMNS = np.arange(4096)


def evaluate(coeff, pixels, traces):
    orders = np.asarray(traces) + 26.
    chebs = gu.Calculate_chebs(np.asarray(pixels), orders, order0=26, ntotal=25,
                               npix=4096, Inverse=True, nx=5, nm=7)
    return gu.Joint_Polynomial_Cheby(coeff, chebs, 5, 7) / orders


def profile_centre(flux, ivar, guess, separation=0.):
    """Fit pixel integrals, a free background and optionally a nearby peak."""
    n = 2 if separation else 1
    cols = np.arange(round(guess + min(0, separation)) - 4,
                     round(guess + max(0, separation)) + 5)
    if cols[0] < 0 or cols[-1] >= len(flux):
        return None
    cols = cols[np.isfinite(flux[cols]) & np.isfinite(ivar[cols]) & (ivar[cols] > 0)]
    if len(cols) < 2*n + 3:
        return None
    x, y, weight = cols - guess, flux[cols], np.sqrt(ivar[cols])
    centres = np.array([0., separation])[:n]
    background = np.percentile(y, 20)
    areas = np.maximum(np.interp(centres, x, y) - background, 1.) * 2.5

    def model(params):
        area, mu, sigma = params[:n], params[n:2*n], params[-2]
        lo = (x[:, None] - mu - .5) / sigma
        hi = lo + 1 / sigma
        g = ndtr(hi) - ndtr(lo)
        left = np.exp(-lo**2 / 2) / np.sqrt(2*np.pi)
        right = np.exp(-hi**2 / 2) / np.sqrt(2*np.pi)
        jac = np.column_stack([g, (left-right)*area/sigma,
                               ((lo*left-hi*right)*area/sigma).sum(axis=1), np.ones(len(x))])
        return (g @ area + params[-1] - y) * weight, jac * weight[:, None]

    width = min(1.95, .48*abs(separation)) if separation else 1.95
    bounds = (np.r_[np.zeros(n), centres-width, .35, -np.inf],
              np.r_[np.full(n, np.inf), centres+width, 2.4, np.inf])
    fit = least_squares(lambda p: model(p)[0], np.r_[areas, centres, 1., background],
                        jac=lambda p: model(p)[1], bounds=bounds, x_scale="jac", max_nfev=60)
    if not fit.success or fit.active_mask.any() or np.linalg.matrix_rank(fit.jac) < len(fit.x):
        return None
    errors = np.linalg.norm(np.linalg.pinv(fit.jac), axis=1)
    if not (fit.x[0] >= 5*errors[0] and 0 < errors[n] <= .2):
        return None
    return float(guess + fit.x[n])


def pixels(path, grids, drift, starts):
    """Remeasure even previously rejected features, once per lamp and trace."""
    values = {}
    with fits.open(path) as hd:
        frame = hd[0].data
        if frame.ndim != 3 or frame.shape[1:] != (3, 4096) or len(frame) < 33:
            raise ValueError("unexpected extraction geometry")
        for a, b, waves in PROBES:
            for t in (a, b):
                approx = grids[t] / (1 + drift/C)
                for wave in waves:
                    guess = np.interp(wave, approx, COLUMNS)
                    if not starts[t-8] <= guess < 4000:
                        continue
                    # A second free peak starts 0.20 Å bluewards of 6553.516.
                    sep = np.interp(wave-.20, approx, COLUMNS)-guess if wave == 6553.515529 else 0.
                    pos = profile_centre(frame[t, 1], frame[t, 2], guess, sep)
                    if pos is not None and starts[t-8] <= pos < 4000:
                        values[t, wave] = C*(np.interp(pos, COLUMNS, grids[t])/wave - 1) - drift
    return values


def catalogue(solution, grids, starts):
    """Measure residuals against one fixed map, without using the lamp's own fit."""
    x, w, t = (np.asarray(solution["All_" + key]) for key in
               ("Pixel_Centers", "Wavelengths", "Orders"))
    keep = (t >= 8) & (t <= 32) & (t == np.floor(t)) & (w > 0) & (x > 50) & (x < 4046)
    x, w, t = x[keep], w[keep], t[keep].astype(int)
    # Interpolate each pixel on the selected solution's native detector grid.
    i = x.astype(int)
    pred = grids[t, i] + (x-i)*(grids[t, i+1]-grids[t, i])
    residual = C*(pred/w-1)
    anchors = (t > 10) & np.isfinite(residual)
    if anchors.sum() < 50 or len(np.unique(t[anchors])) < 3:
        raise ValueError("too few lines for drift")
    drift = float(np.median(residual[anchors]))
    valid = (x >= starts[t-8]) & (x < 4000) & (abs(residual-drift) < 20000)
    keys = list(zip(t[valid].tolist(), w[valid].tolist()))
    counts = Counter(keys)
    return drift, {key: value for key, value in zip(keys, residual[valid]-drift) if counts[key] == 1}


def statistics(values):
    if not len(values):
        return dict(n=0, median_ms=None, scatter_ms=None, status="insufficient")
    centre = float(np.median(values))
    scatter = float(1.4826*np.median(np.abs(np.asarray(values)-centre)))
    flags = []
    if len(values) < MIN_REPEATS:
        flags.append("insufficient")
    else:
        if abs(centre) > OFFSET:
            flags.append("offset")
        if scatter > SCATTER:
            flags.append("unstable")
    return dict(n=len(values), median_ms=centre, scatter_ms=scatter, status="+".join(flags) or "ok")


def line_checks(samples, retained, source):
    """One vote per exposure. Pair on both transition and exposure before taking medians."""
    series = defaultdict(dict)
    if source == "pixels":
        for a, b, waves in PROBES:
            for wave in waves:
                for t in (a, b):
                    series[t, wave] = {}
    else:
        for key in retained:
            series[key] = {}
    for lamp, values in samples.items():
        for key, value in values.items():
            series[key][lamp] = value
    lines, pairs = [], []
    for (t, wave), data in sorted(series.items()):
        stats = statistics(list(data.values()))
        if len(samples) >= MIN_REPEATS and len(data) < len(samples)/2:
            stats["status"] = "rare" if stats["status"] == "ok" else stats["status"] + "+rare"
        lines.append(dict(source=source, trace=t, wave_A=wave, retained=(t, wave) in retained,
                          available=len(samples), **stats))
        # Orient the red and blue edge tests consistently with the paired study.
        if (t+1, wave) not in series:
            continue
        a, b = (t+1, t) if t in (9, 29) else (t, t+1)
        first, second = series[a, wave], series[b, wave]
        gaps = [first[k] - second[k] for k in first.keys() & second.keys()]
        pairs.append(dict(source=source, first=a, second=b, wave_A=wave, **statistics(gaps)))
    return lines, pairs


def region_checks(pairs):
    """Require corroboration from distinct transitions with repeatable paired offsets."""
    groups = defaultdict(list)
    for row in pairs:
        groups[row["source"], row["first"], row["second"]].append(row)
    result = []
    for (source, a, b), rows in groups.items():
        # Keep the pre-defined pixel probes together. Split wider catalogue
        # overlaps into groups spanning at most 20 Å.
        for group in neighbourhoods(sorted(rows, key=lambda row: row["wave_A"])):
            good = [r for r in group if r["n"] >= MIN_REPEATS and
                    r["scatter_ms"] <= max(SCATTER, abs(r["median_ms"]))]
            offsets = [r["median_ms"] for r in good]
            centre = float(np.median(offsets)) if offsets else None
            if len(good) < 2:
                status = "insufficient"
            elif min(offsets) < -OFFSET and max(offsets) > OFFSET:
                status = "conflicting"
            elif (abs(centre) > OFFSET and
                  sum(x * np.sign(centre) > OFFSET for x in offsets) >= 2):
                status = "disagreement"
            else:
                status = "unconfirmed" if any(abs(x) > OFFSET for x in offsets) else "ok"
            result.append(dict(source=source, first=a, second=b, start_A=group[0]["wave_A"],
                               end_A=group[-1]["wave_A"], transitions=len(good),
                               median_ms=centre, status=status))
    return result


def neighbourhoods(rows):
    group = []
    for row in rows:
        if group and row["wave_A"] - group[0]["wave_A"] > 20:
            yield group
            group = []
        group.append(row)
    if group:
        yield group


def map_checks(reference, alternatives, grids, starts):
    """Compare maps at identical pixels, removing one common shift per lamp."""
    cols = np.linspace(starts, 3999, 17).T
    traces = np.repeat(np.arange(8, 33), cols.shape[1])
    points = list(zip(traces.tolist(), cols.ravel().tolist()))
    # Include the exact wavelengths of the two previous edge investigations.
    probes = []
    for a, b, waves in PROBES:
        for wave in waves + ((6550.,) if a == 8 else ()):
            pos = [np.interp(wave, grids[t], COLUMNS) for t in (a, b)]
            if all(starts[t-8] <= x < 4000 for t, x in zip((a, b), pos)):
                probes.append((a, b, wave, len(points)))
                points.extend(zip((a, b), pos))
    t, x = np.asarray(points).T
    ref = evaluate(reference, x, t)
    anchors = (t > 10) & (x >= 400) & (x <= 3700)
    shifts = []
    for coeff in alternatives:
        ratio = evaluate(coeff, x, t) / ref
        shifts.append(C*(ratio/np.median(ratio[anchors])-1))
    shifts = np.asarray(shifts).reshape(len(shifts), len(points))
    grid = [dict(trace=trace, pixel=pix, wave_A=float(ref[i]), **statistics(shifts[:, i]))
            for i, (trace, pix) in enumerate(points[:len(traces)])]
    differential = [dict(first=a, second=b, wave_A=w,
                         **statistics(shifts[:, i]-shifts[:, i+1])) for a, b, w, i in probes]
    return grid, differential


def load_solution(directory, name):
    with (directory / (name + ".wavsolpars.pkl")).open("rb") as stream:
        return pickle.load(stream)


def lamp_row(name, solution, limit):
    rms = fibre_rms(solution)
    return dict(lamp=name, rms_ob_ms=rms[0] if np.isfinite(rms[0]) else None,
                rms_co_ms=rms[1] if np.isfinite(rms[1]) else None, passes_rms=bool(max(rms) < limit),
                solver=solution.get("wavelength_solver", "legacy"),
                fit=solution.get("line_fit", "legacy"))


def assess(selected, others, directory, starts, limit):
    """Keep archived comparison maps separate from the chosen reference."""
    grids = np.zeros((33, 4096))
    grids[8:] = evaluate(selected["p1"], np.tile(COLUMNS, 25),
                         np.repeat(np.arange(8, 33), 4096)).reshape(25, 4096)
    if not np.isfinite(grids[8:]).all() or not (np.diff(grids[8:]) > 0).all():
        raise ValueError("invalid or non-monotonic reference grid")
    retained = set(zip(np.asarray(selected["G_ord"], int).tolist(), selected["G_wav"].tolist()))
    catalogues, profiles, alternatives, lamps = {}, {}, [], []
    for name in sorted(set(others)):
        sol = load_solution(directory, name)
        row = lamp_row(name, sol, limit)
        coeff = np.asarray(sol["p1"])
        row.update(map_used=False, drift_ms=None, catalogue_lines=0, pixel_lines=0, issue="")
        if row["passes_rms"] and coeff.shape == (33,) and np.isfinite(coeff).all():
            alternatives.append(coeff)
            row["map_used"] = True
        lamps.append(row)
        try:
            drift, values = catalogue(sol, grids, starts)
            catalogues[name] = values
            row.update(drift_ms=drift, catalogue_lines=len(values))
            profiles[name] = pixels(directory / (name + ".spec.ob.fits.S"), grids, drift, starts)
            row["pixel_lines"] = len(profiles[name])
        except (OSError, KeyError, ValueError, np.linalg.LinAlgError) as exc:
            row["issue"] = str(exc)
    lines, pairs = line_checks(catalogues, retained, "catalogue")
    extra_lines, extra_pairs = line_checks(profiles, retained, "pixels")
    lines.extend(extra_lines)
    pairs.extend(extra_pairs)
    grid, differential = map_checks(selected["p1"], alternatives, grids, starts)
    summary = dict(other_lamps=len(lamps), catalogue_lamps=len(catalogues), pixel_lamps=len(profiles),
                   eligible_maps=len(alternatives), map_support="sufficient" if len(alternatives) >= MIN_REPEATS else "insufficient",
                   lamp_issues=sum(bool(row["issue"]) for row in lamps),
                   line_counts={s: Counter(r["status"] for r in lines if r["source"] == s)
                                for s in ("catalogue", "pixels")},
                   retained_lines_for_review=len({(r["trace"], r["wave_A"]) for r in lines
                                                  if r["retained"] and r["status"] not in ("ok", "insufficient")}),
                   map_grid_offsets=sum("offset" in r["status"] for r in grid),
                   map_differences=differential)
    return summary, dict(lamps=lamps, lines=lines, overlaps=pairs, maps=grid)


def check_night(names, reference, calibdir, dirout, starts, limit, geometry, *, selected=None):
    """Write sidecars only. The optional fixed solution supports controlled replays."""
    ref = Path(reference).stem
    others = {Path(name).stem for name in names} - {ref}
    summary = dict(method="feros-lamp-reliability-v1", reference=ref, diagnostic_only=True,
                   thresholds=dict(min_repeats=MIN_REPEATS, offset_ms=OFFSET,
                                   scatter_ms=SCATTER, fibre_rms_limit_ms=limit))
    tables = {}
    if geometry != GEOMETRY:
        summary.update(status="unsupported_geometry")
    else:
        directory = Path(calibdir)
        if selected is None:
            selected = load_solution(directory, ref)
        details, tables = assess(selected, others, directory, np.asarray(starts), limit)
        summary.update(status="assessed" if details["catalogue_lamps"] >= MIN_REPEATS else "insufficient",
                       selected=lamp_row(ref, selected, limit), **details)
    return write_report(dirout, summary, tables)


def write_report(dirout, summary, tables):
    """Apply the regional warning rule and save all evidence separately."""
    if tables:
        regions = region_checks(tables["overlaps"])
        tables["regions"] = regions
        summary["regions_for_review"] = [r for r in regions if r["status"] in ("disagreement", "conflicting")]
        summary["pixel_regions"] = [r for r in regions if r["source"] == "pixels"]
    output = Path(dirout) / "lamp_reliability"
    # A direct pipeline rerun can share a directory with a previous report.
    # Keep every report, including partially written ones.
    index = 1
    while True:
        try:
            output.mkdir(parents=True, exist_ok=False)
            break
        except FileExistsError:
            index += 1
            output = Path(dirout) / f"lamp_reliability_{index}"
    for name, rows in tables.items():
        if rows:
            with (output / (name + ".tsv")).open("x", newline="") as stream:
                writer = csv.DictWriter(stream, fieldnames=rows[0], delimiter="\t", lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)
    with (output / "summary.json").open("x") as stream:
        json.dump(summary, stream, indent=2, allow_nan=False)
        stream.write("\n")
    print("Lamp reliability (diagnostic only)", summary["status"], output / "summary.json")
    if tables:
        print("Regions for review", len(summary["regions_for_review"]),
              "retained lines for review", summary["retained_lines_for_review"],
              "other maps", summary["eligible_maps"], summary["map_support"],
              "incomplete lamps", summary["lamp_issues"])
        for r in summary["regions_for_review"]:
            print(f"  {r['source']} {r['first']}-{r['second']} "
                  f"{r['start_A']:.2f}–{r['end_A']:.2f} Å  {r['status']}  "
                  f"{r['median_ms']:+.0f} m/s across {r['transitions']} lines")
    return summary
