#!/usr/bin/env python3
"""Sanity checks on the native Yin-Yang netCDF files that CanAM writes inline (canam_ncout).

Written for the first runs with ncout_format = 'NC' or 'BOTH' (Phase 3 of
docs/source/development_plans/inline_netcdf_output.md). It needs no FST reference and
no ECCC tools: only numpy and netCDF4.

For every file matching *_yy.nc under the given directories (searched recursively):

* the name follows decision D6,
  <expname>_<freq>_<startdate>_<enddate>_<VAR>[_plev|_dlev|_<token>][_<op>]_yy.nc, and
  agrees with the global attributes expname and frequency;
* the file holds one data variable, named VAR, with dimensions (time, [level,] panel, y, x),
  _FillValue, and the cell_methods of the operation in the name;
* the time axis is noleap, strictly increasing, and evenly spaced at the frequency of the
  name (hours, days or steps; in monthly and yearly files every record is at 00:00 on
  the first of a month); time_bnds exist exactly for the operations other than inst,
  are not reversed, contain the time and do not overlap;
* every record belongs to the month of the file (the model's rule: the midpoint of the
  time bounds, or the time minus a fraction of a step for instantaneous values, except at
  the run start), and the start and end dates of the name are the first and last day of
  data;
* the data contain no NaN, no infinity and (unless --allow-fill) no fill value;
* consecutive monthly files of one variable continue the time axis without a gap;
* the grid (lon, lat, cell corners, cell_area, yy_weight) is the same in every file,
  within range, and sum(cell_area * yy_weight) is the area of the sphere of radius
  --radius (default: the Earth radius used by GEM, 6371220 m).

Each file gets one line: status, variable, records x levels, first and last time, and the
minimum, maximum and area-weighted global mean of the data. Problems are listed under it.

Usage:
    check_ncout_files.py DIR [DIR ...] [--radius 6371220] [--allow-fill] [--no-data]

Exit status: 0 if every check passed (warnings allowed), 1 otherwise, 2 if no file found.
"""

import argparse
import fnmatch
import hashlib
import math
import os
import re
import sys

try:
    import numpy as np
    import netCDF4
except ImportError as error:  # pragma: no cover - depends on the environment
    sys.exit(f"check_ncout_files.py needs numpy and netCDF4: {error}")

MONTH_DAYS = [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
MONTH_START = [sum(MONTH_DAYS[:m]) for m in range(12)]
GRID_VARS = ["lon", "lat", "lon_vertices", "lat_vertices", "cell_area", "yy_weight"]
CELL_METHODS = {"mean": "time: mean", "inst": "time: point", "max": "time: maximum",
                "min": "time: minimum", "sum": "time: sum"}
NAME_RE = re.compile(r"^(?P<exp>.+)_(?P<freq>\d+(?:ts|h|d|m|y)|fx)_(?P<start>\d{8})_(?P<end>\d{8})_"
                     r"(?P<var>[A-Za-z0-9]+)(?P<tags>(?:_[A-Za-z0-9]+)*?)_yy\.nc$")
UNITS_RE = re.compile(r"^days since (\d+)-(\d+)-(\d+)(?:[ T](\d+):(\d+):(\d+(?:\.\d*)?))?\s*$")
TIME_TOL = 1.0e-6   # days (0.09 s): tolerance on times and the shift used for instantaneous values


def noleap_day(year, month, day):
    """Absolute day number of a date in the noleap calendar."""
    return year * 365 + MONTH_START[month - 1] + day - 1


def noleap_date(abs_day):
    """[year, month, day] of an absolute (fractional) day number in the noleap calendar."""
    whole = math.floor(abs_day + 1.0e-9)
    year, day_of_year = divmod(whole, 365)
    month = 12
    while MONTH_START[month - 1] > day_of_year:
        month -= 1
    return year, month, day_of_year - MONTH_START[month - 1] + 1


def ymd_string(ymd):
    return f"{ymd[0]:04d}{ymd[1]:02d}{ymd[2]:02d}"


def parse_ymd(text):
    return int(text[:-4]), int(text[-4:-2]), int(text[-2:])


class Report:
    """Problems found in one file."""

    def __init__(self):
        self.errors = []
        self.warnings = []

    def error(self, message):
        self.errors.append(message)

    def warn(self, message):
        self.warnings.append(message)


def freq_spacing(freq):
    """Record spacing in days for a frequency token, None if not fixed (steps, months, fx)."""
    match = re.fullmatch(r"(\d+)(h|d)", freq)
    if not match:
        return None
    count = int(match.group(1))
    return count / 24.0 if match.group(2) == "h" else float(count)


def time_reference(time_var, report):
    """Absolute noleap day of the time origin, from the units attribute."""
    units = getattr(time_var, "units", "")
    calendar = getattr(time_var, "calendar", "")
    if calendar not in ("noleap", "365_day"):
        report.error(f"time calendar is '{calendar}', expected noleap")
    match = UNITS_RE.match(units)
    if not match:
        report.error(f"cannot read the time units '{units}'")
        return None
    year, month, day = (int(match.group(i)) for i in (1, 2, 3))
    seconds = 0.0
    if match.group(4) is not None:
        seconds = int(match.group(4)) * 3600 + int(match.group(5)) * 60 + float(match.group(6))
    return noleap_day(year, month, day) + seconds / 86400.0


def grid_digest(ds):
    """Hash of the grid variables, to compare grids between files."""
    digest = hashlib.sha256()
    for name in GRID_VARS:
        if name in ds.variables:
            digest.update(name.encode())
            digest.update(np.ascontiguousarray(ds.variables[name][...]).tobytes())
    return digest.hexdigest()


def check_grid(ds, radius, report):
    """Ranges of the grid variables and the total area; returns the effective radius."""
    missing = [name for name in GRID_VARS if name not in ds.variables]
    if missing:
        report.error(f"grid variables missing: {' '.join(missing)}")
        return None
    lon = ds.variables["lon"][...]
    lat = ds.variables["lat"][...]
    lonv = ds.variables["lon_vertices"][...]
    latv = ds.variables["lat_vertices"][...]
    area = ds.variables["cell_area"][...]
    weight = ds.variables["yy_weight"][...]
    for name, values, low, high in (("lon", lon, -180.0, 180.0), ("lon_vertices", lonv, -180.0, 180.0),
                                    ("lat", lat, -90.0, 90.0), ("lat_vertices", latv, -90.0, 90.0),
                                    ("yy_weight", weight, 0.0, 1.0)):
        if not np.all(np.isfinite(values)):
            report.error(f"{name} has non-finite values")
        elif values.min() < low - 1.0e-9 or values.max() > high + 1.0e-9:
            report.error(f"{name} outside [{low}, {high}]: {values.min()} to {values.max()}")
    if not np.all(area > 0.0):
        report.error("cell_area has values <= 0")
    if ds.dimensions["panel"].size != 2:
        report.error(f"panel dimension is {ds.dimensions['panel'].size}, expected 2")
    total = float(np.sum(area * weight))
    r_eff = math.sqrt(total / (4.0 * math.pi))
    if radius > 0.0 and abs(r_eff / radius - 1.0) > 1.0e-5:
        report.error(f"sum(cell_area*yy_weight) gives a radius of {r_eff:.2f} m, expected {radius:.2f} m")
    return r_eff


def scan_data(var, weight_area, report, allow_fill):
    """Minimum, maximum and area-weighted mean over all records and levels."""
    var.set_auto_maskandscale(False)
    fill = getattr(var, "_FillValue", None)
    vmin, vmax = math.inf, -math.inf
    wsum, vsum = 0.0, 0.0
    nfill, nbad = 0, 0
    for t in range(var.shape[0]):
        values = np.asarray(var[t], dtype=np.float64)
        bad = ~np.isfinite(values)
        isfill = np.zeros(values.shape, dtype=bool) if fill is None else (values == float(fill))
        nbad += int(bad.sum())
        nfill += int(isfill.sum())
        good = ~(bad | isfill)
        if good.any():
            vmin = min(vmin, float(values[good].min()))
            vmax = max(vmax, float(values[good].max()))
            w = np.broadcast_to(weight_area, values.shape)
            wsum += float(np.sum(w[good]))
            vsum += float(np.sum((w * np.where(good, values, 0.0))[good]))
    if nbad:
        report.error(f"{nbad} NaN or infinite values")
    if nfill:
        (report.warn if allow_fill else report.error)(f"{nfill} fill values")
    if wsum == 0.0:
        report.error("no valid data")
        return None
    return vmin, vmax, vsum / wsum


def check_file(path, args, report):
    """All checks on one file; returns a summary dict for the cross-file checks."""
    name = os.path.basename(path)
    info = {"path": path, "name": name}
    match = NAME_RE.match(name)
    if not match:
        report.error("file name does not follow <exp>_<freq>_<start>_<end>_<VAR>[_<tags>]_yy.nc")
        return info
    exp, freq, var_name = match.group("exp"), match.group("freq"), match.group("var")
    tags = [t for t in match.group("tags").split("_") if t]
    operation = "mean"
    if tags and tags[-1] in ("inst", "max", "min", "sum"):
        operation = tags.pop()
    info.update(exp=exp, freq=freq, var=var_name, key=(exp, freq, var_name, tuple(tags), operation))
    try:
        start_ymd, end_ymd = parse_ymd(match.group("start")), parse_ymd(match.group("end"))
        noleap_day(*start_ymd), noleap_day(*end_ymd)
    except (IndexError, ValueError):
        report.error("bad dates in the file name")
        return info
    if (start_ymd[:2] != end_ymd[:2] or not 1 <= start_ymd[2] <= end_ymd[2]
            or end_ymd[2] > MONTH_DAYS[end_ymd[1] - 1]):
        report.error("the start and end dates of the name are not in one month, in order")

    try:
        ds = netCDF4.Dataset(path)
    except OSError as error:
        report.error(f"cannot open: {error}")
        return info
    with ds:
        ds.set_auto_mask(False)
        if getattr(ds, "expname", None) != exp:
            report.error(f"global attribute expname = {getattr(ds, 'expname', None)!r}, name has {exp!r}")
        if getattr(ds, "frequency", None) != freq:
            report.error(f"global attribute frequency = {getattr(ds, 'frequency', None)!r}, name has {freq!r}")
        if not str(getattr(ds, "Conventions", "")).startswith("CF-"):
            report.error("no CF Conventions attribute")

        data_vars = [v for v in ds.variables.values()
                     if v.dimensions[-3:] == ("panel", "y", "x") and "time" in v.dimensions]
        if len(data_vars) != 1:
            report.error(f"{len(data_vars)} data variables, expected 1: {[v.name for v in data_vars]}")
            return info
        var = data_vars[0]
        if var.name != var_name:
            report.error(f"data variable is {var.name}, file name says {var_name}")
        dims = var.dimensions
        if dims[0] != "time" or len(dims) not in (4, 5):
            report.error(f"dimensions {dims}, expected (time, [level,] panel, y, x)")
        nlev = var.shape[1] if len(dims) == 5 else 1
        info["levels"] = nlev
        if len(dims) == 5:
            if dims[1] not in ds.variables:
                report.error(f"no coordinate variable for the level dimension {dims[1]}")
            else:
                levels = ds.variables[dims[1]][...]
                if not (np.all(np.diff(levels) > 0) or np.all(np.diff(levels) < 0)):
                    report.warn(f"level coordinate {dims[1]} is not monotonic")
        if not hasattr(var, "_FillValue"):
            report.error("no _FillValue")
        methods = getattr(var, "cell_methods", "")
        if methods != CELL_METHODS[operation]:
            report.error(f"cell_methods '{methods}', expected '{CELL_METHODS[operation]}' ({operation})")
        if not hasattr(var, "long_name"):
            report.warn("no long_name attribute")
        # No units attribute is by design for values kept in FST units (REGPHY, custom conversions)
        info["units"] = getattr(var, "units", "-")

        # Time axis
        time_var = ds.variables["time"]
        times = np.asarray(time_var[...], dtype=np.float64)
        info["nrec"] = times.size
        origin = time_reference(time_var, report)
        if times.size == 0:
            report.error("no records")
            return info
        if origin is None:
            return info
        abs_times = origin + times
        info["abs_times"] = abs_times
        if times.size > 1 and not np.all(np.diff(times) > 0.0):
            report.error("time is not strictly increasing")
        spacing = freq_spacing(freq)
        if times.size > 1:
            steps = np.diff(times)
            if spacing is not None and np.max(np.abs(steps - spacing)) > TIME_TOL:
                report.error(f"record spacing {steps.min():.6g} to {steps.max():.6g} days, frequency {freq} "
                             f"means {spacing:.6g}")
            elif spacing is None and freq.endswith("ts") and np.ptp(steps) > TIME_TOL:
                report.error(f"record spacing is not constant: {steps.min():.6g} to {steps.max():.6g} days")
            if spacing is None and freq.endswith("ts"):
                spacing = float(np.median(steps))
        info["spacing"] = spacing
        if freq == "fx" and times.size != 1:
            report.error(f"{times.size} records in a fixed (fx) file, expected 1")
        if freq[-1] in "my":
            off = [t for t in abs_times if noleap_date(t + TIME_TOL)[2] != 1 or
                   abs(t - noleap_day(*noleap_date(t + TIME_TOL))) > TIME_TOL]
            if off:
                report.error(f"{len(off)} record(s) of a {freq} file not at 00:00 on the first of a month, "
                             f"e.g. {date_time_string(off[0])}")

        bounds_name = getattr(time_var, "bounds", None)
        if operation == "inst":
            if bounds_name is not None:
                report.error("time bounds on an instantaneous field")
            instants = np.where(times == 0.0, abs_times, abs_times - TIME_TOL)
            days_first = instants
            days_last = instants
        else:
            if bounds_name is None or bounds_name not in ds.variables:
                report.error(f"no time bounds for a {operation} field")
                return info
            bnds = origin + np.asarray(ds.variables[bounds_name][...], dtype=np.float64)
            if bnds.shape != (times.size, 2):
                report.error(f"time bounds have shape {bnds.shape}")
                return info
            if np.any(bnds[:, 1] < bnds[:, 0]):
                report.error("reversed time bounds")
            if np.any(abs_times < bnds[:, 0] - TIME_TOL) or np.any(abs_times > bnds[:, 1] + TIME_TOL):
                report.error("time outside its bounds")
            if times.size > 1:
                gap = bnds[1:, 0] - bnds[:-1, 1]
                if np.any(gap < -TIME_TOL):
                    (report.warn if operation == "sum" else report.error)(
                        "time bounds overlap (an interval that is not reset at each output?)")
                elif np.any(gap > TIME_TOL):
                    report.warn("time bounds leave gaps between records")
            instants = 0.5 * (bnds[:, 0] + bnds[:, 1])
            days_first = bnds[:, 0]
            days_last = np.maximum(bnds[:, 0], bnds[:, 1] - TIME_TOL)
            info["bnds"] = bnds

        months = {noleap_date(t)[:2] for t in instants}
        if months != {tuple(start_ymd[:2])}:
            report.error(f"records of months {sorted(months)} in a file of {start_ymd[0]:04d}-{start_ymd[1]:02d}")
        data_first = min(noleap_date(t) for t in days_first)
        data_last = max(noleap_date(t) for t in days_last)
        if tuple(data_first) != tuple(start_ymd) or tuple(data_last) != tuple(end_ymd):
            report.error(f"data cover {ymd_string(data_first)} to {ymd_string(data_last)}, name says "
                         f"{ymd_string(start_ymd)} to {ymd_string(end_ymd)}")
        info["first"] = abs_times[0]
        info["last"] = abs_times[-1]

        # Grid and data
        info["radius"] = check_grid(ds, args.radius, report)
        if info["radius"] is not None:
            info["grid"] = grid_digest(ds)
            if not args.no_data:
                w = np.asarray(ds.variables["cell_area"][...] * ds.variables["yy_weight"][...], dtype=np.float64)
                info["stats"] = scan_data(var, w, report, args.allow_fill)
    return info


def date_time_string(abs_day):
    ymd = noleap_date(abs_day)
    seconds = round((abs_day - math.floor(abs_day + 1.0e-9)) * 86400.0)
    seconds = min(max(seconds, 0), 86399)
    return f"{ymd_string(ymd)} {seconds // 3600:02d}:{seconds // 60 % 60:02d}"


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("dirs", nargs="+", help="directories with the netCDF files (searched recursively)")
    parser.add_argument("--pattern", default="*_yy.nc", help="file-name pattern (default: *_yy.nc)")
    parser.add_argument("--radius", type=float, default=6371220.0,
                        help="sphere radius in m for the area check (default 6371220; 0 to skip)")
    parser.add_argument("--allow-fill", action="store_true", help="fill values are a warning, not an error")
    parser.add_argument("--no-data", action="store_true", help="skip reading the data (faster)")
    parser.add_argument("--quiet", action="store_true", help="print only files with problems and the summary")
    args = parser.parse_args()

    paths = []
    for root in args.dirs:
        for directory, _, names in os.walk(root):
            paths += [os.path.join(directory, n) for n in names if fnmatch.fnmatch(n, args.pattern)]
    paths.sort(key=os.path.basename)
    if not paths:
        print(f"no files matching {args.pattern} under {' '.join(args.dirs)}")
        return 2

    infos, reports = [], []
    for path in paths:
        report = Report()
        info = check_file(path, args, report)
        infos.append(info)
        reports.append(report)

    # Consecutive files of one variable continue the time axis
    series = {}
    for info, report in zip(infos, reports):
        if "key" in info and "first" in info:
            series.setdefault(info["key"], []).append((info, report))
    for key, members in series.items():
        members.sort(key=lambda m: m[0]["first"])
        for (prev, _), (curr, report) in zip(members, members[1:]):
            if curr["first"] <= prev["last"] + TIME_TOL:
                report.error(f"time overlaps the previous file {prev['name']}")
                continue
            spacing = prev.get("spacing") or curr.get("spacing")
            if spacing is not None and abs(curr["first"] - prev["last"] - spacing) > TIME_TOL:
                report.error(f"gap of {curr['first'] - prev['last']:.6g} days after {prev['name']} "
                             f"(record spacing {spacing:.6g})")
            elif spacing is None and key[1] == "1m":
                ym_prev = noleap_date(prev["last"] - TIME_TOL)[:2]
                ym_curr = noleap_date(curr["last"] - TIME_TOL)[:2]
                if (ym_curr[0] * 12 + ym_curr[1]) - (ym_prev[0] * 12 + ym_prev[1]) != 1:
                    report.error(f"months not consecutive after {prev['name']}")

    # One grid in all files
    grids = {}
    for info in infos:
        if "grid" in info:
            grids.setdefault(info["grid"], []).append(info["name"])
    if len(grids) > 1:
        majority = max(grids, key=lambda g: len(grids[g]))
        for info, report in zip(infos, reports):
            if info.get("grid") not in (None, majority):
                report.error(f"grid differs from the grid of {grids[majority][0]} and {len(grids[majority]) - 1} "
                             "other file(s)")

    nfail = nwarn = 0
    width = max(len(info["name"]) for info in infos)
    for info, report in zip(infos, reports):
        status = "FAIL" if report.errors else ("WARN" if report.warnings else "ok")
        nfail += bool(report.errors)
        nwarn += bool(report.warnings) and not report.errors
        if args.quiet and status == "ok":
            continue
        line = f"{status:4s}  {info['name']:{width}s}"
        if "nrec" in info:
            line += f"  {info['nrec']:4d} x {info.get('levels', 1):3d}"
        if "first" in info:
            line += f"  {date_time_string(info['first'])} .. {date_time_string(info['last'])}"
        stats = info.get("stats")
        if stats:
            line += f"  min {stats[0]: .5g}  max {stats[1]: .5g}  mean {stats[2]: .5g}"
        if "units" in info:
            line += f"  [{info['units']}]"
        print(line)
        for message in report.errors:
            print(f"        ERROR: {message}")
        for message in report.warnings:
            print(f"        warning: {message}")

    radii = sorted({round(info["radius"], 2) for info in infos if info.get("radius")})
    print(f"\n{len(infos)} file(s), {len({i['key'] for i in infos if 'key' in i})} series; "
          f"{nfail} failed, {nwarn} with warnings; {len(grids)} grid(s)"
          + (f", radius from the cell areas {', '.join(f'{r:.2f}' for r in radii)} m" if radii else ""))
    return 1 if nfail else 0


if __name__ == "__main__":
    sys.exit(main())
