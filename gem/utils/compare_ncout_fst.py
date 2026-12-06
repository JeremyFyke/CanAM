#!/usr/bin/env python3
"""Compare CanAM's inline netCDF output with the FST output of the same run (ncout_format = 'BOTH').

The validation of Phase 3 of docs/source/development_plans/inline_netcdf_output.md. Every record
(time and level) of every native Yin-Yang file (*_yy.nc under NCDIR, searched recursively) is
matched with the FST record of the same variable, valid time and level, and compared:

* fields that GEM writes to FST in its usual non-SI units (UU, VV, UV in knots, TT, VT, TD in
  degC, GZ in dam, P0, PX, PT, PN in hPa) are converted to the netCDF units (files whose
  variable has units) and must agree within --tol-scaled (relative; the netCDF values are
  computed from the model values in double precision);
* the wind pairs that the model turns to east and north (UU/VV and the physics pairs) are
  turned the same way here with librmn, and must agree within --tol-wind of the largest wind
  speed of the plane; the wind speed is compared too, which does not depend on the rotation;
* every other field must be bit-identical (within the packing error if the FST record is
  packed: nbits < 32);
* the netCDF grid is the FST grid without its outer rows and columns (physics window): the
  FST plane is cropped to the netCDF shape, and lat/lon are compared with librmn's.

Records are matched by valid time (dateo + npas * deet, in the calendar of the netCDF time
axis) and level: model levels by value, pressure levels in hPa (ip1 rounds them to whole hPa
above 100 hPa: the nearest level within 0.5 hPa), the planes of multi-plane
physics fields (soil layers, PFTs, tiles) in ip1 order. A file without level axis (2-D,
near-surface diagnostic level, lowest model level) takes the best-matching FST record of
its variable at that time. Every netCDF record must have a match, and every FST data record
(not grid descriptors) must have a netCDF counterpart.

FST input: FST files or directories (searched recursively), e.g. the rebuilt GEM output of
the month (`<RUNPATH>/<prefix>gem...`, with model/ and pres/ subdirectories) or the model's
raw output tree. Reading FST needs rpnpy (ECCC). With --dump, the inputs are instead files
written by `fst_dump FST OUT --meta` (CanAM/gem/ncout/devtools/gfortran_dcmip), for testing
without rpnpy.

Usage:
    compare_ncout_fst.py NCDIR FST [FST ...] [--dump] [--quiet] [--tol-scaled 5e-7]
                         [--tol-wind 2e-6] [--ignore NAME,NAME] [--pattern '*_yy.nc']

Exit status: 0 if every check passed, 1 otherwise, 2 if no input was found.
"""

import argparse
import datetime
import fnmatch
import math
import os
import re
import sys
from collections import OrderedDict, defaultdict

try:
    import numpy as np
    import netCDF4
except ImportError as error:  # pragma: no cover - depends on the environment
    sys.exit(f"compare_ncout_fst.py needs numpy and netCDF4: {error}")

KNOT = 0.514791   # m s-1 per knot (GEM knams_8)
TCDK = 273.15     # GEM tcdk_8

# FST unit -> netCDF unit, for GEM dynamics fields with GEM's default FST conversion
# (out_ncout.F90, describe). Only applied when the netCDF variable has units.
SCALED = {
    "UU": ("knots to m s-1", KNOT, 0.0), "VV": ("knots to m s-1", KNOT, 0.0),
    "UV": ("knots to m s-1", KNOT, 0.0),
    "TT": ("degC to K", 1.0, TCDK), "VT": ("degC to K", 1.0, TCDK), "TD": ("degC to K", 1.0, TCDK),
    "GZ": ("dam to m", 10.0, 0.0),
    "P0": ("hPa to Pa", 100.0, 0.0), "PX": ("hPa to Pa", 100.0, 0.0),
    "PT": ("hPa to Pa", 100.0, 0.0), "PN": ("hPa to Pa", 100.0, 0.0),
    "ME": ("same units, converted in double precision", 1.0, 0.0),
}

# Wind pairs turned to east and north by the model (out_ncout.F90, WIND_PAIRS)
WIND_PAIRS = [("UU", "VV"), ("SU", "SV"), ("UFS", "VFS"), ("OUFS", "OVFS"), ("UFSI", "VFSI"),
              ("UFSO", "VFSO"), ("UFII", "VFII"), ("SUL", "SVL"), ("UAI", "VAI"), ("3H22", "3H23"),
              ("3H35", "3H36"), ("SWXU", "SWXV"), ("6H07", "6H08"), ("6I02", "6I03"),
              ("1I02", "1I03"), ("1I04", "1I05"), ("IT01", "IT02"), ("IT03", "IT04"),
              ("6I07", "6I08")]
PARTNER, COMPONENT = {}, {}
for _u, _v in WIND_PAIRS:
    PARTNER[_u], PARTNER[_v] = _v, _u
    COMPONENT[_u], COMPONENT[_v] = 0, 1

DESCRIPTORS = {">>", "^^", "^>", "!!", "HY", "LAT", "LON", "R11", "R12", "R21", "R22"}
CATEGORY_AXES = ("sdepth", "vegtype", "level")
NAME_RE = re.compile(r"^(?P<exp>.+)_(?P<freq>\d+(?:ts|h|d|m|y)|fx)_(?P<start>\d{8})_(?P<end>\d{8})_"
                     r"(?P<var>[A-Za-z0-9]+)(?P<tags>(?:_[A-Za-z0-9]+)*?)_yy\.nc$")
UNITS_RE = re.compile(r"^days since (\d+)-(\d+)-(\d+)(?:[ T](\d+):(\d+):(\d+)(?:\.\d*)?)?\s*$")
MONTH_START = [0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334]
EPS32 = 2.0 ** -24


# --------------------------------------------------------------------------------------
# Time

class Calendar:
    """Seconds between dates in the calendar of the netCDF time axis (noleap or standard)."""

    def __init__(self, name, ref):
        name = (name or "standard").lower()
        if name in ("noleap", "365_day"):
            self.noleap = True
        elif name in ("standard", "gregorian", "proleptic_gregorian"):
            self.noleap = False
        else:
            raise ValueError(f"calendar {name} is not supported")
        self.name = name
        self.ref = self.seconds(*ref)

    def seconds(self, year, month, day, hour=0, minute=0, second=0):
        if self.noleap:
            days = year * 365 + MONTH_START[month - 1] + day - 1
        else:
            days = datetime.date(year, month, day).toordinal()
        return days * 86400 + hour * 3600 + minute * 60 + second

    def since_ref(self, yyyymmdd, hhmmss):
        y, md = divmod(yyyymmdd, 10000)
        m, d = divmod(md, 100)
        hh, mmss = divmod(hhmmss, 10000)
        mi, ss = divmod(mmss, 100)
        return self.seconds(y, m, d, hh, mi, ss) - self.ref


def show_time(cal, seconds):
    """Readable date of seconds since the reference (for messages)."""
    days, rest = divmod(seconds + cal.ref, 86400)
    if cal.noleap:
        year, doy = divmod(days, 365)
        month = max(m for m in range(1, 13) if MONTH_START[m - 1] <= doy)
        day = doy - MONTH_START[month - 1] + 1
    else:
        date = datetime.date.fromordinal(days)
        year, month, day = date.year, date.month, date.day
    return f"{year:04d}-{month:02d}-{day:02d} {rest // 3600:02d}:{rest % 3600 // 60:02d}"


# --------------------------------------------------------------------------------------
# FST records

class Record:
    __slots__ = ("name", "typvar", "etiket", "ni", "nj", "ip1", "ip2", "ip3", "npas", "deet",
                 "kind", "level", "nbits", "datyp", "ymd", "hms", "grid", "src", "handle",
                 "time", "used")

    def describe(self):
        return (f"{self.name} ip1={self.ip1} ({self.level:g}, kind {self.kind}) ip2={self.ip2} "
                f"ip3={self.ip3} npas={self.npas} in {self.src}")


class Geometry:
    """lat, lon and the east/north rotation (ue = r11 u + r12 v, vn = r21 u + r22 v) of a grid,
    as (ni, nj) arrays."""

    def __init__(self, lat, lon, r11, r12, r21, r22):
        self.lat, self.lon = lat, lon
        self.r = (r11, r12, r21, r22)


class RpnpySource:
    """FST files read with rpnpy (ECCC)."""

    def __init__(self, paths, noleap, max_open=32):
        try:
            import rpnpy.librmn.all as rmn
        except ImportError as error:
            sys.exit("compare_ncout_fst.py: reading FST needs rpnpy (python -c 'import rpnpy.librmn.all' "
                     f"must work), or use --dump: {error}")
        self.rmn = rmn
        try:
            rmn.fstopt(rmn.FSTOP_MSGLVL, rmn.FSTOPI_MSG_CATAST)
        except Exception:
            pass
        if noleap:
            rmn.ignore_leapyear()
        self.units = OrderedDict()
        self.max_open = max_open
        self.geometry = {}
        self.records = []
        self.files = []
        for path in expand_paths(paths):
            if os.path.getsize(path) > 0 and rmn.isFST(path):
                self.files.append(path)
        for path in self.files:
            unit, keys = self.open(path)
            for index, key in enumerate(keys):
                prm = rmn.fstprm(key)
                name = prm["nomvar"].strip()
                if name in DESCRIPTORS or prm["nk"] != 1 or prm["datyp"] % 64 not in (1, 5, 6):
                    continue
                rec = Record()
                rec.name, rec.typvar, rec.etiket = name, prm["typvar"].strip(), prm["etiket"].strip()
                rec.ni, rec.nj = prm["ni"], prm["nj"]
                rec.ip1, rec.ip2, rec.ip3 = prm["ip1"], prm["ip2"], prm["ip3"]
                rec.npas, rec.deet = prm["npas"], prm["deet"]
                rec.nbits, rec.datyp = prm["nbits"], prm["datyp"] % 64
                level, kind = rmn.convertIp(rmn.CONVIP_DECODE, prm["ip1"])
                rec.level, rec.kind = float(level), int(kind)
                ymd, hms = rmn.newdate(rmn.NEWDATE_STAMP2PRINT, prm["dateo"])
                rec.ymd, rec.hms = int(ymd), int(hms) // 100
                rec.grid = (prm["ni"], prm["nj"], prm["grtyp"], prm["ig1"], prm["ig2"], prm["ig3"], prm["ig4"])
                rec.src, rec.handle, rec.used = path, index, False
                self.records.append(rec)
                if rec.grid not in self.geometry:
                    self.geometry[rec.grid] = self.make_geometry(rec.grid, unit)

    def open(self, path):
        if path in self.units:
            self.units.move_to_end(path)
            return self.units[path]
        while len(self.units) >= self.max_open:
            _, (unit, _) = self.units.popitem(last=False)
            self.rmn.fstcloseall(unit)
        unit = self.rmn.fstopenall(path, self.rmn.FST_RO)
        keys = self.rmn.fstinl(unit)
        self.units[path] = (unit, keys)
        return unit, keys

    def load(self, rec):
        _, keys = self.open(rec.src)
        data = self.rmn.fstluk(keys[rec.handle])["d"]
        return np.reshape(np.asarray(data, dtype=np.float64), (rec.ni, rec.nj), order="F")

    def make_geometry(self, grid, unit):
        rmn = self.rmn
        ni, nj, grtyp, ig1, ig2, ig3, ig4 = grid
        try:
            gid = rmn.ezqkdef(ni, nj, grtyp, ig1, ig2, ig3, ig4, unit)
            subs = list(rmn.ezget_subgridids(gid)) if rmn.ezget_nsubgrids(gid) > 1 else [gid]
            parts = []
            for sub in subs:
                ll = rmn.gdll(sub)
                lat = np.asfortranarray(ll["lat"], dtype=np.float32)
                lon = np.asfortranarray(ll["lon"], dtype=np.float32)
                cols = []
                for uv in ((1.0, 0.0), (0.0, 1.0)):
                    uu = np.asfortranarray(np.full(lat.shape, uv[0], dtype=np.float32))
                    vv = np.asfortranarray(np.full(lat.shape, uv[1], dtype=np.float32))
                    out = rmn.gdwdfuv(sub, uu, vv, lat, lon)
                    spd, wd = (out["spd"], out["wd"]) if isinstance(out, dict) else out
                    spd = np.asarray(spd, dtype=np.float64)
                    wd = np.radians(np.asarray(wd, dtype=np.float64))
                    # meteorological direction (where the wind comes from) -> east, north
                    cols.append((-spd * np.sin(wd), -spd * np.cos(wd)))
                (r11, r21), (r12, r22) = cols
                parts.append([np.asarray(lat, np.float64), np.asarray(lon, np.float64), r11, r12, r21, r22])
            return Geometry(*[np.concatenate([p[i] for p in parts], axis=1) for i in range(6)])
        except Exception as error:   # the grid is then not compared, and winds of it fail
            print(f"WARNING: no geometry for FST grid {grid}: {error}")
            return None


class DumpSource:
    """Files written by fst_dump FST OUT --meta (testing without rpnpy)."""

    HEADER = np.dtype([("name", "S4"), ("typvar", "S2"), ("etiket", "S12"), ("i", "<i4", 13), ("level", "<f4")])

    def __init__(self, paths, noleap):
        self.records, self.geometry, self.files = [], {}, []
        for path in expand_paths(paths):
            with open(path, "rb") as f:
                if f.read(8) != b"FSTDUMP2":
                    continue
            self.files.append(path)
            size = os.path.getsize(path)
            pos = 8
            geo = {}
            with open(path, "rb") as f:
                while pos < size:
                    f.seek(pos)
                    head = np.frombuffer(f.read(self.HEADER.itemsize), self.HEADER)[0]
                    ni, nj = int(head["i"][0]), int(head["i"][1])
                    data_pos = pos + self.HEADER.itemsize
                    pos = data_pos + 4 * ni * nj
                    name = head["name"].decode().strip()
                    if name in ("LAT", "LON", "R11", "R12", "R21", "R22"):
                        f.seek(data_pos)
                        geo[name] = np.fromfile(f, "<f4", ni * nj).reshape((ni, nj), order="F").astype(np.float64)
                        if len(geo) == 6:
                            self.geometry[(ni, nj)] = Geometry(geo["LAT"], geo["LON"], geo["R11"], geo["R12"],
                                                               geo["R21"], geo["R22"])
                            geo = {}
                        continue
                    if name in DESCRIPTORS:
                        continue
                    i = [int(x) for x in head["i"]]
                    rec = Record()
                    rec.name, rec.typvar, rec.etiket = name, head["typvar"].decode().strip(), head["etiket"].decode().strip()
                    rec.ni, rec.nj, rec.ip1, rec.ip2, rec.ip3, rec.npas, rec.deet = i[0:7]
                    rec.kind, rec.nbits, rec.datyp, rec.ymd, rec.hms = i[8:13]
                    rec.level = float(head["level"])
                    rec.grid = (ni, nj)
                    rec.src, rec.handle, rec.used = path, data_pos, False
                    self.records.append(rec)

    def load(self, rec):
        with open(rec.src, "rb") as f:
            f.seek(rec.handle)
            return np.fromfile(f, "<f4", rec.ni * rec.nj).reshape((rec.ni, rec.nj), order="F").astype(np.float64)


def expand_paths(paths):
    for path in paths:
        if os.path.isdir(path):
            for root, dirs, files in os.walk(path, followlinks=True):
                dirs.sort()
                for name in sorted(files):
                    yield os.path.join(root, name)
        elif os.path.isfile(path):
            yield path


# --------------------------------------------------------------------------------------
# netCDF files

class NcFile:
    def __init__(self, path):
        self.path = path
        self.base = os.path.basename(path)
        match = NAME_RE.match(self.base)
        self.freq = match.group("freq") if match else "?"
        self.tags = match.group("tags") if match else ""
        ds = netCDF4.Dataset(path)
        try:
            data = [v for v in ds.variables.values()
                    if v.dimensions[:1] == ("time",) and v.dimensions[-3:] == ("panel", "y", "x")]
            if len(data) != 1:
                raise ValueError("expected one data variable with dimensions (time, [level,] panel, y, x)")
            var = data[0]
            self.var = var.name
            self.units = getattr(var, "units", "").strip()
            self.op = getattr(var, "cell_methods", "")
            self.zdim = var.dimensions[1] if var.ndim == 5 else None
            self.levels = np.asarray(ds.variables[self.zdim][:], dtype=np.float64) if self.zdim else np.zeros(1)
            self.shape = var.shape[-3:]
            tvar = ds.variables["time"]
            self.time_units = tvar.units
            self.calendar = getattr(tvar, "calendar", "standard")
            times = np.asarray(tvar[:], dtype=np.float64)
        finally:
            ds.close()
        self.time_index = {int(round(t * 86400.0)): i for i, t in enumerate(times)}
        self.ntime, self.nlev = len(times), len(self.levels)
        self.maxrel = np.full((self.ntime, self.nlev), np.inf)
        self.passed = np.zeros((self.ntime, self.nlev), bool)
        self.exact = np.zeros((self.ntime, self.nlev), bool)
        self.found = np.zeros((self.ntime, self.nlev), bool)
        self.worst = {}          # (it, il) -> description of the best FST match
        self.methods = set()
        self.speed_rel = 0.0
        self.packed = 0
        self.matched_as = set()  # (kind, level) of the FST records matched (files without level axis)
        self.grids = set()

    def series(self, name=None):
        return (name or self.var, self.freq, self.tags, self.op)


class NcCache:
    def __init__(self, max_open=200):
        self.open_files = OrderedDict()
        self.max_open = max_open

    def plane(self, f, it, il):
        ds = self.open_files.get(f.path)
        if ds is None:
            while len(self.open_files) >= self.max_open:
                self.open_files.popitem(last=False)[1].close()
            ds = netCDF4.Dataset(f.path)
            ds.set_auto_mask(False)
            self.open_files[f.path] = ds
        else:
            self.open_files.move_to_end(f.path)
        var = ds.variables[f.var]
        values = var[it, il] if f.zdim else var[it]
        return np.asarray(values, dtype=np.float64)

    def close(self):
        for ds in self.open_files.values():
            ds.close()
        self.open_files.clear()


# --------------------------------------------------------------------------------------
# Comparison

def crop(fst, shape):
    """FST (ni, 2 nj) plane -> (2, ny, nx) panels of the netCDF shape (cropped evenly), or None."""
    npanel, ny, nx = shape
    ni, nj2 = fst.shape
    if npanel != 2 or nj2 % 2:
        return None
    nj = nj2 // 2
    ci, cj = ni - nx, nj - ny
    if ci < 0 or cj < 0 or ci % 2 or cj % 2:
        return None
    ci, cj = ci // 2, cj // 2
    return np.stack([fst[ci:ni - ci, p * nj + cj:p * nj + nj - cj].T for p in range(2)])


def packing_tolerance(rec, values):
    """Largest difference that FST packing can explain (0 for unpacked 32-bit floats)."""
    if rec.datyp in (5, 6) and rec.nbits >= 32:
        return 0.0
    vmax, vmin = float(values.max()), float(values.min())
    quantum = (vmax - vmin) / (2.0 ** rec.nbits - 1.0) if rec.nbits < 32 else 0.0
    mantissa = max(abs(vmax), abs(vmin)) * 2.0 ** -(max(rec.nbits, 10) - 9) if rec.datyp in (5, 6) else 0.0
    return max(quantum, mantissa) * 1.01


class Comparer:
    def __init__(self, src, ncfiles, cal, args):
        self.src, self.cal, self.args = src, cal, args
        self.nc = NcCache()
        self.by_name = defaultdict(list)
        self.by_series = {}
        for f in ncfiles:
            self.by_name[f.var].append(f)
            self.by_series[f.series()] = f
        self.unmatched_fst = []
        self.grid_pairs = {}

    def run(self):
        groups = defaultdict(list)
        for rec in self.src.records:
            rec.time = self.cal.since_ref(rec.ymd, rec.hms) + rec.npas * rec.deet
            groups[rec.time].append(rec)
        for time in sorted(groups):
            recs = groups[time]
            by_name = defaultdict(list)
            for rec in recs:
                by_name[rec.name].append(rec)
            cache = {}
            for name, named in sorted(by_name.items()):
                for f in self.by_name.get(name, []):
                    it = f.time_index.get(time)
                    if it is not None:
                        self.compare_file(f, it, named, by_name, cache)
                cache.clear()
        self.nc.close()
        ignore = set(self.args.ignore)
        self.unmatched_fst = [r for r in self.src.records if not r.used and r.name not in ignore]

    def load(self, rec, cache):
        key = (rec.src, rec.handle)
        if key not in cache:
            cache[key] = self.src.load(rec)
        return cache[key]

    def candidates(self, f, named):
        """(level index, FST record) pairs for file f among the records of its variable."""
        if f.zdim is None:
            return [(0, r) for r in named]
        if f.zdim in CATEGORY_AXES:
            recs = sorted(named, key=lambda r: (r.kind, r.level, r.ip1))
            for subset in (recs, [r for r in recs if r.kind == 3]):
                distinct = sorted({(r.kind, r.level) for r in subset})
                if len(distinct) == f.nlev:
                    rank = {kl: i for i, kl in enumerate(distinct)}
                    return [(rank[(r.kind, r.level)], r) for r in subset]
            return []
        pairs = []
        for r in named:
            if f.zdim == "plev":
                if r.kind != 2:
                    continue
                # ip1 rounds pressure levels (to whole hPa above 100 hPa): nearest level
                dist = np.abs(f.levels - r.level * 100.0)
                hits = [int(np.argmin(dist))] if dist.min() <= max(50.5, 1e-5 * r.level * 100.0) else []
            else:
                if r.kind not in (1, 5):
                    continue
                hits = np.nonzero(np.isclose(f.levels, r.level, rtol=2e-5, atol=1e-9))[0]
            pairs += [(int(il), r) for il in hits]
        return pairs

    def compare_file(self, f, it, named, by_name, cache):
        pairs = self.candidates(f, named)
        best = {}
        for il, rec in pairs:
            fst = crop(self.load(rec, cache), f.shape)
            if fst is None:
                continue
            nc = self.nc.plane(f, it, il)
            result = self.compare(f, it, il, rec, fst, nc, by_name, cache)
            if result is None:
                continue
            # a record that passes is accounted for even if another one matches better (the
            # same field in two output sets of one frequency gives duplicate FST records)
            if f.zdim is not None or result[0]:
                rec.used = True
            if il not in best or (result[0], -result[1]) > (best[il][0][0], -best[il][0][1]):
                best[il] = (result, rec)
        for il, (result, rec) in best.items():
            passed, maxrel, exact, method, speed_rel, packed = result
            rec.used = True
            f.found[it, il] = True
            f.passed[it, il], f.maxrel[it, il], f.exact[it, il] = passed, maxrel, exact
            f.methods.add(method)
            f.speed_rel = max(f.speed_rel, speed_rel)
            f.packed += packed
            f.worst[(it, il)] = rec.describe()
            if f.zdim is None:
                f.matched_as.add((rec.kind, round(rec.level, 6)))
            f.grids.add(rec.grid)
            self.grid_pairs.setdefault((rec.grid, f.shape), f)

    def compare(self, f, it, il, rec, fst, nc, by_name, cache):
        """(passed, max relative difference, bit-identical, method, wind speed difference, packed)."""
        a = self.args
        method = "identical"
        scale, offset = 1.0, 0.0
        if f.units and rec.name in SCALED:
            method, scale, offset = SCALED[rec.name]
        tol_pack = packing_tolerance(rec, fst)
        speed_rel = 0.0
        if rec.name in PARTNER and f.var == rec.name:
            # Turn the FST pair to east and north, as the model does
            partner = [r for r in by_name.get(PARTNER[rec.name], [])
                       if (r.ip1, r.ip2, r.ip3, r.grid, r.typvar) == (rec.ip1, rec.ip2, rec.ip3, rec.grid, rec.typvar)]
            geo = self.src.geometry.get(rec.grid)
            if not partner or geo is None:
                return (False, math.inf, False, "wind pair: no partner record or grid geometry", 0.0, 0)
            other = crop(self.load(partner[0], cache), f.shape)
            r11, r12, r21, r22 = (crop(r, f.shape) for r in geo.r)
            u, v = (fst, other) if COMPONENT[rec.name] == 0 else (other, fst)
            ue = scale * (r11 * u + r12 * v)
            vn = scale * (r21 * u + r22 * v)
            ref = ue if COMPONENT[rec.name] == 0 else vn
            speed = np.hypot(ue, vn)
            smax = float(speed.max())
            method = "wind turned to east/north" + (", " + SCALED[rec.name][0] if scale != 1.0 else "")
            tol = a.tol_wind * smax + tol_pack * abs(scale) * 2.0
            nc_partner = self.by_series.get(f.series(PARTNER[rec.name]))
            if nc_partner is not None and smax > 0.0:
                ncp = self.nc.plane(nc_partner, it, il)
                ncu, ncv = (nc, ncp) if COMPONENT[rec.name] == 0 else (ncp, nc)
                speed_rel = float(np.max(np.abs(np.hypot(ncu, ncv) - speed))) / smax
        else:
            ref = fst * scale + offset
            if method == "identical":
                tol = tol_pack
            else:
                floor = 1.0e-3 * float(np.max(np.abs(ref)))
                tol = a.tol_scaled * np.maximum(np.abs(ref), floor) + tol_pack * abs(scale)
        diff = np.abs(nc - ref)
        maxdiff = float(diff.max())
        # relative to the largest value (for a wind component: the largest wind speed)
        refmax = smax if rec.name in PARTNER and f.var == rec.name else float(np.max(np.abs(ref)))
        maxrel = maxdiff / refmax if refmax > 0.0 else (0.0 if maxdiff == 0.0 else math.inf)
        exact = bool(np.array_equal(nc.astype(np.float32), ref.astype(np.float32)))
        passed = exact or bool(np.all(diff <= tol))
        return (passed, maxrel, exact, method, speed_rel, int(tol_pack > 0.0))

    def grid_check(self):
        """lat/lon of the netCDF files against librmn's for each FST grid matched."""
        lines, ok = [], True
        done = set()
        for (grid, shape), f in self.grid_pairs.items():
            geo = self.src.geometry.get(grid)
            if geo is None or (grid, shape) in done:
                continue
            done.add((grid, shape))
            ds = netCDF4.Dataset(f.path)
            try:
                lat = np.asarray(ds.variables["lat"][:], np.float64)
                lon = np.asarray(ds.variables["lon"][:], np.float64)
            finally:
                ds.close()
            dlat = float(np.max(np.abs(lat - crop(geo.lat, shape))))
            dlon = float(np.max(np.abs((lon - crop(geo.lon, shape) + 180.0) % 360.0 - 180.0)))
            good = dlat < 1e-3 and dlon < 1e-3
            ok &= good
            lines.append(f"{'OK  ' if good else 'FAIL'} grid {grid[:2]} -> netCDF {shape}: max |dlat| {dlat:.1e}, "
                         f"max |dlon| {dlon:.1e} degrees")
        return ok, lines


def report(ncfiles, comparer, cal, quiet):
    nfail = 0
    for f in ncfiles:
        nrec = f.ntime * f.nlev
        nfound, npass, nexact = int(f.found.sum()), int(f.passed.sum()), int(f.exact.sum())
        ok = nfound == nrec and npass == nrec
        maxrel = float(np.max(np.where(f.found, f.maxrel, 0.0))) if nfound else math.inf
        methods = ", ".join(sorted(f.methods)) or "-"
        line = (f"{'OK  ' if ok else 'FAIL'} {f.base}: {f.ntime} x {f.nlev}, {nfound}/{nrec} matched, "
                f"{npass} passed, {nexact} bit-identical; {methods}; max rel diff {maxrel:.1e}")
        if f.speed_rel:
            line += f", wind speed {f.speed_rel:.1e}"
        if f.packed:
            line += f"; {f.packed} packed FST record(s)"
        if f.zdim is None and f.matched_as:
            line += "; FST level(s) " + ", ".join(f"{lv:g} (kind {k})" for k, lv in sorted(f.matched_as))
        if not ok:
            nfail += 1
        if ok and quiet:
            continue
        print(line)
        if not ok:
            missing = np.argwhere(~f.found)
            for it, il in missing[:3]:
                level = f" {f.zdim}={f.levels[il]:g}" if f.zdim else ""
                inv = {v: k for k, v in f.time_index.items()}
                print(f"      no FST record at {show_time(cal, inv[it])}{level}")
            if len(missing) > 3:
                print(f"      ... {len(missing)} records without FST record")
            bad = np.argwhere(f.found & ~f.passed)
            for it, il in bad[:3]:
                level = f" {f.zdim}={f.levels[il]:g}" if f.zdim else ""
                inv = {v: k for k, v in f.time_index.items()}
                print(f"      differs at {show_time(cal, inv[it])}{level}: max rel diff {f.maxrel[it, il]:.2e} "
                      f"against {f.worst[(it, il)]}")
            if len(bad) > 3:
                print(f"      ... {len(bad)} records differ")
    return nfail


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("ncdir", help="directory of the *_yy.nc files")
    parser.add_argument("fst", nargs="+", help="FST files or directories (fst_dump --meta files with --dump)")
    parser.add_argument("--dump", action="store_true", help="the FST inputs are fst_dump --meta files")
    parser.add_argument("--pattern", default="*_yy.nc", help="netCDF file name pattern (default *_yy.nc)")
    parser.add_argument("--tol-scaled", type=float, default=5e-7,
                        help="relative tolerance for unit-converted fields (default 5e-7)")
    parser.add_argument("--tol-wind", type=float, default=2e-6,
                        help="tolerance for wind components, relative to the largest wind speed (default 2e-6)")
    parser.add_argument("--ignore", type=lambda s: [x for x in s.split(",") if x], default=[],
                        help="FST variables not expected in netCDF (comma-separated)")
    parser.add_argument("--quiet", action="store_true", help="list only the files that fail")
    args = parser.parse_args()

    paths = []
    for root, dirs, files in os.walk(args.ncdir, followlinks=True):
        paths += [os.path.join(root, n) for n in files if fnmatch.fnmatch(n, args.pattern)]
    if not paths:
        print(f"no {args.pattern} file under {args.ncdir}")
        return 2
    ncfiles, nbad = [], 0
    for path in sorted(paths):
        try:
            ncfiles.append(NcFile(path))
        except Exception as error:
            print(f"FAIL {os.path.basename(path)}: cannot read: {error}")
            nbad += 1
    if not ncfiles:
        return 1
    units = {(f.time_units, f.calendar) for f in ncfiles}
    if len(units) != 1:
        print(f"FAIL the netCDF files have different time axes: {sorted(units)}")
        return 1
    time_units, calendar = units.pop()
    match = UNITS_RE.match(time_units)
    if not match:
        print(f"FAIL time units '{time_units}' not understood")
        return 1
    ref = [int(g) if g else 0 for g in match.groups()]
    cal = Calendar(calendar, ref)

    src = DumpSource(args.fst, cal.noleap) if args.dump else RpnpySource(args.fst, cal.noleap)
    if not src.records:
        print(f"no FST data record in {' '.join(args.fst)}")
        return 2
    print(f"{len(ncfiles)} netCDF file(s) in {args.ncdir}; {len(src.records)} FST data record(s) in "
          f"{len(src.files)} file(s); time axis '{time_units}', {cal.name} calendar")
    comparer = Comparer(src, ncfiles, cal, args)
    comparer.run()
    nfail = report(ncfiles, comparer, cal, args.quiet) + nbad
    grid_ok, grid_lines = comparer.grid_check()
    for line in grid_lines:
        if not (args.quiet and line.startswith("OK")):
            print(line)
    if not grid_lines:
        print("WARNING: no grid geometry to compare with")

    unmatched = comparer.unmatched_fst
    if unmatched:
        print(f"FAIL {len(unmatched)} FST data record(s) without a netCDF counterpart:")
        groups = defaultdict(list)
        for r in unmatched:
            groups[(r.name, r.kind)].append(r)
        for (name, kind), recs in sorted(groups.items()):
            times = sorted({r.time for r in recs})
            print(f"      {name} (level kind {kind}): {len(recs)} record(s), {len(times)} time(s) from "
                  f"{show_time(cal, times[0])} to {show_time(cal, times[-1])}, e.g. {recs[0].describe()}")
    nrec = sum(f.ntime * f.nlev for f in ncfiles)
    npass = sum(int(f.passed.sum()) for f in ncfiles)
    nexact = sum(int(f.exact.sum()) for f in ncfiles)
    ok = nfail == 0 and grid_ok and not unmatched
    print(f"{len(ncfiles)} file(s), {nfail} failed; {npass}/{nrec} netCDF records passed ({nexact} bit-identical); "
          f"{len(unmatched)} FST record(s) without netCDF; {'ALL OK' if ok else 'SOME CHECKS FAILED'}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
