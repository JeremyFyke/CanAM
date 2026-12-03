#!/usr/bin/env python3
"""Compare two sets of canam_fst2nc netCDF outputs, file by file and variable by variable.

Used to validate Phase 2 of docs/source/development_plans/inline_netcdf_output.md:

* ESMF regridding against precomputed weights (regrid_method = 'SMM'): differences
  should be at float32 round-off, i.e. a relative difference of order 1e-6 (default
  tolerance 1e-5, relative to the largest magnitude of the reference variable);
* the modified converter against the unmodified one, both in ESMF mode: outputs should
  be bit-identical (use --tolerance 0).

Files are matched by their path relative to each directory (searched recursively).
Missing values (NaN or _FillValue) must be missing in both files at the same points.

Usage:
    compare_regrid_outputs.py REFERENCE_DIR TEST_DIR [--tolerance 1e-5] [--pattern '*.nc']

Exit status: 0 if every compared variable is within tolerance and every file exists on
both sides, 1 otherwise.
"""

import argparse
import fnmatch
import os
import sys

try:
    import numpy as np
    import netCDF4
except ImportError as error:  # pragma: no cover - depends on the environment
    sys.exit(f"compare_regrid_outputs.py needs numpy and netCDF4: {error}")


def find_files(root, pattern):
    """Relative paths of all files under root whose names match pattern."""
    found = set()
    for directory, _, names in os.walk(root):
        for name in names:
            if fnmatch.fnmatch(name, pattern):
                found.add(os.path.relpath(os.path.join(directory, name), root))
    return found


def as_float_array(variable):
    """Variable values as float64, with missing values (fill value or NaN) as NaN."""
    variable.set_auto_mask(True)
    values = variable[...]
    if np.ma.isMaskedArray(values):
        values = values.astype(np.float64).filled(np.nan)
    return np.asarray(values, dtype=np.float64)


def compare_variable(name, reference, test, tolerance):
    """Compare one variable; return (passed, message)."""
    if reference.shape != test.shape:
        return False, f"{name}: shapes differ {reference.shape} vs {test.shape}"
    ref = as_float_array(reference)
    tst = as_float_array(test)
    ref_missing = np.isnan(ref)
    tst_missing = np.isnan(tst)
    n_mismatch = int(np.count_nonzero(ref_missing != tst_missing))
    both = ~(ref_missing | tst_missing)
    if not np.any(both):
        return n_mismatch == 0, f"{name}: no valid values; missing-value mismatches {n_mismatch}"
    diff = np.abs(ref[both] - tst[both])
    max_abs = float(diff.max())
    scale = float(np.abs(ref[both]).max())
    max_rel = max_abs / scale if scale > 0.0 else max_abs
    if tolerance == 0.0:
        passed = max_abs == 0.0 and n_mismatch == 0
    else:
        passed = max_rel <= tolerance and n_mismatch == 0
    message = (f"{name}: max|diff| = {max_abs:.3e}, max|ref| = {scale:.3e}, relative = {max_rel:.3e}, "
               f"missing-value mismatches = {n_mismatch}")
    return passed, message


def compare_file(reference_path, test_path, tolerance):
    """Compare all numeric variables of two files; return (n_failed, messages)."""
    n_failed = 0
    messages = []
    with netCDF4.Dataset(reference_path) as ref, netCDF4.Dataset(test_path) as tst:
        for name, variable in ref.variables.items():
            if variable.dtype.kind not in "fiu":
                continue
            if name not in tst.variables:
                n_failed += 1
                messages.append(f"FAIL {name}: missing from the test file")
                continue
            passed, message = compare_variable(name, variable, tst.variables[name], tolerance)
            if not passed:
                n_failed += 1
            messages.append(("ok   " if passed else "FAIL ") + message)
        for name in tst.variables:
            if name not in ref.variables:
                n_failed += 1
                messages.append(f"FAIL {name}: missing from the reference file")
    return n_failed, messages


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("reference_dir", help="directory of reference outputs (e.g. ESMF mode)")
    parser.add_argument("test_dir", help="directory of outputs to check (e.g. SMM mode)")
    parser.add_argument("--tolerance", type=float, default=1.0e-5,
                        help="largest allowed relative difference; 0 requires bit-identical values (default 1e-5)")
    parser.add_argument("--pattern", default="*.nc", help="file-name pattern to compare (default '*.nc')")
    parser.add_argument("--quiet", action="store_true", help="only report failures")
    args = parser.parse_args()

    reference_files = find_files(args.reference_dir, args.pattern)
    test_files = find_files(args.test_dir, args.pattern)
    if not reference_files:
        sys.exit(f"no files matching {args.pattern} under {args.reference_dir}")

    n_failed = 0
    for relpath in sorted(reference_files - test_files):
        n_failed += 1
        print(f"FAIL {relpath}: missing from {args.test_dir}")
    for relpath in sorted(test_files - reference_files):
        n_failed += 1
        print(f"FAIL {relpath}: missing from {args.reference_dir}")

    for relpath in sorted(reference_files & test_files):
        file_failed, messages = compare_file(os.path.join(args.reference_dir, relpath),
                                             os.path.join(args.test_dir, relpath), args.tolerance)
        n_failed += file_failed
        if file_failed or not args.quiet:
            print(f"== {relpath}")
            for message in messages:
                if not args.quiet or message.startswith("FAIL"):
                    print("   " + message)

    n_files = len(reference_files & test_files)
    print(f"compared {n_files} files; {n_failed} failures (tolerance {args.tolerance:g})")
    return 1 if n_failed else 0


if __name__ == "__main__":
    sys.exit(main())
