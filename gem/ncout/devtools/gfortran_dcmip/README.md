# gfortran build of GEM + CanAM and an idealised Yin-Yang test run

Development tools for the inline netCDF output work (plan:
`docs/source/development_plans/inline_netcdf_output.md`, Phase 3). They let
changes to the GEM output code be compiled, and the dynamics output path run,
on any Linux machine with gfortran and Open MPI, without the ECCC environment
and without input data.

These tools are not used by the production build, which uses the Intel
compiler and the ECCC setup scripts. They can be deleted before merging.

## What they do

- `build_gem_gfortran.sh` copies the CanAM working tree (uncommitted changes
  included) into a work directory, applies the two patches below to the copy,
  and builds `maingemdm` from the GEM sources bundled in `gem/RPN_GEM`
  (RPN-SI libraries included). Later runs copy only files that are newer in
  the checkout, so rebuilds are incremental. A checksum stamp tells when a
  patched file was refreshed or a patch changed; the patched files are then
  restored from the checkout and patched again. The copy gets a throwaway
  git repository tagged with the checkout's commit, because GEM's CMake takes
  library versions from `git describe`. The checkout is never modified.
- `run_dcmip_yy.sh` runs GEM's DCMIP-2016 case 163 (`CANO_cfgs_dcmip163r100`):
  Yin-Yang grid at 1 degree (309 x 121 points on each panel, 40 levels),
  dynamics only, analytic initial state, no input files. Six hours take about
  one minute on 4 MPI ranks. It writes model-level (`dm`) and pressure-level
  (`dp`) files with `HU`, `QC`, `RW`, `UU`, `VV`, `UV`, `TT1`, `WT1`, `ZDT1`,
  `P0`, `ART`, `IRT` and `ME`, through the same `out_fstecr` path as the
  physics output.

## Requirements

- gfortran, Open MPI, netCDF-Fortran, FFTW3, LAPACK/BLAS, plus `git`, `tar`
  and `patch`. On Ubuntu 24.04:
  `apt-get install gfortran libopenmpi-dev openmpi-bin libnetcdff-dev libfftw3-dev liblapack-dev`.
- CMake 3.29 or newer (GEM's CMake modules use `if(IS_READABLE)`). If the
  system CMake is older:
  `python3 -m venv ~/cmake-venv && ~/cmake-venv/bin/pip install 'cmake>=3.29'`,
  then set `CMAKE=~/cmake-venv/bin/cmake`.
- The super-repository's `CanDIAG`, `CanCPL` and `CLASSIC` submodules
  (CanAM's `external/` links point to them).

## Usage

```bash
CMAKE=~/cmake-venv/bin/cmake CanAM/gem/ncout/devtools/gfortran_dcmip/build_gem_gfortran.sh --tools
CanAM/gem/ncout/devtools/gfortran_dcmip/run_dcmip_yy.sh
```

Options: `-w WORKDIR` (default `${TMPDIR:-/tmp}/canam_gfortran`) for both;
`-t Debug` for a debug build; `run_dcmip_yy.sh -h` for run options (length,
output interval, MPI layout, own `outcfg.out`, and `-c FILE` for extra
namelists appended to `model_settings.nml`, such as the `&canam_ncout`
namelist of the inline netCDF output; in production the `canam_settings`
template is appended to it the same way). The run uses the 365-day calendar
(`Step_leapyears_L = .false.`), as CanAM does. `-x 2 -n 2` (8 ranks) gives two
output ranks per panel; the default layout (`-x 1 -n 2`) has one.
A first build takes about 5 minutes on 4 cores; a rebuild with no changes
takes under a second, and one after editing a file recompiles only what
depends on it.

## The patches (applied to the copy only)

`gfortran_portability.patch`: the changes CanAM needs to compile with gfortran.

- `CMakeLists.txt`: the Intel-only `-nostand` option for CLASSIC is given to
  Intel compilers only.
- `glue/agcm_types.F90`: the `namelist` statements of `initialize_phys_dims`
  are moved before the first executable statement (Intel accepts them after).
- `external/PAM/gtpconv/gtpcnv.F90`: `merge(dgcet/acnd, 0.0, ...)` mixes
  `real(r8)` and default real; the constants are given kind `r8`.
- `physics/atmosphere/species/plumeheight.F90`: Fortran comments contain
  `/*` and `*/`, which gfortran's preprocessor removes as C comments together
  with the code between them; the markers are split.
- `gem/interface/wrapper/phyvars_macros.inc`: an extra branch, used only when
  `CANAM_ISO_CPP` is defined, that builds the physics-bus descriptors as
  Fortran character expressions. The Intel path keeps the original macros,
  which rely on `#` stringification of text containing quotes and on `##`
  pastes that ISO cpp rejects.

`no_physics_without_physics_cfgs.patch`: `phy_nml_read` returns "no physics"
when the settings have no `&physics_cfgs` (as GEM's own physics package does),
so that GEM can run an idealised case. Without it CanAM always reads its
namelists and stops at end of file.

`canam_isocpp_launcher.sh` (the CMake Fortran compiler launcher): gfortran
preprocesses in traditional mode, which has no `##` or `#` operators. For the
five files that use them through `array_operations.inc` and
`phyvars_macros.inc` (`agcm_types`, `phybus`, `phybusinit`,
`phys_arrays_constructor`, `canam_phy_incfgs`), the launcher runs GNU cpp in
ISO mode instead, hiding Fortran's `//` operator from it, and compiles the
result. All other files are compiled unchanged.

GEM itself needs no change. Its `maingemdm` target does not depend on the
target that generates `gem_build_info.h`; the build script builds that target
first.

## Checks of the output

`--tools` also builds two small programs on the bundled librmn, used to check
that the inline netCDF hooks leave GEM's FST output unchanged and to compare
the netCDF files with it:

- `fst_bitcmp A B` decodes every record of two FST files, in file order, and
  compares all record metadata and the decoded values bit for bit (exit code
  1 on any difference). Byte comparison (`cmp`) is not enough: two runs of the
  same binary can give files that differ in a few bytes while every record is
  identical. The bytes are outside the records: in the unused slots of the
  last directory page and in the header's checksum. librmn's `add_dir_page`
  (`xdf98.c`) zeroes only half of each new directory page (it counts the page
  length in 32-bit words where the page is in 64-bit units), so the other
  half keeps whatever the heap held.
- `fst_dump FILE OUT [--winds]` writes each 2-D data record (metadata, decoded
  level and values) to a binary stream that a script can read without
  librmn. With `--winds` it also writes the latitude and longitude of the
  points (records `LAT`, `LON`) and, for each `UU`/`VV` pair, the east and
  north components turned by librmn (records `UE`, `VN`), to compare with the
  netCDF `UU` and `VV`.
  With `--meta` it writes the format that `CanAM/gem/utils/compare_ncout_fst.py
  --dump` reads instead of FST (to test that comparison without rpnpy): each
  record with its date, `nbits` and `datyp`, and for each grid its latitude,
  longitude and east/north rotation matrix from librmn.

## Notes

- Physics output cannot be run here: CanAM physics needs its input files.
  The physics output path shares `out_fstecr` with the dynamics path, so the
  netCDF branch is exercised by the dynamics output; the physics-specific
  parts (`itf_phy_output`, multi-plane fields) are compile-checked only.
- Runs as root need `--allow-run-as-root`, which the run script adds.
- In some containers, Open MPI sometimes prints "A system call failed during
  shared memory initialization" (`open(2)`, errno 2). It happens with the
  unmodified GEM too, and the run usually goes on; once in about 15 runs it
  ended the run in GEM's solver (`MPI_Win_allocate`). Run it again.
