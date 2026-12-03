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
output interval, extra namelists such as `&canam_ncout`, own `outcfg.out`).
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

## Notes

- Physics output cannot be run here: CanAM physics needs its input files.
  The physics output path shares `out_fstecr` with the dynamics path, so the
  netCDF branch is exercised by the dynamics output; the physics-specific
  parts (`itf_phy_output`, multi-plane fields) are compile-checked only.
- Runs as root need `--allow-run-as-root`, which the run script adds.
