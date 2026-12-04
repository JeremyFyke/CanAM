#!/bin/bash
# Build GEM + CanAM (maingemdm) with gfortran and Open MPI, for compile checks
# and short idealised test runs outside ECCC. Development tool only: the
# production build uses the Intel compiler and the ECCC setup scripts.
#
# The CanAM working tree (including uncommitted changes) is copied into
# WORKDIR/src, two patches are applied to that copy only, and the build goes
# to WORKDIR/build. The checkout itself is never modified. See README.md.
#
# Usage: build_gem_gfortran.sh [-w WORKDIR] [-j NJOBS] [-t BUILD_TYPE] [--tools]
#   -w  work directory (default: ${TMPDIR:-/tmp}/canam_gfortran)
#   -j  parallel make jobs (default: number of CPUs)
#   -t  CMake build type (default: RelWithDebInfo; Debug for run-time checks)
#   --tools  also build the FST tools voir, fstcomp, r.fstinfo and editfst, and the
#            checks fst_bitcmp and fst_dump (fst_bitcmp.F90, fst_dump.F90)
set -euo pipefail

here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
canam_src=$(cd "$here/../../../.." && pwd)   # .../CanAM
super=$(dirname "$canam_src")                  # .../canesm (super-repository)
work=${TMPDIR:-/tmp}/canam_gfortran
jobs=$(nproc 2>/dev/null || echo 4)
build_type=RelWithDebInfo
tools=0
while [[ $# -gt 0 ]]; do
  case "$1" in
    -w) work=$2; shift 2 ;;
    -j) jobs=$2; shift 2 ;;
    -t) build_type=$2; shift 2 ;;
    --tools) tools=1; shift ;;
    -h|--help) sed -n '2,18p' "$0"; exit 0 ;;
    *) echo "unknown argument: $1" >&2; exit 2 ;;
  esac
done

die() { echo "build_gem_gfortran: $*" >&2; exit 1; }

# ---- requirements ---------------------------------------------------------
[[ -d "$canam_src/gem/RPN_GEM/src/gemdyn" ]] || die "no GEM sources under $canam_src/gem/RPN_GEM"
for d in CanDIAG CanCPL CLASSIC; do
  [[ -d "$super/$d" ]] || die "CanAM needs the sibling component $super/$d (initialise the super-repository submodules)"
done
for t in gfortran mpif90 nf-config patch; do
  command -v "$t" > /dev/null || die "'$t' not found (Ubuntu: gfortran libopenmpi-dev openmpi-bin libnetcdff-dev libfftw3-dev liblapack-dev)"
done
cmake=${CMAKE:-cmake}
cmake_version=$("$cmake" --version | sed -n '1s/[^0-9]*\([0-9][0-9.]*\).*/\1/p')
if [[ "$(printf '%s\n3.29\n' "$cmake_version" | sort -V | head -1)" != "3.29" ]]; then
  die "GEM's CMake modules need CMake >= 3.29 (found $cmake_version). For example:
  python3 -m venv \$HOME/cmake-venv && \$HOME/cmake-venv/bin/pip install 'cmake>=3.29'
  then rerun with CMAKE=\$HOME/cmake-venv/bin/cmake"
fi

# ---- source copy ------------------------------------------------------------
src=$work/src
mkdir -p "$src/CanAM" "$work/build"
# Copy every file that is newer in the checkout than in the copy (first run:
# everything), so that only changed files are recompiled. Files deleted from
# the checkout stay in the copy; remove WORKDIR/src to start over.
tar -C "$canam_src" --exclude=.git -cf - . \
  | tar -C "$src/CanAM" --keep-newer-files -xf - 2> /dev/null || true
[[ -f "$src/CanAM/gem/RPN_GEM/CMakeLists.txt" ]] || die "copying $canam_src to $src/CanAM failed"
for d in CanDIAG CanCPL CLASSIC; do ln -sfn "$super/$d" "$src/$d"; done
# GEM's CMake takes library versions from `git describe`: give the copy a
# throwaway repository whose only tag names the checkout's commit.
if [[ ! -d "$src/CanAM/.git" ]]; then
  tag=canam-$(git -C "$canam_src" rev-parse --short HEAD 2> /dev/null || echo unknown)
  git -C "$src/CanAM" init -q
  git -C "$src/CanAM" -c user.name=build -c user.email=build@localhost \
    commit -q --allow-empty -m "gfortran test build of $tag"
  git -C "$src/CanAM" tag "$tag"
fi

# Patch the copy. A checksum stamp of the patched files (and of the patches)
# tells whether they are still as patched; if any file was refreshed from the
# checkout or a patch changed, all patched files are restored from the
# checkout and the patches applied again.
patches=("$here/gfortran_portability.patch" "$here/no_physics_without_physics_cfgs.patch")
mapfile -t patched < <(sed -n 's#^+++ b/\([^[:space:]]*\).*#\1#p' "${patches[@]}" | sort -u)
stamp=$src/gfortran_patches.sha256
if ! (cd "$src/CanAM" && sha256sum --quiet -c "$stamp" > /dev/null 2>&1); then
  for f in "${patched[@]}"; do cp -p "$canam_src/$f" "$src/CanAM/$f"; done
  for p in "${patches[@]}"; do
    patch -d "$src/CanAM" -p1 -s -N -r - < "$p" \
      || die "$(basename "$p") does not apply to the current sources; update it"
  done
  (cd "$src/CanAM" && sha256sum "${patched[@]}" "${patches[@]}") > "$stamp"
fi

# ---- configure and build ----------------------------------------------------
gemsrc=$src/CanAM/gem/RPN_GEM
export COMPILER_SUITE=gnu
COMPILER_VERSION=$(gfortran -dumpfullversion)
export COMPILER_VERSION
if [[ ! -f "$work/build/CMakeCache.txt" ]]; then
  "$cmake" -S "$gemsrc" -B "$work/build" \
    -DCMAKE_BUILD_TYPE="$build_type" \
    -DCMAKE_POLICY_VERSION_MINIMUM=3.5 \
    -DCMAKE_Fortran_COMPILER_LAUNCHER="$here/canam_isocpp_launcher.sh" \
    > "$work/cmake.log" 2>&1 || die "configure failed: see $work/cmake.log"
fi
# gem_build_info.h is made by its own target, which maingemdm does not depend on.
"$cmake" --build "$work/build" --target gem_build_info > "$work/build.log" 2>&1 \
  || die "build failed: see $work/build.log"
targets=(maingemdm)
[[ $tools -eq 1 ]] && targets+=(voir fstcomp r.fstinfo editfst)
"$cmake" --build "$work/build" --target "${targets[@]}" -- -j"$jobs" >> "$work/build.log" 2>&1 \
  || { grep -E -B8 '^Error|error:|\*\*\*' "$work/build.log" | tail -40 >&2; die "build failed: see $work/build.log"; }

# Two small checks used to validate the inline netCDF output (see README.md).
if [[ $tools -eq 1 ]]; then
  rmn=("$work/build/src/rmn/librmn.a" "$work/build/src/rmn/App/src/libApp.a" "$work/build/src/rmn/librmn.a")
  for t in fst_bitcmp fst_dump; do
    gfortran -O1 -J "$work/build" "$here/$t.F90" -o "$work/build/$t" "${rmn[@]}" -fopenmp -lpthread \
      >> "$work/build.log" 2>&1 || die "building $t failed: see $work/build.log"
  done
fi

echo "maingemdm: $work/build/src/gem/maingemdm"
if [[ $tools -eq 1 ]]; then
  echo "FST tools:"
  find "$work/build/src/fst-tools/src" -type f -perm -u+x \( -name 'voir-*' -o -name 'fstcomp-*' \
    -o -name 'r.fstinfo' -o -name 'editfst-*' \) | sed 's/^/  /'
  echo "  $work/build/fst_bitcmp, $work/build/fst_dump"
fi
