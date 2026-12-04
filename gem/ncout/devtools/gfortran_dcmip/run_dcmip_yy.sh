#!/bin/bash
# Run GEM's idealised DCMIP-2016 case 163 (Yin-Yang grid, dynamics only, no
# input files) with a maingemdm built by build_gem_gfortran.sh. Development
# tool only. See README.md.
#
# Usage: run_dcmip_yy.sh [-w WORKDIR] [-r RUNDIR] [-n NPEY] [-x NPEX] [-e END] [-s EVERY]
#                        [-c EXTRA_NML_FILE] [-o OUTCFG_FILE]
#   -w  build work directory used by build_gem_gfortran.sh
#       (default: ${TMPDIR:-/tmp}/canam_gfortran)
#   -r  run directory, emptied first (default: WORKDIR/run_dcmip)
#   -n  MPI tiles along y on each panel (default: 2)
#   -x  MPI tiles along x on each panel (default: 1); 2*NPEX*NPEY ranks in total.
#       The case asks for 2 output ranks per panel (Out3_npes); GEM uses at most
#       min(NPEX,NPEY)**2, so -x 2 -n 2 gives 2 output ranks per panel.
#   -e  forecast length (default: 6h)
#   -s  output every this many time steps of 30 min (default: 4)
#   -c  file whose namelists are appended to model_settings.nml, e.g. the
#       &canam_ncout namelist of the inline netCDF output (in production, CanAM's
#       canam_settings template is appended to model_settings.nml the same way)
#   -o  output_settings (outcfg.out) to use instead of the case's own
# The calendar is set to 365 days (Step_leapyears_L = .false.), as in CanAM.
set -euo pipefail

work=${TMPDIR:-/tmp}/canam_gfortran
run=""
npey=2
npex=1
fcst_end=6h
every=4
extra_nml=""
outcfg=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    -w) work=$2; shift 2 ;;
    -r) run=$2; shift 2 ;;
    -n) npey=$2; shift 2 ;;
    -x) npex=$2; shift 2 ;;
    -e) fcst_end=$2; shift 2 ;;
    -s) every=$2; shift 2 ;;
    -c) extra_nml=$(readlink -f "$2"); shift 2 ;;
    -o) outcfg=$(readlink -f "$2"); shift 2 ;;
    -h|--help) sed -n '2,21p' "$0"; exit 0 ;;
    *) echo "unknown argument: $1" >&2; exit 2 ;;
  esac
done
run=${run:-$work/run_dcmip}
die() { echo "run_dcmip_yy: $*" >&2; exit 1; }

exe=$work/build/src/gem/maingemdm
[[ -x "$exe" ]] || die "no $exe: run build_gem_gfortran.sh first"
cfg=$work/src/CanAM/gem/RPN_GEM/share/configurations/CANO_cfgs_dcmip163r100/cfg_0000
[[ -d "$cfg" ]] || die "no DCMIP configuration in $cfg"

rm -rf "$run"
mkdir -p "$run/work/cfg_0000" "$run/input/cfg_0000" "$run/output"
nml=$run/work/cfg_0000/model_settings.nml
# Shorter run; the start date normally comes from the analysis file. 365-day
# calendar as in CanAM (needed by the inline netCDF output).
sed -e "s/Fcst_end_S *= *\"[^\"]*\"/Fcst_end_S     = \"$fcst_end\"\n  Step_runstrt_S = \"20090427.000000\"\n  Step_leapyears_L = .false./" \
    "$cfg/gem_settings.nml" > "$nml"
grep -q 'Step_runstrt_S' "$nml" || die "could not set the start date in $nml"
[[ -n "$extra_nml" ]] && cat "$extra_nml" >> "$nml"
if [[ -n "$outcfg" ]]; then
  cp "$outcfg" "$run/work/cfg_0000/output_settings"
else
  sed -e "s/steps=4,step,<0,480,20>;/steps=4,step,<0,480,$every>;/" \
      "$cfg/outcfg.out" > "$run/work/cfg_0000/output_settings"
fi

# GEM's automatic arrays need a large stack (-fstack-arrays).
ulimit -s unlimited 2> /dev/null || ulimit -s "$(ulimit -H -s)"
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1} OMP_STACKSIZE=${OMP_STACKSIZE:-512M}
mpirun_flags=(--oversubscribe)
[[ $(id -u) -eq 0 ]] && mpirun_flags+=(--allow-run-as-root)
cd "$run/work"
set +e
mpirun "${mpirun_flags[@]}" -np $((2 * npex * npey)) "$exe" \
  -npex "$npex" -npey "$npey" -ngrids 2 -dom_start 0 -dom_end 0 -dom_last 0 \
  -input "$run/input" -output "$run/output" > "$run/gem.log" 2>&1
rc=$?
set -e
grep -q '^Status *: Ok' "$run/gem.log" || { tail -30 "$run/gem.log" >&2; die "GEM failed (rc=$rc): see $run/gem.log"; }
echo "GEM finished: log $run/gem.log, output $run/output/cfg_0000"
