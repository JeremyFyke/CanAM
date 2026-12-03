#!/bin/bash
#
# Make a Yin-Yang -> lat-lon regridding weight file for a CanAM (GEM) grid.
#
# Runs canam_fst2nc in weights-only mode on one model output file that holds the grid
# (the time-invariant output, <run start>_00000000, which has GMSK and DX). The weights
# are those of the converter's ESMF regridding, with the Goddard (Yin-Yang overlap)
# weighting folded in, plus wind-rotation coefficients. canam_fst2nc checks them against
# its ESMF route handles before writing; it stops with an error if a check fails.
#
# The weight file is then used by canam_fst2nc with regrid_method = 'SMM' and
# weights_file = '<file>' in &regrid_opt. See
# docs/source/development_plans/inline_netcdf_output.md (Phase 2).
#
# Usage:
#   make_yy_regrid_weights.sh -i <model output file> -o <weight file> [-r <resolution>] [-e <canam_fst2nc>]
#
#   -i  model output file (RPN standard file) with GMSK, e.g. gem_output/model/1850010100_00000000
#   -o  weight file to write (netCDF)
#   -r  lat-lon output resolution in degrees (AGCM_HXY_RES; default 1.0)
#   -e  canam_fst2nc executable (default: ${EXEC_STORAGE_DIR}/canam_fst2nc)
#   -k  keep the temporary working directory (with the converter and ESMF logs)

set -euo pipefail

usage() {
  sed -n '/^# Usage:/,/^$/p' "$0" | sed 's/^# \{0,1\}//'
  exit "${1:-1}"
}

input_file=""
weights_file=""
resolution="1.0"
conv_exec="${EXEC_STORAGE_DIR:+${EXEC_STORAGE_DIR}/canam_fst2nc}"
keep_workdir=0

while getopts "i:o:r:e:kh" opt; do
  case $opt in
    i) input_file=$OPTARG ;;
    o) weights_file=$OPTARG ;;
    r) resolution=$OPTARG ;;
    e) conv_exec=$OPTARG ;;
    k) keep_workdir=1 ;;
    h) usage 0 ;;
    *) usage 1 ;;
  esac
done

[[ -n "$input_file" ]]   || { >&2 echo "make_yy_regrid_weights.sh: -i <model output file> is required"; usage 1; }
[[ -n "$weights_file" ]] || { >&2 echo "make_yy_regrid_weights.sh: -o <weight file> is required"; usage 1; }
[[ -f "$input_file" ]]   || { >&2 echo "make_yy_regrid_weights.sh: no such file: $input_file"; exit 1; }
[[ -n "$conv_exec" && -x "$conv_exec" ]] || \
  { >&2 echo "make_yy_regrid_weights.sh: canam_fst2nc not found; give -e or set EXEC_STORAGE_DIR"; exit 1; }
[[ "$resolution" =~ ^[0-9]+(\.[0-9]+)?$ ]] || \
  { >&2 echo "make_yy_regrid_weights.sh: resolution must be a number of degrees: $resolution"; exit 1; }

input_file=$(readlink -f "$input_file")
[[ -d "$(dirname "$weights_file")" ]] || \
  { >&2 echo "make_yy_regrid_weights.sh: directory does not exist: $(dirname "$weights_file")"; exit 1; }
weights_dir=$(cd "$(dirname "$weights_file")" && pwd)
weights_file="${weights_dir}/$(basename "$weights_file")"
# Remove an old file first, so that a failed run cannot leave it looking like a new one
rm -f "$weights_file"

workdir=$(mktemp -d "${TMPDIR:-/tmp}/make_yy_regrid_weights.XXXXXX")
cleanup() {
  if (( keep_workdir )); then
    echo "make_yy_regrid_weights.sh: working directory kept: $workdir"
  else
    rm -rf "$workdir"
  fi
}
trap cleanup EXIT

# The converter reads its settings from regridding_settings.nml in the working directory.
# The dates are not used in weights-only mode, but must be valid.
cat > "${workdir}/regridding_settings.nml" <<EOF
&regrid_opt
 Path_workdir_S = '${workdir}' ,
 runStart_S = '1850010100' ,
 expDate_S = '1850010100' ,
 numDays = 0 ,
 model_resol = ${resolution} ,
 regrid_method = 'ESMF' ,
 weights_only = .true. ,
 weights_file = '${weights_file}' ,
 weights_src_file = '${input_file}' ,
/
EOF

echo "make_yy_regrid_weights.sh: making ${weights_file}"
echo "  from grid in ${input_file}, ${resolution} degree lat-lon output"
status=0
(cd "$workdir" && "$conv_exec" 00 1850010100 model > weights.log 2>&1) || status=$?
cat "${workdir}/weights.log"
if (( status != 0 )) || [[ ! -s "$weights_file" ]]; then
  >&2 echo "make_yy_regrid_weights.sh: canam_fst2nc failed (status ${status}); no weight file made"
  keep_workdir=1
  exit 1
fi
echo "make_yy_regrid_weights.sh: done"
