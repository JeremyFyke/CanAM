#!/bin/bash
#
# Phase 2 validation on ECCC HPC: run canam_fst2nc on the same model output in up to
# three ways and compare the netCDF files (docs/source/development_plans/
# inline_netcdf_output.md, Phase 2, "Building and validating with IMSI"):
#
#   baseline_esmf  unmodified converter (-b), ESMF regridding    } bit-identical
#   esmf           modified converter (-t), ESMF regridding      }
#   smm            modified converter (-t), precomputed weights  } within 1e-5 relative
#
# The working directories copy what CanAM/scripts/regrid_fst2nc.sh sets up (input/model,
# input/pres, input/output_settings, regridding_settings.nml), and each converter runs as
# there, as "canam_fst2nc <index> <date> <model|pres>". Each converter is limited to one
# OpenMP thread: the converters already run side by side, as in the regrid_fst2nc job.
#
# If no weight file is given (-w), one is made with make_yy_regrid_weights.sh from the
# time-invariant output file <gem_output>/model/<start>_00000000.
#
# Usage:
#   validate_regrid_smm.sh -g <gem_output dir> -c <output settings> -d <YYYYMMDDHH> [options]
#
#   -g  rebuilt model output directory, holding model/ (and pres/), as accessed by
#       regrid_fst2nc.sh ("access gem_output ${model}gem")
#   -c  the run's output settings file (canamg_outcfg)
#   -d  start of the output period, YYYYMMDDHH (runStart_S; names the input files)
#   -x  experiment start, YYYYMMDDHH (expDate_S; default: same as -d)
#   -n  number of days to convert, 1-31 (default 31; ignored with -m)
#   -m  use monthly mode: convert the first month only ("canam_fst2nc 01 <YYYYMMDD> ...")
#   -r  lat-lon output resolution in degrees (AGCM_HXY_RES; default 1.0)
#   -t  modified canam_fst2nc (default: ${EXEC_STORAGE_DIR}/canam_fst2nc)
#   -b  unmodified canam_fst2nc for the bit-identity check (skipped if not given)
#   -w  weight file to use (default: make one in the output directory)
#   -l  level types to convert (default: "model pres"; missing ones are skipped)
#   -o  output directory (default: ./regrid_smm_validation); must not exist yet
#   -z  write deflated netCDF (nc_deflate_L = .true.)
#   -h  show this help
#
# Needs: the run's compilation/runtime environment (netCDF, ESMF on LD_LIBRARY_PATH),
# and a Python 3 with numpy and netCDF4 (set PYTHON to choose it; default python3).
# Exit status: 0 if every comparison passes.

set -euo pipefail

script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
compare_script="${script_dir}/../gem/utils/compare_regrid_outputs.py"
weights_script="${script_dir}/make_yy_regrid_weights.sh"
python_exec=${PYTHON:-python3}

usage() {
  sed -n '/^# Usage:/,/^# Exit status/p' "$0" | sed 's/^# \{0,1\}//'
  exit "${1:-1}"
}
fail() { >&2 echo "validate_regrid_smm.sh: $*"; exit 1; }

gem_output=""
outcfg=""
start_date=""
exp_date=""
num_days=31
monthly=0
resolution="1.0"
test_exec="${EXEC_STORAGE_DIR:+${EXEC_STORAGE_DIR}/canam_fst2nc}"
base_exec=""
weights_file=""
level_types="model pres"
out_dir="${PWD}/regrid_smm_validation"
deflate=".false."

while getopts "g:c:d:x:n:mr:t:b:w:l:o:zh" opt; do
  case $opt in
    g) gem_output=$OPTARG ;;
    c) outcfg=$OPTARG ;;
    d) start_date=$OPTARG ;;
    x) exp_date=$OPTARG ;;
    n) num_days=$OPTARG ;;
    m) monthly=1 ;;
    r) resolution=$OPTARG ;;
    t) test_exec=$OPTARG ;;
    b) base_exec=$OPTARG ;;
    w) weights_file=$OPTARG ;;
    l) level_types=$OPTARG ;;
    o) out_dir=$OPTARG ;;
    z) deflate=".true." ;;
    h) usage 0 ;;
    *) usage 1 ;;
  esac
done

# --- Check the arguments ---------------------------------------------------------------
[[ -n "$gem_output" && -d "$gem_output/model" ]] || fail "-g must be a directory holding model/"
[[ -n "$outcfg" && -f "$outcfg" ]]               || fail "-c must be the output settings file"
[[ "$start_date" =~ ^[0-9]{10}$ ]]               || fail "-d must be YYYYMMDDHH"
exp_date=${exp_date:-$start_date}
[[ "$exp_date" =~ ^[0-9]{10}$ ]]                 || fail "-x must be YYYYMMDDHH"
[[ "$num_days" =~ ^[0-9]+$ ]] && (( num_days >= 1 && num_days <= 31 )) || fail "-n must be 1-31"
[[ "$resolution" =~ ^[0-9]+(\.[0-9]+)?$ ]]       || fail "-r must be a number of degrees"
[[ -n "$test_exec" && -x "$test_exec" ]]         || fail "modified canam_fst2nc not found; give -t or set EXEC_STORAGE_DIR"
[[ -z "$base_exec" || -x "$base_exec" ]]         || fail "-b is not an executable: $base_exec"
[[ -z "$weights_file" || -s "$weights_file" ]]   || fail "-w: no such weight file: $weights_file"
[[ ! -e "$out_dir" ]]                            || fail "output directory already exists: $out_dir"
[[ -f "$compare_script" ]]                       || fail "comparison script not found: $compare_script"
"$python_exec" -c "import numpy, netCDF4" 2> /dev/null || \
  fail "$python_exec cannot import numpy and netCDF4 (set PYTHON to a Python that can)"

gem_output=$(cd "$gem_output" && pwd)
outcfg=$(readlink -f "$outcfg")
test_exec=$(readlink -f "$test_exec")
[[ -z "$base_exec" ]] || base_exec=$(readlink -f "$base_exec")

levels=()
for lev in $level_types; do
  case $lev in
    model|pres) ;;
    *) fail "-l: level types are 'model' and 'pres', not '$lev'" ;;
  esac
  if [[ -d "${gem_output}/${lev}" ]] && compgen -G "${gem_output}/${lev}/*" > /dev/null; then
    levels+=("$lev")
  else
    echo "validate_regrid_smm.sh: no ${lev} output in ${gem_output}; skipping ${lev}"
  fi
done
(( ${#levels[@]} > 0 )) || fail "nothing to convert"

if (( monthly )); then
  conv_index="01"
  conv_date=${start_date:0:8}
  num_days=0
else
  conv_index="00"
  conv_date=$start_date
fi

mkdir -p "$out_dir"
out_dir=$(cd "$out_dir" && pwd)
echo "validate_regrid_smm.sh: results in ${out_dir}"

# --- Weight file ---------------------------------------------------------------------
if [[ -z "$weights_file" ]]; then
  invariant_file="${gem_output}/model/${start_date}_00000000"
  [[ -f "$invariant_file" ]] || fail "no time-invariant output file ${invariant_file}; give -w"
  weights_file="${out_dir}/regrid_weights_${resolution}deg.nc"
  "$weights_script" -i "$invariant_file" -o "$weights_file" -r "$resolution" -e "$test_exec" \
    > "${out_dir}/make_weights.log" 2>&1 || { cat "${out_dir}/make_weights.log"; fail "making the weight file failed"; }
  echo "validate_regrid_smm.sh: weight file made (log: ${out_dir}/make_weights.log)"
else
  weights_file=$(readlink -f "$weights_file")
fi

# --- One working directory per case, set up as in regrid_fst2nc.sh ------------------
# setup_case <name> <regrid_method>
setup_case() {
  local name=$1 method=$2 workdir="${out_dir}/$1"
  mkdir -p "${workdir}/input" "${workdir}/output/model" "${workdir}/output/pres"
  ln -s "${gem_output}/model" "${workdir}/input/model"
  [[ -d "${gem_output}/pres" ]] && ln -s "${gem_output}/pres" "${workdir}/input/pres"
  cp "$outcfg" "${workdir}/input/output_settings"
  {
    echo "&regrid_opt"
    echo " Path_workdir_S = '${workdir}' ,"
    echo " outfile_type = 'ncf' ,"
    echo " runStart_S = '${start_date}' ,"
    echo " expDate_S = '${exp_date}' ,"
    echo " model_resol = ${resolution} ,"
    echo " nc_deflate_L = ${deflate} ,"
    echo " numDays = ${num_days} ,"
    if [[ "$method" == "SMM" ]]; then
      echo " regrid_method = 'SMM' ,"
      echo " weights_file = '${weights_file}' ,"
    fi
    echo "/"
  } > "${workdir}/regridding_settings.nml"
}

cases=()
execs=()
if [[ -n "$base_exec" ]]; then
  setup_case baseline_esmf ESMF; cases+=(baseline_esmf); execs+=("$base_exec")
fi
setup_case esmf ESMF; cases+=(esmf); execs+=("$test_exec")
setup_case smm SMM;   cases+=(smm);  execs+=("$test_exec")

# --- Run all converters side by side, one thread each --------------------------------
pids=()
labels=()
for i in "${!cases[@]}"; do
  for lev in "${levels[@]}"; do
    workdir="${out_dir}/${cases[$i]}"
    touch "${workdir}/error_status_${lev}_${conv_index}"
    ( cd "$workdir" && OMP_NUM_THREADS=1 "${execs[$i]}" "$conv_index" "$conv_date" "$lev" \
        > "${workdir}/convert_${lev}.log" 2>&1 ) &
    pids+=($!)
    labels+=("${cases[$i]}/${lev}")
  done
done
n_failed=0
for i in "${!pids[@]}"; do
  case_name=${labels[$i]%/*}
  lev=${labels[$i]#*/}
  status=0
  wait "${pids[$i]}" || status=$?
  # canam_fst2nc removes its error_status file only when it finishes normally
  if (( status != 0 )) || [[ -e "${out_dir}/${case_name}/error_status_${lev}_${conv_index}" ]]; then
    echo "validate_regrid_smm.sh: FAILED: ${labels[$i]} (status ${status}); log:"
    tail -n 40 "${out_dir}/${case_name}/convert_${lev}.log"
    n_failed=$(( n_failed + 1 ))
  else
    echo "validate_regrid_smm.sh: converted ${labels[$i]}"
  fi
done
(( n_failed == 0 )) || fail "${n_failed} conversion(s) failed; nothing compared"

# --- Compare --------------------------------------------------------------------------
result=0
if [[ -n "$base_exec" ]]; then
  echo "validate_regrid_smm.sh: ESMF mode, modified vs unmodified converter (must be bit-identical)"
  "$python_exec" "$compare_script" --quiet --tolerance 0 \
    "${out_dir}/baseline_esmf/output" "${out_dir}/esmf/output" \
    | tee "${out_dir}/compare_baseline_vs_esmf.txt" || result=1
else
  echo "validate_regrid_smm.sh: no -b given; bit-identity check skipped"
fi
echo "validate_regrid_smm.sh: SMM vs ESMF (relative tolerance 1e-5)"
"$python_exec" "$compare_script" --tolerance 1e-5 \
  "${out_dir}/esmf/output" "${out_dir}/smm/output" \
  > "${out_dir}/compare_esmf_vs_smm.txt" || result=1
tail -n 1 "${out_dir}/compare_esmf_vs_smm.txt"
grep '^ *FAIL' "${out_dir}/compare_esmf_vs_smm.txt" | head -n 20 || true
echo "validate_regrid_smm.sh: full SMM report: ${out_dir}/compare_esmf_vs_smm.txt"

if (( result == 0 )); then
  echo "validate_regrid_smm.sh: PASSED"
else
  echo "validate_regrid_smm.sh: FAILED"
fi
exit $result
