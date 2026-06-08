#!/bin/bash
#
# Currently assumes:
#   - we aren't crossing year boundaries
#   - we start at the beginning of a month, and end at the end of one
#
#   TODO:
#       - assess what the GEM_TICTAC_FILE is
set -ex

is_defined $runid               || { >&2 echo "runid must be defined!"; exit 1; }
is_defined $job_start_date      || { >&2 echo "job_start_date must be defined!"; exit 1; }
is_defined $job_start_year      || { >&2 echo "job_start_year must be defined!"; exit 1; }
is_defined $job_start_month     || { >&2 echo "job_start_month must be defined!"; exit 1; }
is_defined $job_stop_date       || { >&2 echo "job_stop_date must be defined!"; exit 1; }
is_defined $job_stop_year       || { >&2 echo "job_stop_year must be defined!"; exit 1; }
is_defined $job_stop_month      || { >&2 echo "job_stop_month must be defined!"; exit 1; }
is_defined $run_start_date      || { >&2 echo "run_start_date must be defined!"; exit 1; }
is_defined $POSTPROC_CHUNK_SIZE || { >&2 echo "POSTPROC_CHUNK_SIZE must be defined!"; exit 1; }
is_defined $months              || { >&2 echo "months (model chunk size) must be defined!"; exit 1; }
is_defined $uxxx                || { >&2 echo "uxxx (model file prefix) must be defined!"; exit 1; }
is_defined $EXEC_STORAGE_DIR    || { >&2 echo "EXEC_STORAGE_DIR must be defined!"; exit 1; }
is_on_path access               || { >&2 echo "access must be on your PATH!"; exit 1; }
is_on_path save                 || { >&2 echo "save must be on your PATH!"; exit 1; }
is_on_path sortvar              || { >&2 echo "sortvar must be on your PATH!"; exit 1; }
is_on_path ccc                  || { >&2 echo "ccc must be on your PATH!"; exit 1; }
is_on_path select               || { >&2 echo "select must be on your PATH!"; exit 1; }
is_on_path txt2bin              || { >&2 echo "txt2bin must be on your PATH!"; exit 1; }

#--------------------------------------------------------------------
# Script start
#--------------------------------------------------------------------
function split_ccc_field {
  mn=$1

  if [ -z "$F_UFMTENDIAN" ] ; then
      F_UFMTENDIAN='big' ; export F_UFMTENDIAN
  fi
  FORT_BUFFERED=TRUE ; export FORT_BUFFERED
  FORT_BUFFERCOUNT=100 ; export FORT_BUFFERCOUNT
  FORT_BLOCKSIZE=1048576 ; export FORT_BLOCKSIZE
  export AWK=awk

  cd $workdir/output/model/gsdir/${gem_date_string}00_${mn}

  # Create the invariant TRIN and PARM records needed for (some) CanDIAG scripts
  # get israd (steps of output frequency of accumulated variables)
  lonsl=$(ggstat FLND | grep FLND | tail -1 | awk '{printf "%5d", $6}')
  nlat=$(ggstat FLND | grep FLND | tail -1 | awk '{printf "%5d", $7}')

  israd=$((israd/delt))
  # get isgg and isbeg (unit in steps)
  isgg=$((isgg/delt))
  isbeg=$((isbeg/delt))
  rm -f dummy parm.*
  echo " +PARM                                         "   > parm.txt
  echo "    nlat=$(( nlat + 0 ))                       "  >> parm.txt
  echo "    lonsl=$(( lonsl + 0 ))                     "  >> parm.txt
  echo "    ilev=${ilev}                               "  >> parm.txt
  echo "    levs=$(( ilev + 1 ))                       "  >> parm.txt
  echo "    delt=${delt}                               "  >> parm.txt
  echo "    isgg=${isgg}                               "  >> parm.txt
  echo "    isbeg=${isbeg}                             "  >> parm.txt
  echo "    israd=${israd}                             "  >> parm.txt
  txt2bin parm.txt PARM output=PARM_out
  rm -f parm.txt PARM_out

  # access tracers_info and convert to binary
  if [[ ! -e TRACERS_INFO ]]; then
      access TRACERS_INFO ${uxxx}_${runid}_${padded_stop_year}_m${padded_stop_month}_tracers_info nocp=off
  fi
  echo " +TRIN" > txt2bin_tr.in
  cat TRACERS_INFO >> txt2bin_tr.in
  txt2bin txt2bin_tr.in TRIN output=TRINFO_out
  rm -f TRINFO_out txt2bin_tr.in

  # Single-level tracer diagnostics.
  # VInn - vertical integral,
  # XKnn/XLnn - lowest level concentration,
  # XFnn - surface flux.
  #tracer diagnostics
  tracer_diag_fields=(VIXX VMXX VSXX XFXX XKXX XLXX)

  # Select and keep phi on the thermo levels only
  if [[ -f PHI ]]; then
    sortvar PHI TEMP tempo; mv tempo PHI
  fi

  # Split px into thermal levels (APT) and momentum levels (APM)
  if [[ -f PX ]]; then
    sortvar PX TEMP tempo
    echo "C*  NEWNAM  APT"|ccc newnam tempo APT
    rm -f tempo

    sortvar PX U tempo
    echo "C*  NEWNAM  APM"|ccc newnam tempo APM
    rm -f PX tempo
  fi

  # Other renames
  if [[ -f HU ]]; then
    echo "C*  NEWNAM   ES"|ccc newnam HU ES
    rm -f HU
  fi
  if [[ -f HR ]]; then
    echo "C*  NEWNAM RHUM"|ccc newnam HR RHUM
    rm -f HR
  fi
  if [[ -f PN ]]; then
    echo "C*  NEWNAM PNSL"|ccc newnam PN PNSL
    rm -f PN
  fi
  if [[ -f WW ]]; then
    echo "C*  NEWNAM OMEG"|ccc newnam WW OMEG
    rm -f WW
  fi
  # Rename TTPAK label for CanDIAG deck
  if [[ -f GR ]]; then
    echo "C*  NEWNAM   TT"|ccc newnam GR TT
    rm -f GR
  fi

  #Split up single-level tracer diagnostic fields into component vectors
  source TRACERS_INFO
  for var in ${tracer_diag_fields[@]} ; do
     if [[ -f $var ]] ; then
        ntr=1
        while [ $ntr -le $ntrac ] ; do
           i2=$(printf "%02d" ${ntr})
           eval xn=\${it$i2}
           if [ -n ${xn} ] ; then
              xnnn="${var:0:2}$i2"
              rm -f $xnnn TMP0
              echo "SELECT    STEPS         1 999999999    1 LEVS   $i2   $i2 NAME $var" | ccc select $var TMP0 || true
              printf "C*RELABL   GRID           $var  $i2\nC*RELABL   GRID           $xnnn   1" | ccc relabl TMP0 $xnnn
              rm -f TMP0
           fi
           ntr=$(( ntr + 1 ))
        done
        rm -f $var
     fi
  done

  rm -f TRACERS_INFO

# Split up single level diagnostic radiative forcing calculations
  rf_diag_fields=(FSGX FCSX RFSX RFCX FCLX FLGX FDLX FLCX FSRX FRCX FSOX OLRX OLCX FSLX)
  for var in ${rf_diag_fields[@]} ; do
     if [[ -f $var ]] ; then
        # Determine the number of levels for the variable
        stamp=`ggstat $var | grep GRID | head -1 | cut -c9-22`
        nrfp=`ggstat $var | grep "$stamp" | wc -l`
        ntr=1
        while [ $ntr -le $nrfp ] ; do
           i1=$(printf "%1d" ${ntr})
           eval xn=\${it$i1}
           echo $i1
           if [ -n ${xn} ] ; then
              xnnn="${var:0:3}$i1"
              echo $i1 $xnnn
              rm -f $xnnn TMP0
              echo "SELECT    STEPS         1 999999999    1 LEVS    $i1    $i1 NAME $var" | ccc select $var TMP0 || true
              printf "C*RELABL   GRID           $var   $i1\nC*RELABL   GRID           $xnnn   1" | ccc relabl TMP0 $xnnn
              rm -f TMP0
           fi
           ntr=$(( ntr + 1 ))
           if [[ -f "$xnnn" && ! -s "$xnnn" ]]; then
              rm -f $xnnn
           fi
        done
        rm -f $var
     fi
  done

}

workdir=$(pwd)

# "gs" directory output file format; 'ncf'=> netCDF; 'ccc'=> CCCma legacy file format, 'fst'=>RPN FSTD
output_type="ccc"
conv_exec=${EXEC_STORAGE_DIR}/canam_fst2nc

exp_yyyymmdd=$(echo $run_start_date | sed "s/-//g" | cut -c1-8)
exp_hh=$(printf "%02d" ${run_start_hour:-00})
exp_start_date=${exp_yyyymmdd}${exp_hh}
job_yyyymmdd=$(echo $job_start_date | sed "s/-//g" | cut -c1-8)
job_hh=$(printf "%02d" ${job_start_hour:-00})
job_yyyymmddhh=${job_yyyymmdd}${job_hh}

num_model_chunks_per_post_proc=$(( POSTPROC_CHUNK_SIZE / months ))
cd $workdir
rm -rf $workdir/input/model
for n in $(seq ${num_model_chunks_per_post_proc}); do

    #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    # Determine dates for this chunk
    #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    date_array=( $(determine_job_dates segment_start_date=$job_start_date job_chunk_duration=$months num_chunks_ran=$((n-1))) )

    # populate start vars
    chunk_start_date=${date_array[0]}
    chunk_start_array=( ${chunk_start_date//-/ } )
    padded_start_year=${chunk_start_array[0]}
    padded_start_month=${chunk_start_array[1]}
    padded_start_day=${chunk_start_array[2]}
    chunk_start_year=$(strip_leading_zeros $padded_start_year)
    chunk_start_month=$(strip_leading_zeros $padded_start_month)
    chunk_start_day=$(strip_leading_zeros $padded_start_day)

    # populate stop vars
    chunk_stop_date=${date_array[1]}
    chunk_stop_array=( ${chunk_stop_date//-/ } )
    padded_stop_year=${chunk_stop_array[0]}
    padded_stop_month=${chunk_stop_array[1]}
    padded_stop_day=${chunk_stop_array[2]}
    chunk_stop_year=$(strip_leading_zeros $padded_stop_year)
    chunk_stop_month=$(strip_leading_zeros $padded_stop_month)
    chunk_stop_day=$(strip_leading_zeros $padded_stop_day)

    #~~~~~~~~~~~~~~~~~~~
    # Get the input file
    #~~~~~~~~~~~~~~~~~~~
    [[ -e gem_output ]] && rm -rf gem_output
    saved_output_directory=${uxxx}_${runid}_${padded_start_year}_m${padded_start_month}_gem
    access gem_output_$n $saved_output_directory

    # get the run's output settings file
    if [[ ! -e output_settings ]]; then
        access output_settings ${uxxx}_${runid}_${padded_stop_year}_m${padded_stop_month}_canamg_outcfg nocp=off
    fi

    if (( num_model_chunks_per_post_proc > 1 )) ; then
       mkdir -p $workdir/input/model $workdir/output/model
       for item in ${PWD}/gem_output_$n/model/* ; do
          basefilename=$(basename "$item")
          ln -sf "$item" $workdir/input/model/$basefilename
       done
    else
       mkdir -p $workdir/output/model
       mkdir -p $workdir/input
       ln -sf ${PWD}/gem_output_$n/model $workdir/input/model
    fi

    mv output_settings $workdir/input/
    gem_date_string=$( echo $chunk_start_date | sed "s/-//g" )

    # First, create input namelist for the conversion/regridding program
    rm -f regridding_settings.nml
    echo "&regrid_opt" > regridding_settings.nml
    echo " Path_workdir_S = '$workdir' , " >> regridding_settings.nml
    echo " outfile_type = '${output_type}' , " >> regridding_settings.nml
    echo " runDate_S = '${gem_date_string}00' , " >> regridding_settings.nml
    echo " runStart_S = '${job_yyyymmddhh}' , " >> regridding_settings.nml
    echo " expDate_S = '${exp_start_date}' ,  " >> regridding_settings.nml
    echo " numDays = 0 , " >> regridding_settings.nml
    echo " model_resol = ${AGCM_HXY_RES} , " >> regridding_settings.nml
    echo "/ "  >> regridding_settings.nml
    ### Run the ESMF-based regrid program monthly (only on model levels)
    for mm in $(seq $chunk_start_month $chunk_stop_month) ; do
        mo=$(printf "%02d" ${mm})
        touch error_status_model_$mo
        (${conv_exec} $mo "model" > ${workdir}/monthly_regrid_model_${mo}_job.log 2>&1) &
        sleep 3
    done
    sleep 3
done
wait

for n in $(seq ${num_model_chunks_per_post_proc}); do
    #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    # Determine dates for this chunk
    #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    date_array=( $(determine_job_dates segment_start_date=$job_start_date job_chunk_duration=$months num_chunks_ran=$((n-1))) )

    # populate start vars
    chunk_start_date=${date_array[0]}
    chunk_start_array=( ${chunk_start_date//-/ } )
    padded_start_year=${chunk_start_array[0]}
    padded_start_month=${chunk_start_array[1]}
    padded_start_day=${chunk_start_array[2]}
    chunk_start_year=$(strip_leading_zeros $padded_start_year)
    chunk_start_month=$(strip_leading_zeros $padded_start_month)
    chunk_start_day=$(strip_leading_zeros $padded_start_day)

    # populate stop vars
    chunk_stop_date=${date_array[1]}
    chunk_stop_array=( ${chunk_stop_date//-/ } )
    padded_stop_year=${chunk_stop_array[0]}
    padded_stop_month=${chunk_stop_array[1]}
    padded_stop_day=${chunk_stop_array[2]}
    chunk_stop_year=$(strip_leading_zeros $padded_stop_year)
    chunk_stop_month=$(strip_leading_zeros $padded_stop_month)
    chunk_stop_day=$(strip_leading_zeros $padded_stop_day)

    #Check if any of the conversion program instances failed
    if compgen -G "${workdir}/error_status_*" > /dev/null; then
       echo "Conversion program failed ..."
       for mm in $(seq $chunk_start_month $chunk_stop_month) ; do
           mo=$(printf "%02d" ${mm})
           cat ${workdir}/monthly_regrid_model_${mo}_job.log
       done
       exit 1
    else
       echo "All conversion program threads completed succesfully"
    fi

    gem_date_string=$( echo $chunk_start_date | sed "s/-//g" )
    for mm in $(seq ${chunk_start_month} ${chunk_stop_month}); do
        mo=$(printf "%02d" ${mm})
        (split_ccc_field $mo > monthly_ccc_field_split_${mo}.log 2>&1) &
        pids[${mm}]=$!
        sleep 3
    done

    # Wait for each pid explicitly and check their exit status, and
    # Save the monthly CCCma output to the run database.
    failures=""
    for mm in $(seq ${chunk_start_month} ${chunk_stop_month}); do
        mo=$(printf "%02d" ${mm})

        wait ${pids[${mm}]} || failures="${failures} $mm"

        gsdir=${uxxx}_${runid}_${padded_start_year}_m${mo}_gs
        save $workdir/output/model/gsdir/${gem_date_string}00_${mo} $gsdir
    done

    cd ${workdir}
    if [[ -z ${failures} ]]; then
        echo "All conversion tasks completed successfully!"
        echo "  Model history files in CCCma format created"
    else
        echo "Failures detected!"
        for mm in ${failures}; do
            echo "===================== Output from conversion for month $mm ============================"
            cat ${workdir}/monthly_ccc_field_split_$(printf "%02d" ${mm}).log
            echo ""
        done
        exit 1
    fi
    set -x
done
