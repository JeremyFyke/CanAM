#!/bin/bash
#
# Currently assumes:
#   - we aren't crossing year boundaries
#   - we start at the beginning of a month, and end at the end of one
#
#   TODO:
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

#--------------------------------------------------------------------
# Script start
#--------------------------------------------------------------------
workdir=$(pwd)

# "gs" directory output file format; 'ncf'=> netCDF; 'ccc'=> CCCma legacy file format, 'fst'=>RPN FSTD
output_type="ncf"
conv_exec=${EXEC_STORAGE_DIR}/canam_fst2nc

exp_yyyymmdd=$(echo $run_start_date | sed "s/-//g" | cut -c1-8)
exp_hh=$(printf "%02d" ${run_start_hour:-00})
exp_start_date=${exp_yyyymmdd}${exp_hh}
job_yyyymmdd=$(echo $job_start_date | sed "s/-//g" | cut -c1-8)
job_hh=$(printf "%02d" ${job_start_hour:-00})
job_yyyymmddhh=${job_yyyymmdd}${job_hh}
num_model_chunks_per_post_proc=$(( POSTPROC_CHUNK_SIZE / months ))

nc_deflate=.false.
if [[ -n ${with_nc_compress} ]] ; then
  if (( with_delhistFE==0 || with_dump_hist==1 )) && (( with_nc_compress > 0 )) ; then
     if [[ " ${canesm_dump_hist_suffix_list_agcm}" =~ " nc" ]] ; then
        nc_deflate=.true.
     fi
  fi
fi

cd $workdir
rm -rf $workdir/input/model $workdir/input/pres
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
    [[ -e gem_output_$n ]] && rm -rf gem_output_$n
    saved_output_directory=${uxxx}_${runid}_${padded_start_year}_m${padded_start_month}_gem
    access gem_output_$n $saved_output_directory

    # get the run's output settings file
    if [[ ! -e output_settings ]]; then
        access output_settings ${uxxx}_${runid}_${padded_stop_year}_m${padded_stop_month}_canamg_outcfg nocp=off
    fi

    mkdir -p $workdir/output/model $workdir/output/pres
    if (( num_model_chunks_per_post_proc > 1 )) ; then
       mkdir -p $workdir/input/model $workdir/input/pres
       for item in ${PWD}/gem_output_$n/model/* ; do
          basefilename=$(basename "$item")
          ln -sf "$item" $workdir/input/model/$basefilename
       done
       for item in ${PWD}/gem_output_$n/pres/* ; do
          basefilename=$(basename "$item")
          ln -sf "$item" $workdir/input/pres/$basefilename
       done
    else
       mkdir -p $workdir/input
       ln -sf ${PWD}/gem_output_$n/model $workdir/input/model
       ln -sf ${PWD}/gem_output_$n/pres $workdir/input/pres
    fi

    mv output_settings $workdir/input/
    gem_date_string=$( echo $chunk_start_date | sed "s/-//g" )

    ### Run the ESMF-based regrid program monthly
    # First create input namelist for the conversion/regridding program
    rm -f regridding_settings.nml
    echo "&regrid_opt" > regridding_settings.nml
    echo " Path_workdir_S = '$workdir' , " >> regridding_settings.nml
    echo " outfile_type = '${output_type}' , " >> regridding_settings.nml
    echo " runDate_S = '${gem_date_string}00' , " >> regridding_settings.nml
    echo " runStart_S = '${job_yyyymmddhh}' , " >> regridding_settings.nml
    echo " expDate_S = '${exp_start_date}' ,  " >> regridding_settings.nml
    echo " model_resol = ${AGCM_HXY_RES} , " >> regridding_settings.nml
    echo " nc_deflate_L = ${nc_deflate} , " >> regridding_settings.nml

    # Run the conversion program monthly, if date range is greater than 1 month, else run it daily
    if (( (chunk_stop_month - chunk_start_month) >= 1 )) ; then
       echo " numDays = 0 , " >> regridding_settings.nml
       echo "/ "  >> regridding_settings.nml
       for mm in $(seq $chunk_start_month $chunk_stop_month) ; do

         mo=$(printf "%02d" ${mm})
         for vertyp in model pres ; do
           touch error_status_${vertyp}_$mo
           (${conv_exec} $mo ${vertyp} > ${workdir}/monthly_regrid_${vertyp}_${mo}_job.log 2>&1) &
           sleep 3
         done
       done
    else
       echo " numDays = 1 , " >> regridding_settings.nml
       echo "/ "  >> regridding_settings.nml
       for vertyp in model pres ; do
         touch error_status_${vertyp}_00
         (${conv_exec} 00 ${vertyp} > ${workdir}/monthly_regrid_${vertyp}_00_job.log 2>&1) &
         sleep 3
       done
    fi
done
wait

#Check if any of the conversion program instances failed
if compgen -G "${workdir}/error_status_*" > /dev/null; then
   echo "Conversion program for CanAM output failed ..."
   loglist=$(ls ${workdir}/error_status_*)
   for errStatus in $loglist ; do
       statusfn=$(basename "$errStatus")
       vertyp=$(echo $statusfn | cut -d '_' -f3)
       mo=$(echo $statusfn | cut -d '_' -f4)
       echo "======= Output from conversion on ${vertyp} levels for month $mo ======="
       cat ${workdir}/monthly_regrid_${vertyp}_${mo}_job.log
   done
   exit 1
else
   echo "All conversion tasks completed successfully!"
   echo "  Model history files in netCDF format created"
fi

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

    gem_date_string=$( echo $chunk_start_date | sed "s/-//g" )
    # Save the monthly netCDF output to the run database.
    for vertyp in model pres ; do
       if [[ "$vertyp" == "model" ]] ; then
          oprefix=${uxxx}
       else
          oprefix="pc"
       fi
       for mm in $(seq ${chunk_start_month} ${chunk_stop_month}); do
           mo=$(printf "%02d" ${mm})
           ncdir=${oprefix}_${runid}_${padded_start_year}_m${mo}_nc
           save $workdir/output/${vertyp}/ncdir/${gem_date_string}00_${mo} $ncdir
       done
    done
    set -x

done
