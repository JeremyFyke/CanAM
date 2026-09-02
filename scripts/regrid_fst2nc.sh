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
is_defined $job_stop_month      || { >&2 echo "job_stop_month must be defined!"; exit 1; }
is_defined $run_start_date      || { >&2 echo "run_start_date must be defined!"; exit 1; }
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
start_yyyymmdd=$(echo $job_start_date | sed "s/-//g" | cut -c1-8)
start_hh=$(printf "%02d" ${job_start_hour:-00})
start_yyyymmddhh=${start_yyyymmdd}${start_hh}

nc_deflate=.false.
if [[ -n ${with_nc_compress} ]] ; then
  if (( with_delhistFE==0 || with_dump_hist==1 )) && (( with_nc_compress > 0 )) ; then
     if [[ " ${canesm_dump_hist_suffix_list_agcm}" =~ " nc" ]] ; then
        nc_deflate=.true.
     fi
  fi
fi

cd $workdir
#~~~~~~~~~~~~~~~~~~~
# Get the input file
#~~~~~~~~~~~~~~~~~~~
[[ -e gem_output ]] && rm -rf gem_output
saved_output_directory=${model}gem
access gem_output $saved_output_directory

# get the run's output settings file
if [[ ! -e output_settings ]]; then
    access output_settings ${model_rs_atm}canamg_outcfg nocp=off
fi

rm -rf $workdir/input/model $workdir/input/pres
mkdir -p $workdir/output/model $workdir/output/pres
mkdir -p $workdir/input
ln -sf ${PWD}/gem_output/model $workdir/input/model
ln -sf ${PWD}/gem_output/pres $workdir/input/pres

mv output_settings $workdir/input/

# First create input namelist for the conversion/regridding program
rm -f regridding_settings.nml
echo "&regrid_opt" > regridding_settings.nml
echo " Path_workdir_S = '$workdir' , " >> regridding_settings.nml
echo " outfile_type = '${output_type}' , " >> regridding_settings.nml
echo " runStart_S = '${start_yyyymmddhh}' , " >> regridding_settings.nml
echo " expDate_S = '${exp_start_date}' ,  " >> regridding_settings.nml
echo " model_resol = ${AGCM_HXY_RES} , " >> regridding_settings.nml
echo " nc_deflate_L = ${nc_deflate} , " >> regridding_settings.nml

# Run the conversion program monthly, if date range is greater than 1 month (31 days), else run it daily
stop_yyyymmdd=$(echo $job_stop_date | sed "s/-//g" | cut -c1-8)
numHrs=$(r.date ${stop_yyyymmdd} ${start_yyyymmdd})
numDays=$(( (numHrs+24) / 24 ))
if (( numDays > 31 )) ; then
### Run the ESMF-based regrid program monthly
   echo " numDays = 0 , " >> regridding_settings.nml
   echo "/ "  >> regridding_settings.nml

   # This assumes model job_start_DD is not 29,30, or 31
   current_date=${start_yyyymmdd}
   mm=0
   while (( current_date < stop_yyyymmdd )); do
     # Increment the date variable by 1 month for the next iteration
     mm=$(( mm + 1 ))
     mo=$(printf "%02d" ${mm})
     for vertyp in model pres ; do
       touch error_status_${vertyp}_$mo
       (${conv_exec} $mo ${current_date} ${vertyp} > ${workdir}/monthly_regrid_${vertyp}_${mo}_job.log 2>&1) &
       sleep 3
     done
     current_date=$(date -d "$current_date +1 month" +"%Y%m%d")
   done
   total_months=$mm
else
   echo " numDays = $numDays , " >> regridding_settings.nml
   echo "/ "  >> regridding_settings.nml
   for vertyp in model pres ; do
     touch error_status_${vertyp}_00
     (${conv_exec} 00 ${start_yyyymmddhh} ${vertyp} > ${workdir}/monthly_regrid_${vertyp}_00_job.log 2>&1) &
     sleep 3
   done
fi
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

# Save the monthly netCDF output to the run database.
for vertyp in model pres ; do
   if [[ "$vertyp" == "model" ]] ; then
      oprefix=${uxxx}
   else
      oprefix="pc"
   fi
   if (( numDays > 31 )) ; then
      current_date=${start_yyyymmdd}
      for mm in $(seq 1 ${total_months}); do
          mo=$(printf "%02d" ${mm})
          ncdir=${oprefix}_${runid}_${current_date}_nc
          save $workdir/output/${vertyp}/ncdir/${start_yyyymmddhh}_${mo} $ncdir
          current_date=$(date -d "$current_date +1 month" +"%Y%m%d")
      done
   else
      ncdir=${oprefix}_${runid}_${start_yyyymmdd}_nc
      save $workdir/output/${vertyp}/ncdir/${start_yyyymmddhh}_00 $ncdir
   fi
done
set -x
