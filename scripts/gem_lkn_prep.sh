#!/bin/bash

[[ -z "${namelist_file}" ]]           && { >&2 echo "namelist_file must be defined!"; exit 1; }
[[ -z "${job_start_year}" ]]          && { >&2 echo "job_start_year must be defined!"; exit 1; }
[[ -z "${job_start_month}" ]]         && { >&2 echo "job_start_month must be defined!"; exit 1; }
[[ -z "${job_start_day}" ]]           && { >&2 echo "job_start_day must be defined!"; exit 1; }
command -v r.date >/dev/null 2>&1      || { >&2 echo "r.date must be on your PATH!"; exit 1; }
command -v editfst >/dev/null 2>&1     || { >&2 echo "editfst must be on your PATH!"; exit 1; }
command -v rpy.nml_get >/dev/null 2>&1 || { >&2 echo "rpy.nml_get must be on your PATH!"; exit 1; }
if (( relax_lake == 1 )); then
  [[ -z "$CANAM_GEM_LAKE_MASK_FILE" ]]  && { >&2 echo "relax_lake = 1! CANAM_GEM_LAKE_MASK_FILE must be defined and pointed to the lake nudging mask file!"; exit 1; }
  [[ -z "$CANAM_GEM_LAKE_IREF_FILE" ]]  && { >&2 echo "relax_lake = 1! CANAM_GEM_LAKE_IREF_FILE must be defined and pointed to the lake nudging ice reference file!"; exit 1; }
  [[ -z "$CANAM_GEM_LAKE_TREF_FILE" ]]  && { >&2 echo "relax_lake = 1! CANAM_GEM_LAKE_TREF_FILE must be defined and pointed to the lake nudging temperature file!"; exit 1; }
  lake_ref_year=2004
fi
if (( relax_lake == 2 )); then
  [[ -z "$CANAM_GEM_LAKE_MASK_FILE" ]]  && { >&2 echo "relax_lake = 2! CANAM_GEM_LAKE_MASK_FILE must be defined and pointed to the lake nudging mask file!"; exit 1; }
  lake_ref_year=1995
fi
if (( lake_param > 0 )); then
  [[ -z "$CANAM_GEM_LAKE_PARAM_FILE" ]]  && { >&2 echo "lake_param > 0! CANAM_GEM_LAKE_PARAM_FILE must be defined and pointed to the lake nudging mask file!"; exit 1; }
fi

# Get keys needed for timestep loop from nml file
eval $(rpy.nml_get -f ${namelist_file} -u -k relax_cslm_param/iperiod_lake_cor | cut -f1 -d"!") #in hours
eval $(rpy.nml_get -f ${namelist_file} -u -k relax_cslm_param/lake_ref_year | cut -f1 -d"!")

# Start from the previous 12Z to the run start date
current_hr=-12
start_datetime=$(printf "%04d%02d%02d00" ${job_start_year} $job_start_month $job_start_day)
current_datetime=$(r.date -V ${start_datetime} +${current_hr}H)

# Directive for positional parameters
cat << EOF > ./dir_coord
 desire(-1,["^^",">>",'^>'])
 end
EOF

rm -f lkn_data_file
#===============================================================================
#  Prep the lake nudging data for the model run
#===============================================================================
# First get the length of model run in hours
eval $(rpy.nml_get -f ${namelist_file} -u -k step/Fcst_end_S)
runlength=$(echo ${Fcst_end_S} | tr '[:lower:]' '[:upper:]')
if [[ $runlength == *D ]] ; then
  runlength=$((${runlength%D}*24))
else
  runlength=${runlength%H}
fi
end_hr=$(( runlength + iperiod_lake_cor ))
while [[ ${current_hr} -le ${end_hr} ]] ; do

  lkn_ref_datetime=${lake_ref_year}$(echo ${current_datetime} | cut -c5-16)
  cmcdate=$(r.date ${current_datetime})
  lkn_ref_cmcdate=$(r.date ${lkn_ref_datetime})

  cat << EOF > ./dir_lkn
 desire(-1,-1,-1,${lkn_ref_cmcdate},-1,-1)
 zap(-1,-1,-1,${cmcdate},-1,-1)
 stdcopi(-1)
EOF

  editfst -s ${CANAM_GEM_LAKE_IREF_FILE} ${CANAM_GEM_LAKE_TREF_FILE} -d lkn_data_file -i ./dir_lkn

  current_datetime=$(r.date -V ${current_datetime} +${iperiod_lake_cor}H)
  current_hr=$(( current_hr + iperiod_lake_cor ))

done

# Now add the lake mask and coord info from the reference lake data
editfst -s ${CANAM_GEM_LAKE_TREF_FILE} -d lkn_data_file -i ./dir_coord
editfst -s ${CANAM_GEM_LAKE_MASK_FILE} -d lkn_data_file -i << EOF
 desire(-1,"AMSK",-1,-1,-1,-1,-1)
 end
EOF

# Store the resulting file in the input directory
mv lkn_data_file $phys_forcing_dir/lkn_data_file
