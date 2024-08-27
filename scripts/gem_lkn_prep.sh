#!/bin/bash

command -v r.date >/dev/null 2>&1      || { >&2 echo "r.date must be on your PATH!"; exit 1; }
command -v editfst >/dev/null 2>&1     || { >&2 echo "editfst must be on your PATH!"; exit 1; }
command -v rpy.nml_get >/dev/null 2>&1 || { >&2 echo "rpy.nml_get must be on your PATH!"; exit 1; }
if (( relax_lake == 1 )); then
  [[ -z $cslmamskfile ]]  && { >&2 echo "relax_lake = 1! cslmamskfile must be defined and pointed to the lake nudging mask file!"; exit 1; }
  [[ -z $cslmireffile ]]  && { >&2 echo "relax_lake = 1! cslmireffile must be defined and pointed to the lake nudging ice reference file!"; exit 1; }
  [[ -z $cslmtreffile ]]  && { >&2 echo "relax_lake = 1! cslmtreffile must be defined and pointed to the lake nudging temperature file!"; exit 1; }
  lake_ref_year=2004
fi
if (( relax_lake == 2 )); then
  [[ -z $cslmsbcfile ]]  && { >&2 echo "relax_lake = 2! cslmsbcfile must be defined and pointed to the lake nudging mask file!"; exit 1; }
  lake_ref_year=1995
fi
if (( lake_param > 0 )); then
  [[ -z $lakeparamfile ]]  && { >&2 echo "lake_param > 0! lakeparamfile must be defined and pointed to the lake nudging mask file!"; exit 1; }
fi

# Get keys needed for timestep loop from nml file
eval $(rpy.nml_get -u -k relax_cslm_param/iperiod_lake_cor | cut -f1 -d"!") #in hours
eval $(rpy.nml_get -u -k relax_cslm_param/lake_ref_year | cut -f1 -d"!")

current_datetime=$(echo ${GEMSET_STRT_DT} | cut -c1-8)
# Start from the previous 12Z to the run start date
current_hr=-12
current_datetime=$(r.date -V ${current_datetime} +${current_hr}H)

# Directive for positional parameters
cat << EOF > ./dir_coord
 desire(-1,["^^",">>",'^>'])
 end
EOF

lkn_iref_src=$cslmireffile
lkn_tref_src=$cslmtreffile

rm -f lkn_data_file
#===============================================================================
#  Prep the lake nudging data for the model run
#===============================================================================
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

  editfst -s ${lkn_iref_src} ${lkn_tref_src} -d lkn_data_file -i ./dir_lkn

  current_datetime=$(r.date -V ${current_datetime} +${iperiod_lake_cor}H)
  current_hr=$(( current_hr + iperiod_lake_cor ))

done

# Now add the lake mask and coord info from the reference lake data
editfst -s ${lkn_tref_src} -d lkn_data_file -i ./dir_coord
editfst -s $cslmamskfile -d lkn_data_file -i << EOF
 desire(-1,"AMSK",-1,-1,-1,-1,-1)
 end
EOF

# Store the resulting file in the input directory
mv lkn_data_file $phys_forcing_dir/lkn_data_file
