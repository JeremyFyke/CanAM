#!/bin/bash
# Using in the input restart for the AGCM, prep the contained files to setup for the
#   model simluation
set -e

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Make sure we have the desired input vars
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
is_defined $gem_input_dir           || { >&2 echo "gem_input_dir must be defined!"; exit 1 ;}
is_defined $gem_config_dir          || { >&2 echo "gem_config_dir must be defined!"; exit 1 ;}
is_defined $phys_from_rest          || { >&2 echo "phys_from_rest must be defined!"; exit 1; }
is_defined $job_start_year          || { >&2 echo "job_start_year must be defined!"; exit 1; }
is_defined $job_start_month         || { >&2 echo "job_start_month must be defined!"; exit 1; }
is_defined $job_start_day           || { >&2 echo "job_start_day must be defined!"; exit 1; }
is_on_path editfst                  || { >&2 echo "editfst must exist!"; exit 1 ;}

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Get the restart bundle (if required)
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
if [ "${phys_from_rest}" == ".true." ] ; then
    echo "Not retrieving AGCM restart bundle ... doing initialization run"
    echo "  Additional files will be added to the analysis file"
else
    _using_previous_restart=1
fi

#~~~~~~~~~~~~~~~~~~~~~~~~
# Physics restart fields
#~~~~~~~~~~~~~~~~~~~~~~~~
if (( _using_previous_restart == 1 )); then
   if [ "${phys_restart_type}" == "fst" ] ; then
      # Add restart file to model ANALYSIS
      editfst -s input_agcm_restart/GEMPHYS_RESTART.fst -d ${gem_input_dir}/cfg_0000/ANALYSIS -m errors -i 0
   else
      # NOTE: we currently need this fake tar file as a signal file for GEM
      touch ${gem_input_dir}/cfg_0000/BUSPER.tar
      mkdir ${gem_config_dir}/busper
      for gemsrt in input_agcm_restart/GEMPHYS_RESTART/* ; do
        ln -sf $(pwd)/$gemrst ${gem_config_dir}/busper/$(basename ${gemrst})
      done
   fi
fi

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Prep dynamics restart fields
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#-- create directory locations
date_string=$(printf "%04d%02d%02d.000000" $job_start_year $job_start_month $job_start_day)
phys_fields_dir=${gem_input_dir}/cfg_0000/MODEL_ANALYSIS/VALID_${date_string}
dyn_fields_dir=${gem_input_dir}/cfg_0000/MODEL_INREP/VALID_${date_string}
mkdir -p $phys_fields_dir
mkdir -p $dyn_fields_dir

#-- store files and store names in content
# dyn fields
if (( _using_previous_restart == 1 )); then
   ln -sf $(pwd)/input_agcm_restart/GEMDYN_RESTART.fst $dyn_fields_dir/dynfields.fst
else
   ln -sf $(pwd)/gemdyn_init_file $dyn_fields_dir/dynfields.fst
fi
echo "1" > $dyn_fields_dir/content
echo "dynfields.fst" >> $dyn_fields_dir/content
