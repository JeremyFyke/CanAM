#!/bin/bash
set -e

[[ -z "$agcm_classic" ]]        && { >&2 echo "agcm_classic must be defined!"; exit 1; }
[[ -z "$lndcvrmod" ]]           && { >&2 echo "lndcvrmod must be defined!"; exit 1; }
[[ -z "$phys_forcing_dir" ]]    && { >&2 echo "phys_forcing_dir must be defined!"; exit 1; } 
[[ -z "$phys_from_rest" ]]      && { >&2 echo "phys_from_rest must be defined!"; exit 1; }
[[ -z "${config_namelist}" ]]   && { >&2 echo "config_namelist must be defined!"; exit 1; }
[[ -z "${job_start_date}" ]]    && { >&2 echo "job_start_date must be defined!"; exit 1; }
[[ -z "${job_stop_date}" ]]     && { >&2 echo "job_stop_date must be defined!"; exit 1; }
command -v editfst >/dev/null 2>&1     || { >&2 echo "editfst must be on your PATH!"; exit 1; }
command -v rpy.nml_get >/dev/null 2>&1 || { >&2 echo "rpy.nml_get must be on your PATH!"; exit 1; }

# Define dates (years and months) needed for the run chunk
tmp_array=( ${job_start_date//-/ } )
start_year=$(strip_leading_zeros ${tmp_array[0]})
start_month=$(strip_leading_zeros ${tmp_array[1]})
tmp_array=( ${job_stop_date//-/ } )
stop_year=$(strip_leading_zeros ${tmp_array[0]})
stop_month=$(strip_leading_zeros ${tmp_array[1]})
mid_month_days=(0 -16 15 45 74 105 135 166 196 227 258 288 319 349)

# Figure out how many months lie between the two dates
if (( stop_month >= start_month )); then
   full_years=$(( stop_year - start_year ))
   left_over_months=$(( stop_month - start_month + 1 ))
else
   full_years=$(( stop_year - start_year - 1 ))
   left_over_months=$(( ( 12 - start_month + 1 ) + stop_month ))
fi
total_months=$(( full_years * 12 + left_over_months + 1 )) #Require 1 extra month for forcings input

rm -f analysis.fst
# The analysis file is created in gem_prep_transient_forcings script in AMIP mode
source $CANAM_SRC_ROOT/scripts/imsi/gem_prep_transient_forcings.sh

# get prep the land cover inputs if we are updating it constantly (i.e. lndcvrmod = 12345)
#   or we're at the beginning of a run
if [ "${agcm_classic}" == ".true." ] ; then
  srf_aux_fields="'WETS','LGT1','SOPH'"
  source $CANAM_SRC_ROOT/scripts/imsi/gem_lndcvr_prep_classic.sh
else
  srf_aux_fields="'WETS'"
  source $CANAM_SRC_ROOT/scripts/imsi/gem_lndcvr_prep.sh
fi
editfst -s srf_aux_inputs -d analysis.fst -m errors -i << EOF
 desire(-1,[${srf_aux_fields}])
 desire(-1,['^^','>>','^>'])
 end
EOF

# move albedo forcing table into gem phys input dir
alb_target=${phys_forcing_dir}/albtab.fst
mv albedo_table $alb_target

# move solar variability file into gem phys input dir
solvar_target=${phys_forcing_dir}/varsolar.fst
mv solvar_inputs $solvar_target

# Get PAM Look-up tables, if enabled
if [ "${pam_opt}" = ".true." ] ; then
  mv COAGDAT ACTDAT1 SSDAT ${phys_forcing_dir}/
fi

# get the ipemi file and extra fields to the analysis file before putting it
#   in the desired location
#
# NOTE: the forcings prep script above adds fields to analysis.fst when agcm_init==1
#       to support a physics cold start
#
editfst -s ipemi_inputs -d analysis.fst -m errors -i << EOF
 desire(-1,['SPOT','ST01','ST02','ST03','ST04','ST06'])
 desire(-1,['ST13','ST14','ST15','ST16','ST17'])
 desire(-1,['ESCV','EHCV','ESEV','EHEV'])
 desire(-1,['^^','>>','^>'])
 end
EOF

if [ "${phys_from_rest}" == ".true." ] ; then
   # These are only needed for initializing the model, they are subsequently
   # taken from the Physics restart
   editfst -s srf_analysis_inputs -d analysis.fst -m errors -i 0

   editfst -s gemdyn_init_file -d analysis.fst -m errors -i << EOF
 desire(-1,['!!'])
 end
EOF
fi

# prep the climatology file
rm -f canam_gem_climato.fst

# The climatological CanAM IPEMI and oxidant fields are now processed as annually, as part of
# model "transient" forcings, to make it easier to read in the physics_input_table
source $CANAM_SRC_ROOT/scripts/imsi/gem_prep_clim_forcings.sh

#Add lightning climatologies from the auxilliary surface forcing file
if [ "${agcm_classic}" == ".false." ] ; then
  editfst -s srf_aux_inputs -d canam_gem_climato.fst -m errors -i << EOF
 desire(-1,['LGT1'])
 desire(-1,['^^','>>','^>'])
 end
EOF
else
 touch canam_gem_climato.fst
fi

eval $(rpy.nml_get -f ${config_namelist} -u -k phys_options/relax_lake | cut -f1 -d"!")
eval $(rpy.nml_get -f ${config_namelist} -u -k relax_cslm_param/lake_param | cut -f1 -d"!")
# potentially get lake nudging file
if (( relax_lake > 0 )) || (( lake_param > 0 )); then
    source $CANAM_SRC_ROOT/scripts/imsi/gem_lkn_prep.sh
fi

