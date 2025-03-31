#!/bin/bash
set -e

[[ -z "$agcm_classic" ]]        && { >&2 echo "agcm_classic must be defined!"; exit 1; }
[[ -z "$lndcvrmod" ]]           && { >&2 echo "lndcvrmod must be defined!"; exit 1; }
[[ -z "$phys_forcing_dir" ]]    && { >&2 echo "phys_forcing_dir must be defined!"; exit 1; } 
[[ -z "$phys_from_rest" ]]      && { >&2 echo "phys_from_rest must be defined!"; exit 1; }
command -v editfst >/dev/null 2>&1 || { >&2 echo "editfst must be on your PATH!"; exit 1; }

rm -f analysis.fst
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
editfst -s srf_aux_inputs -d analysis.fst -i << EOF
 desire(-1,[${srf_aux_fields}])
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
editfst -s ipemi_inputs -d analysis.fst -i << EOF
 desire(-1,['SPOT','ST01','ST02','ST03','ST04','ST06'])
 desire(-1,['ST13','ST14','ST15','ST16','ST17'])
 desire(-1,['ESCV','EHCV','ESEV','EHEV'])
 desire(-1,['^^','>>','^>'])
 end
EOF

if [ "${phys_from_rest}" == ".true." ] ; then
   # These are only needed for initializing the model, they are subsequently
   # taken from the Physics restart
   editfst -s srf_analysis_inputs -d analysis.fst -i 0
fi

# The climatological CanAM IPEMI and oxidant fields are now processed as annually, as part of
# model "transient" forcings, to make it easier to read in the physics_input_table
source $CANAM_SRC_ROOT/scripts/imsi/gem_prep_clim_forcings.sh

# prep the climatology file
rm -f canam_gem_climato.fst
# #-- First extract the needed contents from the IPEMI file
# editfst -s ipemi_inputs -d canam_gem_climato.fst -i << EOF
#  desire(-1,['DMSL','EDML','OSTL','UZ0L','PDSL','FWAL','FAIR'])
#  desire(-1,['^^','>>','^>'])
# EOF

# #Extract chemical oxidant fields (including the stratospheric aerosol's TROP field) from the OXIDANTS file
# editfst -s oxidants_inputs -d canam_gem_climato.fst -i << EOF
#  desire(-1,['TROL','H2OL','HNOL','NH3L','NH4L','NO3L','O3L','OHL'])
#  desire(-1,['^^','>>','^>','!!'])
#  end
# EOF

#Add lightning climatologies from the auxilliary surface forcing file
if [ "${agcm_classic}" == ".false." ] ; then
  editfst -s srf_aux_inputs -d canam_gem_climato.fst -i << EOF
 desire(-1,['LGT1'])
 desire(-1,['^^','>>','^>'])
 end
EOF
fi

# potentially get lake nudging file
if (( relax_lake > 0 )) || (( lake_param > 0 )); then
    # source $CANAM_SRC_ROOT/scripts/gem_lkn_prep.sh
    >&2 echo "Lake nudging not yet supported"
    exit 1
fi

