#!/bin/bash
set -e

[[ -z "$agcm_classic" ]]                && { >&2 echo "agcm_classic must be defined!"; exit 1; }
[[ -z "$lndcvrmod" ]]                   && { >&2 echo "lndcvrmod must be defined!"; exit 1; }
[[ -z "$job_start_date" ]]              && { >&2 echo "job_start_date must be defined!"; exit 1; }
[[ -z "$run_start_date" ]]              && { >&2 echo "run_start_date must be defined!"; exit 1; }
[[ -z "$CANAM_GEM_ALBTAB_FILE" ]]       && { >&2 echo "CANAM_GEM_ALBTAB_FILE must be defined!"; exit 1; }
[[ -z "$CANAM_GEM_VARSOLAR_FILE" ]]     && { >&2 echo "CANAM_GEM_VARSOLAR_FILE must be defined!"; exit 1; }
[[ -z "$CANAM_GEM_SRF_ANALYSIS_FILE" ]] && { >&2 echo "CANAM_GEM_SRF_ANALYSIS_FILE must be defined!"; exit 1; }
[[ -z "$CANAM_GEM_SRF_AUX_FILE" ]]      && { >&2 echo "CANAM_GEM_SRF_AUX_FILE must be defined!"; exit 1; }
[[ -z "$CANAM_GEM_IPEMI_FILE" ]]        && { >&2 echo "CANAM_GEM_IPEMI_FILE must be defined!"; exit 1; }
[[ -z "$CANAM_GEM_OXIDANTS_FILE" ]]     && { >&2 echo "CANAM_GEM_OXIDANTS_FILE must be defined!"; exit 1; }
command -v editfst >/dev/null 2>&1 || { >&2 echo "editfst must be on your PATH!"; exit 1; }

rm -f analysis.fst
source $CANAM_SRC_ROOT/scripts/gem_forcings_prep.sh

# get prep the land cover inputs if we are updating it constantly (i.e. lndcvrmod = 12345)
#   or we're at the beginning of a run
if [ "${agcm_classic}" == ".true." ] ; then
  srf_aux_fields="'WETS','LGT1','SOPH'"
  source $CANAM_SRC_ROOT/scripts/gem_lndcvr_prep_classic.sh
else
  srf_aux_fields="'WETS'"
  source $CANAM_SRC_ROOT/scripts/gem_lndcvr_prep.sh
fi
editfst -s ${CANAM_GEM_SRF_AUX_FILE} -d analysis.fst -i << EOF
 desire(-1,[${srf_aux_fields}])
 end
EOF

# get albedo forcing table
alb_target=${phys_forcing_dir}/albtab.fst
ln -sf $CANAM_GEM_ALBTAB_FILE $alb_target

# get solar variablility file
solvar_target=${phys_forcing_dir}/varsolar.fst
ln -sf $CANAM_GEM_VARSOLAR_FILE $solvar_target

# Get PAM Look-up tables, if enabled
if [ "${pam_opt}" = ".true." ] ; then
  [ ! -s COAGDAT ]  && access COAGDAT  $coagdat na
  [ ! -s ACTDAT1 ]  && access ACTDAT1  $actdat1 na
  [ ! -s SSDAT   ]  && access SSDAT    $ssdat na
  mv COAGDAT ACTDAT1 SSDAT ${phys_forcing_dir}/
fi

# get the ipemi file and extra fields to the analysis file before putting it
#   in the desired location
#
# NOTE: the forcings prep script above adds fields to analysis.fst when agcm_init==1
#       to support a physics cold start
#
ln -sf ${CANAM_GEM_IPEMI_FILE} ipemi.fst
editfst -s ipemi.fst -d analysis.fst -i << EOF
 desire(-1,['SPOT','ST01','ST02','ST03','ST04','ST06'])
 desire(-1,['ST13','ST14','ST15','ST16','ST17'])
 desire(-1,['ESCV','EHCV','ESEV','EHEV'])
 desire(-1,['^^','>>','^>'])
 end
EOF

if [ ${run_start_date} == ${job_start_date} ] ; then
   # These are only needed for initializing the model, they are subsequently
   # taken from the Physics restart
   editfst -s ${CANAM_GEM_SRF_ANALYSIS_FILE} -d analysis.fst -i 0
fi

# prep the climatology file
rm -f canam_gem_climato.fst
#-- First extract the needed contents from the IPEMI file
editfst -s ipemi.fst -d canam_gem_climato.fst -i << EOF
 desire(-1,['DMSL','EDML','OSTL','UZ0L','PDSL','FWAL','FAIR'])
 desire(-1,['^^','>>','^>'])
EOF

#Extract chemical oxidant fields (including the stratospheric aerosol's TROP field) from the OXIDANTS file
editfst -s ${CANAM_GEM_OXIDANTS_FILE} -d canam_gem_climato.fst -i << EOF
 desire(-1,['TROL','H2OL','HNOL','NH3L','NH4L','NO3L','O3L','OHL'])
 desire(-1,['^^','>>','^>','!!'])
 end
EOF

#Add lightning climatologies from the auxilliary surface forcing file
if [ "${agcm_classic}" == ".false." ] ; then
  editfst -s ${CANAM_GEM_SRF_AUX_FILE} -d canam_gem_climato.fst -i << EOF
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

