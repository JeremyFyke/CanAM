#!/bin/bash
set -x
#~~~~~~~~~~~~~~~~~~~~~~~
# Set the invariant atmospheric model runtime namelist options
#~~~~~~~~~~~~~~~~~~~~~~~

# Check necessary arguments/environment
#---------------------------------------
[[ -z "$CANAM_GEM_restart_file" ]] && { >&2 echo "CANAM_GEM_restart_file must be defined!"; exit 1; }
[[ -z "$CANAM_GEM_settings_template" ]] && { >&2 echo "CANAM_GEM_settings_template must be defined!"; exit 1; }
[[ -z "$CANAM_settings_template" ]] && { >&2 echo "CANAM_settings_template must be defined!"; exit 1; }
[[ -z "$CANAM_classic_settings_template" ]] && { >&2 echo "CANAM_classic_settings_template must be defined!"; exit 1; }
[[ -z "$CANAM_GEM_outcfg_template" ]] && { >&2 echo "CANAM_GEM_outcfg_template must be defined!"; exit 1; }
command -v rpy.nml_set >/dev/null 2>&1  || { >&2 echo "rpy.nml_set must be on your PATH!"; exit 1; }
command -v rpy.nml_get >/dev/null 2>&1  || { >&2 echo "rpy.nml_get must be on your PATH!"; exit 1; }

cp ${CANAM_GEM_settings_template} gem_settings.nml
# Append the canam_settings to the gem_settings namelist file
cat ${CANAM_settings_template} >> gem_settings.nml
cp ${CANAM_GEM_outcfg_template} outcfg.out

# set delt (time step of model run)
rpy.nml_set -f gem_settings.nml step/Step_dt=${CanAM_delt}

# AMIP or Coupled (ESM) mode;
if [[ "${CANESM_mode}" == "ESM" ]] ; then
   cpl_mode=.true.
else
   cpl_mode=.false.
fi
rpy.nml_set -f gem_settings.nml canam_gem_cfgs/cplocn_l=${cpl_mode}

if [[ "${CANAM_GEM_restart_file}" == "phy_fst_restart" ]] ; then
   fst_restart_mode=.true.
else
   fst_restart_mode=.false.
fi
rpy.nml_set -f gem_settings.nml canam_gem_cfgs/phy_fst_restart_l=${fst_restart_mode}

## set icsw/iclw (radiative transfer frequencies)
rpy.nml_set -f gem_settings.nml freq_cfgs/icsw=${icsw}
rpy.nml_set -f gem_settings.nml freq_cfgs/iclw=${iclw}
## get israd (output frequency of accumulated variables
rpy.nml_set -f gem_settings.nml freq_cfgs/isgg=${isgg}
rpy.nml_set -f gem_settings.nml freq_cfgs/israd=${israd}
rpy.nml_set -f gem_settings.nml freq_cfgs/isbeg=${isbeg}
rpy.nml_set -f gem_settings.nml freq_cfgs/ishf=${ishf}
rpy.nml_set -f gem_settings.nml freq_cfgs/isgg=${isgg}

# Set phy_options over-rides
rpy.nml_set -f gem_settings.nml phys_options/use_gem=${use_gem}
rpy.nml_set -f gem_settings.nml phys_options/agcm_classic=${agcm_classic:-.false.}
rpy.nml_set -f gem_settings.nml phys_options/with_solvar=${with_solvar}
rpy.nml_set -f gem_settings.nml diag_switches/canam_mach=${canam_mach_l}
rpy.nml_set -f gem_settings.nml phys_options/pam=${pam:-.false.}
rpy.nml_set -f gem_settings.nml phys_options/pla=${pla:-.false.}
rpy.nml_set -f gem_settings.nml diag_switches/xtrapla1=${xtrapla1:-.false.}
rpy.nml_set -f gem_settings.nml diag_switches/xtrapla2=${xtrapla2:-.false.}

rpy.nml_set -f gem_settings.nml phys_options/cpl_gtio_l=${cpl_gtio_l}

rpy.nml_set -f gem_settings.nml phys_options/relax_lake=${relax_lake:-0}
rpy.nml_set -f gem_settings.nml relax_cslm_param/lake_ref_year=${lake_ref_year:-2004}
rpy.nml_set -f gem_settings.nml relax_cslm_param/lake_param=${lake_param:-0}

rpy.nml_set -f gem_settings.nml ctem_params/lndcvrmod=${lndcvrmod}

rpy.nml_set -f gem_settings.nml em_scenario_cfgs/em_aerosol_bc_scn_mode=${em_aerosol_bc_scn_mode}
rpy.nml_set -f gem_settings.nml em_scenario_cfgs/em_aerosol_oc_scn_mode=${em_aerosol_oc_scn_mode}
rpy.nml_set -f gem_settings.nml em_scenario_cfgs/em_aerosol_sulf_scn_mode=${em_aerosol_sulf_scn_mode}
rpy.nml_set -f gem_settings.nml em_scenario_cfgs/em_co2_scn_mode=${em_co2_scn_mode}
rpy.nml_set -f gem_settings.nml em_scenario_cfgs/conc_ozone_scn_mode=${conc_ozone_scn_mode}
rpy.nml_set -f gem_settings.nml em_scenario_cfgs/ghg_ch4_scn_mode=${ghg_ch4_scn_mode}
rpy.nml_set -f gem_settings.nml em_scenario_cfgs/ghg_co2_scn_mode=${ghg_co2_scn_mode}
rpy.nml_set -f gem_settings.nml em_scenario_cfgs/ghg_n2o_scn_mode=${ghg_n2o_scn_mode}
rpy.nml_set -f gem_settings.nml em_scenario_cfgs/ghg_f11_scn_mode=${ghg_f11_scn_mode}
rpy.nml_set -f gem_settings.nml em_scenario_cfgs/ghg_f12_scn_mode=${ghg_f12_scn_mode}
rpy.nml_set -f gem_settings.nml em_scenario_cfgs/vtau_scn_mode=${vtau_scn_mode}
rpy.nml_set -f gem_settings.nml em_scenario_cfgs/vtaufile_type=${vtaufile_type}

# Set tracer configurations
rpy.nml_set -f gem_settings.nml tracer_config/tr_monot=\'"${tr_monot}"\'
rpy.nml_set -f gem_settings.nml tracer_config/tr_massc=\'"${tr_massc}"\'
rpy.nml_set -f gem_settings.nml tracer_config/tr_intp=${tr_intp}
rpy.nml_set -f gem_settings.nml tracer_config/tr_hzd=${tr_hzd}
rpy.nml_set -f gem_settings.nml tracer_config/tr_min=${tr_min}
rpy.nml_set -f gem_settings.nml tracer_config/moistc=\'"${moistc}"\'
rpy.nml_set -f gem_settings.nml tracer_config/itrvarc=\'"${itrvarc}"\'
rpy.nml_set -f gem_settings.nml tracer_config/sref=${sref}

# Spectral nudging configurations (if set)
rpy.nml_set -f gem_settings.nml spn/Spn_freq=${spn_freq:--1}

eval $(rpy.nml_get -f gem_settings.nml -n phys_options agcm_classic -k)
if [ "${agcm_classic}" == ".true." ] ; then
# Append the CLASSIC settings file to the gem_settings namelist file
  cat ${CANAM_classic_settings_template} >> gem_settings.nml
  rpy.nml_set -f gem_settings.nml joboptions/transientPOPD=${transientPOPD}
  rpy.nml_set -f gem_settings.nml joboptions/fixedYearPOPD=${fixedYearPOPD:-1850}
  rpy.nml_set -f gem_settings.nml joboptions/Ncycle_on=${Ncycle_on}
  rpy.nml_set -f gem_settings.nml joboptions/transientDEP=${transientDEP}
  rpy.nml_set -f gem_settings.nml joboptions/fixedYearDEP=${fixedYearDEP:-1850}
  rpy.nml_set -f gem_settings.nml joboptions/transientFER=${transientFER}
  rpy.nml_set -f gem_settings.nml joboptions/fixedYearFER=${fixedYearFER:-1850}
  rpy.nml_set -f gem_settings.nml joboptions/fracSnowParam=${fracSnowParam}
  rpy.nml_set -f gem_settings.nml joboptions/EcTResistancePart=${EcTResistancePart}
fi

# Update the output setting (outcfg.out);
# First get the length of model run in hours
eval $(rpy.nml_get Fcst_end_S -n step -f gem_settings.nml -k)
runlength=$(echo ${Fcst_end_S} | tr '[:lower:]' '[:upper:]')
if [[ $runlength == *D ]] ; then
  runlength=$((${runlength%D}*24))
else
  runlength=${runlength%H}
fi
sed -i 's/laststep/'"${runlength}"'/g' outcfg.out
sed -i 's/outfreq/'"${outfreq}"'/g' outcfg.out
sed -i 's/isbeg_hr/'"${isbeg_hr}"'/g' outcfg.out
sed -i 's/israd_hr/'"${israd_hr}"'/g' outcfg.out

#Output precision for all variable (except for those defined in Out_xnbits_s).
rpy.nml_set -f gem_settings.nml out/Out3_nbitg=${gem_output_nbitg:-16}
# Set the model output frequency
rpy.nml_set -f gem_settings.nml out/Out3_close_interval_S=\'${outfreq}h\'
# Break the "Sortie" post-processing task into 12 chunks of the first 360 days of model run,
# such that post-processing of the last 5 days last quickly enough for the "model_restart" task
# to run and initiate the next cycle.
sortie_int=$(( (360*24) / (12*outfreq) ))
rpy.nml_set -f gem_settings.nml out/Out3_postproc_fact=${sortie_int}

