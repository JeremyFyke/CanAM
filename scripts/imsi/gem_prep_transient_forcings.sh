#!/bin/bash
set -x
#~~~~~~~~~~~~~~~~~~~~~~~
# Prep GEM forcing files
#~~~~~~~~~~~~~~~~~~~~~~~

# Check necessary arguments/environment
#---------------------------------------
[[ -z "$model_config" ]]        && { >&2 echo "model_config must be defined!"; exit 1; }
[[ -z "$em_aerosol_bc_scn_mode" ]]    && { >&2 echo "em_aerosol_bc_scn_mode must be defined!"; exit 1; }
[[ -z "$em_aerosol_oc_scn_mode" ]]    && { >&2 echo "em_aerosol_oc_scn_mode must be defined!"; exit 1; }
[[ -z "$em_aerosol_sulf_scn_mode" ]]    && { >&2 echo "em_aerosol_sulf_scn_mode must be defined!"; exit 1; }
[[ -z "$em_co2_scn_mode" ]]     && { >&2 echo "em_co2_scn_mode must be defined!"; exit 1; }
[[ -z "$conc_ozone_scn_mode" ]] && { >&2 echo "conc_ozone_scn_mode must be defined!"; exit 1; }
[[ -z "$vtau_scn_mode" ]]       && { >&2 echo "vtau_scn_mode must be defined!"; exit 1; }
[[ -z "$em_co2_scn_mode" ]]     && { >&2 echo "em_co2_scn_mode must be defined!"; exit 1; }
[[ -e aerosol_inputs ]]         || { >&2 echo "aerosol_inputs must exist! See your config's input file list"; exit 1; }
[[ -e ozone_inputs ]]           || { >&2 echo "ozone_inputs must exist! See your config's input file list"; exit 1; }
[[ -e vtau_inputs ]]            || { >&2 echo "vtau_inputs must exist! See your config's input file list"; exit 1; }
command -v r.date >/dev/null 2>&1  || { >&2 echo "r.date must be on your PATH!"; exit 1; }
command -v editfst >/dev/null 2>&1 || { >&2 echo "editfst must be on your PATH!"; exit 1; }
#if [[ $model_config == "AMIP" ]]; then  # cowardly commenting this for now, as it doesn't apply when SAS is enabled
if [[ "$cpl_bc_to_gem" = .false. ]] ; then
    [[ -z "$amip_bc_mode" ]]    && { >&2 echo "amip_bc_mode must be defined!"; exit 1 ;}
    [[ -e amip_bc_inputs ]]     || { >&2 echo "amip_bc_inputs must exist for AMIP mode!"; exit 1;}
fi

monthdates=(011600000000 011600000000 021412000000 031600000000 041512000000 051600000000 061512000000 071600000000 081600000000 091512000000 101600000000 111512000000 121600000000 011600000000)

bc_emis_fields='BAIP,BSTP,BSHP,BFIP,BSFP,BABP,BSAP,BBIP'
oc_emis_fields='OAIP,OSTP,OSHP,OFIP,OSFP,OABP,OSAP,OBIP'
su_emis_fields='SAIP,SSTP,SSHL,SFIP,SSFP,SABP,SSAP,SBIP'
co2_emis_fields='ECOL'
oz_conc_fields='OZ'
vtau_fields='SLS1,SLS2,SLS3,SLS4,SLE1,SLE2,SLE3,SLE4,
             SLG1,SLG2,SLG3,SLG4,
             LLS1,LLS2,LLS3,LLS4,LLS5,LLS6,LLS7,LLS8,LLS9,
             LLE1,LLE2,LLE3,LLE4,LLE5,LLE6,LLE7,LLE8,LLE9,
             EL55,EL11,PRES'
             
amip_bc=""
if [ "$cpl_bc_to_gem" == ".false." ] ; then
  amip_bc="sst_sic_sicn"
  amip_bc_fields='SST,SIC,SICN'
fi

rm -f canam_gem_forcings.fst tmp_emis_anal
for transients in su_emis bc_emis oc_emis co2_emis oz_conc vtau; do
   refmnt=0  # Initialize reference month to '0' for all transients' mode
   input_file=aerosol_inputs
   if [ "${transients}" == "bc_emis" ] ; then
      if [ "${em_aerosol_bc_scn_mode}" == "99999" ]; then
              transients_mode=${em_aerosol_scn_mode}
      else
              transients_mode=${em_aerosol_bc_scn_mode}
      fi
      transient_fields=${bc_emis_fields}
   elif [ "${transients}" == "oc_emis" ] ; then
      if [ ${em_aerosol_oc_scn_mode} == "99999" ]; then
              transients_mode=${em_aerosol_scn_mode}
      else
              transients_mode=${em_aerosol_oc_scn_mode}
      fi
      transient_fields=${oc_emis_fields}
   elif [ "${transients}" == "su_emis" ] ; then
      if [ ${em_aerosol_sulf_scn_mode} == "99999" ]; then
              transients_mode=${em_aerosol_scn_mode}
      else
              transients_mode=${em_aerosol_sulf_scn_mode}
      fi
      transient_fields=${su_emis_fields}
   elif [ "${transients}" == "co2_emis" ] ; then
      transients_mode=${em_co2_scn_mode}
      transient_fields=${co2_emis_fields}
      input_file=co2_inputs
   elif [ "${transients}" == "oz_conc" ] ; then
      transients_mode=${conc_ozone_scn_mode}
      transient_fields=${oz_conc_fields}
      input_file=ozone_inputs
   elif [ "${transients}" == "vtau" ] ; then
      transients_mode=${vtau_scn_mode}
      transient_fields=${vtau_fields}
      # If VTAU scenario mode is +ve YYYYMM, the set the reference month
      if [ ${vtau_scn_mode} -ge 100000 ] ; then
         refmnt=$(echo $((10#${vtau_scn_mode})) | cut -c5-6)
         refmnt=$((10#${refmnt}))
      fi
      input_file=vtau_inputs
   fi
   
   transient_fields=$(echo ${transient_fields} | sed "s|[[:space:]]||g")

   transients_mode=${transients_mode#-}
   if [ ${transients_mode} -le 1000 ] ; then
      refyear=${job_start_year}
   else
      refyear=$(echo $((10#${transients_mode})) | cut -c1-4)
   fi

   drefyear=$(printf "%04d" ${refyear})

   thisyear=${job_start_year}
   padded_year=$(printf "%04d" ${thisyear})
   cmcdate0=$(r.date ${padded_year}0101)
   mn=${job_start_month}
   nmm=$(( mn + 1 ))
   # Check if the start date is after the mid-month when forcings are read
   if (( job_start_day > mid_month_days[$nmm] )) ;then
      mn=$(( mn + 1 ))
   fi
   for mm in $(seq 1 ${total_months}) ; do
      # Reset the month count if we cross the year boundary
      if (( mn > 12 )); then
         thisyear=$(( thisyear + 1 ))
         padded_year=$(printf "%04d" ${thisyear})
         cmcdate0=$(r.date ${padded_year}0101)
         mn=1
      fi

      # Read the first mid-month value corresponding to start_month/start_day at the begining of the run
      if (( mm == 1 )); then
         modeldatetime=$(printf "%04d%02d%02d00" ${job_start_year} ${job_start_month} ${job_start_day})
      else
        modeldatetime=$(r.date =${cmcdate0} +${mid_month_days[$mn]}D)
      fi
      if (( refmnt == 0 )) ; then
         refdatetime=$(echo ${drefyear}${monthdates[$mn]})
      else
         refdatetime=$(echo ${drefyear}${monthdates[$refmnt]})
      fi
      incmcdate=$(r.date ${refdatetime})
      rm -f dir_transients
      for fld in $(echo ${transient_fields} | xargs -n 5 -d , | tr ' ' ','); do
         select_fld=$(echo $fld | sed "s|,|','|g")
         echo " desire(-1,['$(echo $fld | sed "s|,|','|g")'],-1,${incmcdate},-1,-1,-1)" >>dir_transients
      done

      oucmcdate=$(r.date ${modeldatetime})
      cat << EOF >> ./dir_transients
 zap(-1,-1,-1,${oucmcdate},-1,-1,-1)
 stdcopi(-1)
 end
EOF
      # Write out the fields
      ### Special treatment for CO2 zero CO2 emission
      ### Assume zero CO2 emission if co2_inputs is not present
      if [[ "${transients}" == "co2_emis" ]] && [[ ! -f co2_inputs ]] ; then
         pgsm -iment canam_gem_forcings.fst -ozsrt co2_inputs -i <<EOF
  SORTIE(STD, 4000, R)
  LIREE('SAIP', ' ', ${oucmcdate}, -1, -1, -1, ' ')
  PFOIS(0.0, 0.0, 1.0)
  ECRITS('ECOL', -32, -1, -1, -1, -1, -1, -1, -1, non)
EOF
         editfst -s co2_inputs -d canam_gem_forcings.fst -m errors -i 0
         rm -f co2_inputs
      else

         editfst -s ${input_file} -d canam_gem_forcings.fst -m errors -i ./dir_transients
      fi

      mn=$(( mn + 1 ))
   done

done #transients_loop
rm -f ./dir_transients

# Add grid information from latest used transient file
editfst -s ${input_file} -d canam_gem_forcings.fst -m errors -i << EOF
 desire(-1,['^^','>>','^>'])
 end
EOF

# Store the resulting file in the input directory
rm -f $phys_forcing_dir/canam_gem_forcings.fst
mv canam_gem_forcings.fst $phys_forcing_dir/canam_gem_forcings.fst

# Add AMIP boundary condition fields (SST,SIC, and SICN)
if [[ "${model_config}" != "ESM" && "$cpl_bc_to_gem" = .false. ]] ; then

   if (( amip_bc_mode < 0 )) || (( amip_bc_mode == job_start_year )) ; then # transient AMIP boundary condition mode
      editfst -s amip_bc_inputs -d analysis.fst -m errors -i <<EOF
 desire(-1,['SST','SIC','SICN'])
 desire(-1,['^^','>>','^>'])
 end
EOF
   else # repeated annual cycle mode
     refyear=$(printf "%04d" ${amip_bc_mode})
     refyear_prev=$((10#${refyear} - 1))
     modelyear_prev=$(( modelyear - 1 ))
     modelyear_next=$(( modelyear + 1 ))
     refyear_next=$(( 10#${refyear} + 1 ))

     amip_mid_month_dates=(1216 0116 0215 0316 0416 0516 0616 0716 0816 0916 1016 1116 1216 0116)
     refdatetime=( $(echo ${refyear_prev}${amip_mid_month_dates[0]}"000000") )
     modeldatetime=( $(echo ${modelyear_prev}${amip_mid_month_dates[0]}"000000") )
     modelyear=$(printf "%04d" $job_start_year)
     for mm in {1..12} ; do
        refdatetime+=( $(echo ${refyear}${amip_mid_month_dates[$mm]}"000000") )
        modeldatetime+=( $(echo ${modelyear}${amip_mid_month_dates[$mm]}"000000") )
     done
     refdatetime+=( $(echo ${refyear_next}${amip_mid_month_dates[13]}"000000") )
     modeldatetime+=( $(echo ${modelyear_next}${amip_mid_month_dates[13]}"000000") )
     rm -f dir_amip_bc
     echo "  desire(-1,['^^','>>','^>'])" >>dir_amip_bc
     for dt in ${!refdatetime[@]} ; do
        incmcdate=$(r.date ${refdatetime[$dt]})
        oucmcdate=$(r.date ${modeldatetime[$dt]})
        echo " desire(-1,['SST','SIC','SICN'],-1,${incmcdate},-1,-1,-1)" >>dir_amip_bc
        echo " zap(-1,-1,-1,${oucmcdate},-1,-1,-1)" >>dir_amip_bc
        echo " stdcopi(-1)" >>dir_amip_bc
     done
     echo " end" >>dir_amip_bc
     editfst -s amip_bc_inputs -d analysis.fst -i ./dir_amip_bc
   fi
fi
