#!/bin/bash
set -x
#~~~~~~~~~~~~~~~~~~~~~~~
# Prep GEM forcing files
#~~~~~~~~~~~~~~~~~~~~~~~

# Check necessary arguments/environment
#---------------------------------------
[[ -z "$CANAM_GEM_AEROSOLS_DIR" ]] && { >&2 echo "CANAM_GEM_AEROSOLS_DIR must be defined!"; exit 1; }
[[ -z "$CANAM_GEM_OZONE_DIR" ]]    && { >&2 echo "CANAM_GEM_OZONE_DIR must be defined!"; exit 1; }
[[ -z "$CANAM_GEM_VTAU_DIR" ]]     && { >&2 echo "CANAM_GEM_VTAU_DIR must be defined!"; exit 1; }
[[ -z "$job_start_year" ]]         && { >&2 echo "job_start_year must be defined!"; exit 1; }
[[ -z "$job_start_month" ]]        && { >&2 echo "job_start_month must be defined!"; exit 1; }
[[ -z "$job_start_day" ]]          && { >&2 echo "job_start_day must be defined!"; exit 1; }
[[ -z "$phys_from_rest" ]]         && { >&2 echo "phys_from_rest must be defined!"; exit 1; }
[[ -z "$config" ]]                 && { >&2 echo "config must be defined!"; exit 1; }
[[ -z "$em_aerosol_scn_mode" ]]    && { >&2 echo "em_aerosol_scn_mode must be defined!"; exit 1; }
[[ -z "$conc_ozone_scn_mode" ]]    && { >&2 echo "conc_ozone_scn_mode must be defined!"; exit 1; }
[[ -z "$vtau_scn_mode" ]]          && { >&2 echo "vtau_scn_mode must be defined!"; exit 1; }
command -v r.date >/dev/null 2>&1  || { >&2 echo "r.date must be on your PATH!"; exit 1; }
command -v editfst >/dev/null 2>&1 || { >&2 echo "editfst must be on your PATH!"; exit 1; }
if (( agcm_init == 1 )); then
    [[ -z $gemdyn_init_file ]]  && { >&2 echo "agcm_init = 1! gemdyn_init_file must be defined and point to where the dynamics initial condition file is!"; exit 1; }
fi
if [[ "$cpl_bc_to_gem" = .false. ]] ; then
    [[ -z "$amip_bc_mode" ]]              && { >&2 echo "amip_bc_mode must be defined!"; exit 1 ;}
    [[ -z "$CANAM_GEM_AMIP_INPUT_DIR" ]]  && { >&2 echo "CANAM_GEM_AMIP_INPUT_DIR must be defined!"; exit 1; }
fi

modelyear=$job_start_year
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
for transients in su_emis bc_emis oc_emis co2_emis oz_conc vtau ${amip_bc} ; do
   refmnt=0  # Initialize reference month to '0' for all transients' mode
   input_file=input_transient_tmp.fst
   input_en_dir=${CANAM_GEM_AEROSOLS_DIR}
   if [ "${transients}" == "bc_emis" ] ; then
      transients_mode=${em_aerosol_scn_mode}
      transient_fields=${bc_emis_fields}
   elif [ "${transients}" == "oc_emis" ] ; then
      transients_mode=${em_aerosol_scn_mode}
      transient_fields=${oc_emis_fields}
   elif [ "${transients}" == "su_emis" ] ; then
      transients_mode=${em_aerosol_scn_mode}
      transient_fields=${su_emis_fields}
   elif [ "${transients}" == "co2_emis" ] ; then
      transients_mode=${em_co2_scn_mode}
      transient_fields=${co2_emis_fields}
      input_en_dir=${CANAM_GEM_CO2EMIS_DIR}
   elif [ "${transients}" == "oz_conc" ] ; then
      transients_mode=${conc_ozone_scn_mode}
      transient_fields=${oz_conc_fields}
      input_en_dir=${CANAM_GEM_OZONE_DIR}
   elif [ "${transients}" == "vtau" ] ; then
      transients_mode=${vtau_scn_mode}
      transient_fields=${vtau_fields}
      # If VTAU scenario mode is +ve YYYYMM, the set the reference month
      if [ ${vtau_scn_mode} -ge 100000 ] ; then
         refmnt=$(echo $((10#${vtau_scn_mode})) | cut -c5-6)
         refmnt=$((10#${refmnt}))
      fi
      input_en_dir=${CANAM_GEM_VTAU_DIR}
   elif [ "${transients}" == "sst_sic_sicn" ] ; then
      transients_mode=${amip_bc_mode}
      transient_fields=${amip_bc_fields}
      input_file=input_amipbc_tmp.fst
      input_en_dir=$CANAM_GEM_AMIP_INPUT_DIR
      monthdates=(120112000000 010112000000 020112000000 030112000000 040112000000 050112000000 060112000000 070112000000 080112000000 090112000000 100112000000 110112000000 120112000000 010112000000)
   fi
   
   transient_fields=$(echo ${transient_fields} | sed "s|[[:space:]]||g")

   transients_mode=${transients_mode#-}
   if [ ${transients_mode} -le 1000 ] ; then
      refyear=${modelyear}
      # Limit the reference years to the input data years of availability
      if [ ${modelyear} -gt 2014 ] ; then
         refyear=2014
      fi
      if [ ${modelyear} -lt 1850 ] ; then
         refyear=1850
      fi
   else
      refyear=$(echo $((10#${transients_mode})) | cut -c1-4)
   fi

   refyear_is_modelyear=0
   if [ ${modelyear} == ${refyear} ] ; then
      refyear_is_modelyear=1
   fi
   
   drefyear=$(printf "%04d" ${refyear})
   if [[ "${transients}" == "sst_sic_sicn" ]] ; then
      amipdata_file=$(echo ${CANAM_GEM_AMIP_INPUT_DIR}/*${drefyear}* | xargs -n 1 basename)
     # [[ -f $amipdata_file ]] && { >&2 echo "$amipdata_file doesn't exist!" ; exit 1 ; }
      ln -sf ${CANAM_GEM_AMIP_INPUT_DIR}/${amipdata_file} amipbc_input_tmp0.fst

      #Relabel "GT" to "SST" in the original AMIP boundary condition input file
       editfst -s amipbc_input_tmp0.fst -d ${input_file} -m errors -i << EOF
 desire(-1,['GT'])
 zap(-1,'SST',-1,-1,-1,-1,-1)
 stdcopi(-1)
 desire(-1,['SIC','SICN','^^','>>','^>'])
 stdcopi(-1)
 end
EOF


      # Exit the for loop if we're running the RCM, 'cos the AMIP BC are hourly instead of monthly
      if [[ "${config}" == "RCM" ]] ; then
         break
      fi
   # Special treatment for CO2 zero CO2 emission
   # Assume zero CO2 emission if ${CANAM_GEM_OZONE_DIR} is not defined.
   elif [[ "${transients}" == "co2_emis" ]] && [[ -z "$CANAM_GEM_CO2EMIS_DIR" ]] ; then
      for dt in ${!refdatetime[@]} ; do
         if [ ${dt} == 0 ] ; then
            continue
         fi
         oucmcdate=$(r.date ${modeldatetime[$dt]})
         pgsm -iment canam_gem_forcings.fst -ozsrt co2_emis.fst -i <<EOF
  SORTIE(STD, 4000, R)
  LIREE('SAIP', ' ', ${oucmcdate}, -1, -1, -1, ' ')
  PFOIS(0.0, 0.0, 1.0)
  ECRITS('ECOL', -32, -1, -1, -1, -1, -1, -1, -1, non)
EOF
      done
      editfst -s co2_emis.fst -d canam_gem_forcings.fst -i 0
      rm -f co2_emis.fst

      if [ -e tmp_emis_anal ] ; then
         oucmcdate=$(r.date ${modeldatetime0})
         pgsm -iment tmp_emis_anal -ozsrt co2_emis.fst -i <<EOF
 SORTIE(STD, 4000, R)
 LIREE('SAIP', ' ', ${oucmcdate}, -1, -1, -1, ' ')
 PFOIS(0.0, 0.0, 1.0)
 ECRITS('ECOL', -32, -1, -1, -1, -1, -1, -1, -1, non)
EOF
         editfst -s co2_emis.fst -d tmp_emis_anal -i 0
         rm -f co2_emis.fst
      fi

      continue

   else
      transient_file=${input_en_dir}/*_${drefyear}.fst
      [[ -f $transient_file ]] && { >&2 echo "$transient_file doesn't exist!" ; exit 1 ; }
      ln -sf ${transient_file} ${input_file}
   fi

   modeldatetime=()
   refdatetime=()
   refyear_prev=$(( refyear - 1 ))
   drefyear_prev=$(printf "%04d" ${refyear_prev})
   dmodelyear=$(printf "%04d" ${modelyear})
   if [[ "${transients}" == "sst_sic_sicn" ]] ; then
      refdatetime0=$(echo ${drefyear_prev}${monthdates[0]})
   else
      refdatetime0=$(echo ${drefyear}${monthdates[0]})
   fi
   modeldatetime0=$(printf "%04d%02d%02d00" ${dmodelyear} $job_start_month $job_start_day)
   refdatetime+=( ${refdatetime0} )
   modeldatetime+=( ${modeldatetime0} )
   if [ ${refmnt} == 0 ] ; then
      for mm in {1..12} ; do
         refdatetime+=( $(echo ${drefyear}${monthdates[$mm]}) )
         modeldatetime+=( $(echo ${dmodelyear}${monthdates[$mm]}) )
      done
      modelyear_next=$(( modelyear + 1 ))
      refyear_next=$(( refyear + 1 ))
      drefyear_next=$(printf "%04d" ${refyear_next})
      dmodelyear_next=$(printf "%04d" ${modelyear_next})
      refdatetime+=( $(echo ${drefyear_next}${monthdates[13]}) )
      modeldatetime+=( $(echo ${dmodelyear_next}${monthdates[13]}) )
   else
      refdatetime+=( $(echo ${drefyear}${monthdates[$refmnt]}) )
      modeldatetime+=( $(printf "%04d%02d%02d00" ${dmodelyear} $job_start_month $job_start_day) )
   fi

   for dt in ${!refdatetime[@]} ; do
      incmcdate=$(r.date ${refdatetime[$dt]})
      rm -f dir_transients
      for fld in $(echo ${transient_fields} | xargs -n 5 -d , | tr ' ' ','); do
         select_fld=$(echo $fld | sed "s|,|','|g")
         echo " desire(-1,['$(echo $fld | sed "s|,|','|g")'],-1,${incmcdate},-1,-1,-1)" >>dir_transients
      done

      if [ ${refyear_is_modelyear} == 0 ] ; then
         oucmcdate=$(r.date ${modeldatetime[$dt]})
         cat << EOF >> ./dir_transients
 zap(-1,-1,-1,${oucmcdate},-1,-1,-1)
 stdcopi(-1)
 end
EOF
      fi

      editfst -s ${input_file} -d canam_gem_forcings.fst -i ./dir_transients

   done

   # Prepare initial emissions forcing fields
   if [ "${transients}" == "sst_sic_sicn" ] ; then
      continue
   fi

   if [ "${phys_from_rest}" == ".true." ] ; then
      # doing a PHYSICS cold start - need to add more fields to the input "analysis file"
      incmcdate=$(r.date ${refdatetime0})
      oucmcdate=$(r.date ${modeldatetime0})
      rm -f dir_transients
      for fld in $(echo ${transient_fields} | xargs -n 5 -d , | tr ' ' ','); do
         select_fld=$(echo $fld | sed "s|,|','|g")
         echo " desire(-1,['$(echo $fld | sed "s|,|','|g")'],-1,${incmcdate},-1,-1,-1)" >>dir_transients
      done
      cat << EOF >> ./dir_transients
 zap(-1,-1,-1,${oucmcdate},-1,-1,-1)
 stdcopi(-1)
EOF
      editfst -s ${input_file} -d tmp_emis_anal -i ./dir_transients
   fi

done #transients_loop
rm -f ./dir_transients

#For RCM, simply add all the SST,SIC,SICN from the input file, assuming the right datetime stamps.
if [[ "${config}" == "RCM" ]] ; then
    editfst -s input_amipbc_tmp.fst -d canam_gem_forcings.fst -i << EOF
 desire(-1,['SST','SIC','SICN'])
 end
EOF
fi

editfst -s input_transient_tmp.fst -d canam_gem_forcings.fst -i << EOF
 desire(-1,['^^','>>','^>'])
 end
EOF

# Finally merge the file containing the transients forcings with the AMIP forcing data
if [[ "$cpl_bc_to_gem" = .false. ]] ; then
   editfst -s input_amipbc_tmp.fst -d canam_gem_forcings.fst -i << EOF
 desire(-1,['^^','>>','^>'])
 end
EOF
fi

if [ -e tmp_emis_anal ] ; then
   # only triggered for physics cold starts
   editfst -s input_transient_tmp.fst -d analysis.fst -i << EOF
 desire(-1,['^^','>>','^>'])
 end
EOF

   editfst -s $gemdyn_init_file -d analysis.fst -i << EOF2
 desire(-1,['!!'])
 end
EOF2
fi

# Store the resulting file in the input directory
rm -f $phys_forcing_dir/canam_gem_forcings.fst
mv canam_gem_forcings.fst $phys_forcing_dir/canam_gem_forcings.fst
