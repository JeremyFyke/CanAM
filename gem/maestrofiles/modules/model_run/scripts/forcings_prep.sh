#!/bin/bash

set -x
bc_emis_fields='BAIP,BSHP,BSFP,BSTP,BFIP,BBIP'
bc_emis_fields_en='BAIR,BSHI,BSFC,BSTK,BFIR,BBIO'
oc_emis_fields='OAIP,OSHP,OSFP,OSTP,OFIP,OBIP'
oc_emis_fields_en='OAIR,OSHI,OSFC,OSTK,OFIR,OBIO'
su_emis_fields='SAIP,SSHL,SSFP,SSTP,SFIP,SBIP'
su_emis_fields_en='SAIR,SSHI,SSFC,SSTK,SFIR,SBIO'
oz_conc_fields='OZ'
oz_conc_fields_en='OZL'
vtau_fields_en='SWS1,SWS2,SWS3,SWS4,SWE1,SWE2,SWE3,SWE4,
                SWG1,SWG2,SWG3,SWG4,
                LWS1,LWS2,LWS3,LWS4,LWS5,LWS6,LWS7,LWS8,LWS9,
                LWE1,LWE2,LWE3,LWE4,LWE5,LWE6,LWE7,LWE8,LWE9,
                E055,E110,PRSP'
vtau_fields='SLS1,SLS2,SLS3,SLS4,SLE1,SLE2,SLE3,SLE4,
             SLG1,SLG2,SLG3,SLG4,
             LLS1,LLS2,LLS3,LLS4,LLS5,LLS6,LLS7,LLS8,LLS9,
             LLE1,LLE2,LLE3,LLE4,LLE5,LLE6,LLE7,LLE8,LLE9,
             EL55,EL11,PRES'
rm -f out_transients.fst

amip_bc=""
if [ "${CANESM_mode}" == "AMIP" ] ; then
  amip_bc="gt_sic_sicn"
  amip_bc_fields='GT,SIC,SICN'
fi

monthdates=(121600000000 011600000000 021412000000 031600000000 041512000000 051600000000 061512000000 071600000000 081600000000 091512000000 101600000000 111512000000 121600000000 011600000000)

for transients in su_emis bc_emis oc_emis oz_conc vtau ${amip_bc} ; do
   refmnt=0  # Initialize reference month to '0' for all transients' mode
   input_file=input_transient_tmp.fst
   input_en_dir=${CANAM_GEM_aerosols_dir}
   if [ "${transients}" == "bc_emis" ] ; then
      transients_mode=${em_aerosol_scn_mode}
      transient_fields=${bc_emis_fields}
      transient_fields_en=${bc_emis_fields_en}
   elif [ "${transients}" == "oc_emis" ] ; then
      transients_mode=${em_aerosol_scn_mode}
      transient_fields=${oc_emis_fields}
      transient_fields_en=${oc_emis_fields_en}
   elif [ "${transients}" == "su_emis" ] ; then
      transients_mode=${em_aerosol_scn_mode}
      transient_fields=${su_emis_fields}
      transient_fields_en=${su_emis_fields_en}
   elif [ "${transients}" == "oz_conc" ] ; then
      transients_mode=${conc_ozone_scn_mode}
      transient_fields=${oz_conc_fields}
      transient_fields_en=${oz_conc_fields_en}
      input_en_dir=${CANAM_GEM_ozone_dir}
   elif [ "${transients}" == "vtau" ] ; then
      transients_mode=${vtau_scn_mode}
      transient_fields=${vtau_fields}
      transient_fields_en=${vtau_fields_en}
      # If VTAU scenario mode is +ve YYYYMM, the set the reference month
      if [ ${vtau_scn_mode} -ge 100000 ] ; then
         refmnt=$(echo $((10#${vtau_scn_mode})) | cut -c5-6)
         refmnt=$((10#${refmnt}))
      fi
      input_en_dir=${CANAM_GEM_vtau_dir}
   elif [ "${transients}" == "gt_sic_sicn" ] ; then
      transients_mode=${amip_bc_mode}
      transient_fields=${amip_bc_fields}
      transient_fields_en=""
      input_file=input_amipbc_tmp.fst
      input_en_dir=${TASK_INPUT}/canam_gem_amip_input_dir
      monthdates=(120112000000 010112000000 020112000000 030112000000 040112000000 050112000000 060112000000 070112000000 080112000000 090112000000 100112000000 110112000000 120112000000 010112000000)
   fi
   
   transient_fields=$(echo ${transient_fields} | sed "s|[[:space:]]||g")
   transient_fields_en=$(echo ${transient_fields_en} | sed "s|[[:space:]]||g")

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
   if [ "${transients}" == "gt_sic_sicn" ] ; then
      amipdata_file=$(echo ${input_en_dir}/*${drefyear}* | xargs -n 1 basename)
      ln -sf ${input_en_dir}/${amipdata_file} ${input_file}

      # Exit the for loop if we're running the RCM, 'cos the AMIP BC are hourly instead of monthly
      if [ "${CANAM_GEM_mode}" == "RCM" ] ; then
         break
      fi
   else 
      transient_file=$(echo ${input_en_dir}/*_${drefyear}.fst | xargs -n 1 basename)
      ln -sf ${input_en_dir}/${transient_file} ${input_file}
   fi

#read -a datevs <<< $(${TASK_BIN}/r.fstliste -izfst input_transient_tmp.fst -nomvar "OZ" -unique -col 11)
#refdatetime=$(echo ${datevs[0]} | cut -c 5-)
   modeldatetime=()
   refdatetime=()

   refyear_prev=$(( refyear - 1 ))
   drefyear_prev=$(printf "%04d" ${refyear_prev})
   dmodelyear=$(printf "%04d" ${modelyear})
   refdatetime0=$(echo ${drefyear_prev}${monthdates[0]})
   modeldatetime0=$(echo ${dmodelyear}"010100")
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
      modeldatetime+=( $(echo ${dmodelyear}"010100") )
   fi

   for dt in ${!refdatetime[@]} ; do
      incmcdate=$(${TASK_BIN}/r.date ${refdatetime[$dt]})
      rm -f dir_transients
      for fld in $(echo ${transient_fields} | xargs -n 5 -d , | tr ' ' ','); do
         select_fld=$(echo $fld | sed "s|,|','|g")
         echo " desire(-1,['$(echo $fld | sed "s|,|','|g")'],-1,${incmcdate},-1,-1,-1)" >>dir_transients
      done

      if [ ${refyear_is_modelyear} == 0 ] ; then
         oucmcdate=$(${TASK_BIN}/r.date ${modeldatetime[$dt]})
         cat << EOF >> ./dir_transients
 zap(-1,-1,-1,${oucmcdate},-1,-1,-1)
 stdcopi(-1)
 end
EOF
      fi

      ${TASK_BIN}/editfst -s ${input_file} -d canam_gem_forcings.fst -i ./dir_transients

   done

   # Prepare initial emissions forcing fields
   if [ "${transients}" == "gt_sic_sicn" ] ; then
      continue
   fi
   
   if [ ${run_start_year} == ${modelyear} ] ; then 
      incmcdate=$(${TASK_BIN}/r.date ${refdatetime0})
      oucmcdate=$(${TASK_BIN}/r.date ${modeldatetime0})
      rm -f dir_transients tmp_emis_anal
      for fld in $(echo ${transient_fields} | xargs -n 5 -d , | tr ' ' ','); do
         select_fld=$(echo $fld | sed "s|,|','|g")
         echo " desire(-1,['$(echo $fld | sed "s|,|','|g")'],-1,${incmcdate},-1,-1,-1)" >>dir_transients
      done
      cat << EOF >> ./dir_transients
 zap(-1,-1,-1,${oucmcdate},-1,-1,-1)
 stdcopi(-1)
EOF
      ${TASK_BIN}/editfst -s ${input_file} -d tmp_emis_anal -i ./dir_transients
      IFS=', ' read -r -a infields <<< "${transient_fields}"
      IFS=', ' read -r -a infields_en <<< "${transient_fields_en}"
      rm -f dir_transients
      for ifl in ${!infields[@]} ; do
         fld=${infields[$ifl]}
         echo " desire(-1,['$fld'],-1,${oucmcdate},-1,-1,-1)" >>dir_transients
         echo " zap(-1,['${infields_en[$ifl]}'],-1,-1,-1,-1,-1)" >>dir_transients
         echo " stdcopi(-1)" >>dir_transients
      done

      ${TASK_BIN}/editfst -s tmp_emis_anal -d ${TASK_OUTPUT}/analysis.fst -i ./dir_transients
      #${TASK_BIN}/editfst -s tmp_emis_anal -d ${CANAM_GEM_phy_restart} -i ./dir_transients
   fi
   
done #transients_loop

#For RCM, simply add all the GT,SIC,SICN from the input file, assuming the right datetime stamps.
if [ "${CANAM_GEM_mode}" == "RCM" ] ; then
    ${TASK_BIN}/editfst -s input_amipbc_tmp.fst -d canam_gem_forcings.fst -i << EOF
 desire(-1,['GT','SIC','SICN'])
 end
EOF
fi

${TASK_BIN}/editfst -s input_transient_tmp.fst -d canam_gem_forcings.fst -i << EOF
 desire(-1,['^^','>>','^>'])
 end
EOF

rm -f ./dir_transients

# Finally merge the file containing the transients forcings with the AMIP forcing data
if [ "${CANESM_mode}" == "AMIP" ] ; then
   ${TASK_BIN}/editfst -s input_amipbc_tmp.fst -d canam_gem_forcings.fst -i << EOF
 desire(-1,['^^','>>','^>'])
 end
EOF
fi

if [ -e tmp_emis_anal ] ; then
   ${TASK_BIN}/editfst -s input_transient_tmp.fst -d ${TASK_OUTPUT}/analysis.fst -i << EOF
 desire(-1,['^^','>>','^>'])
 end
EOF
   ${TASK_BIN}/editfst -s ${TASK_INPUT}/canam_gem_analysis_file -d ${TASK_OUTPUT}/analysis.fst -i << EOF2
 desire(-1,['!!'])
 end
EOF2
fi
