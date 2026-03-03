#!/bin/bash
set -x
#~~~~~~~~~~~~~~~~~~~~~~~
# Prep GEM climatological forcing fields
#~~~~~~~~~~~~~~~~~~~~~~~

# Check necessary arguments/environment
#---------------------------------------
[[ -z "$CANAM_GEM_OXIDANTS_FILE" ]] && { >&2 echo "CANAM_GEM_OXIDANTS_FILE must be defined!"; exit 1; }
[[ -z "$CANAM_GEM_IPEMI_FILE" ]]    && { >&2 echo "CANAM_GEM_IPEMI_FILE must be defined!"; exit 1; }
command -v r.date >/dev/null 2>&1   || { >&2 echo "r.date must be on your PATH!"; exit 1; }
command -v editfst >/dev/null 2>&1  || { >&2 echo "editfst must be on your PATH!"; exit 1; }

oxi_clim_fields='TROL,H2OL,HNOL,NH3L,NH4L,NO3L,O3L,OHL'
ipemi_clim_fields='DMSL,EDML,OSTL,UZ0L,PDSL,FWAL,FAIR'

rm -f canam_gem_clim_forcings.fst
for clims in oxi_clim ipemi_clim ; do
   input_en_dir=${CANAM_GEM_AEROSOLS_DIR}
   if [ "${clims}" == "oxi_clim" ] ; then
      clim_fields=${oxi_clim_fields}
      input_file=$CANAM_GEM_OXIDANTS_FILE
   elif [ "${clims}" == "ipemi_clim" ] ; then
      clim_fields=${ipemi_clim_fields}
      input_file=$CANAM_GEM_IPEMI_FILE
   fi

   clim_fields=$(echo ${clim_fields} | sed "s|[[:space:]]||g")

   thisyear=${start_year}
   cmcdate0=$(r.date ${thisyear}0101)
   mn=${start_month}
   for mm in $(seq 1 ${total_months}) ; do
      #NOTE: The following is (at the moment) based on the assumption that the model run starts
      #      at day 1 of the month
      # Read the mid-month value of the start_month at the begining of the run
      if (( mm == 1 )); then
         modeldatetime=$(printf "%04d%02d%02d00" ${start_year} $job_start_month $job_start_day)
      else
        if (( mn > 12 )); then
           thisyear=$(( thisyear + 1 ))
           cmcdate0=$(r.date ${thisyear}0101)
           mn=1
        fi
        modeldatetime=$(r.date =${cmcdate0} +${mid_month_days[$mn]}D)
      fi

      rm -f dir_climatos
      for fld in $(echo ${clim_fields} | xargs -n 8 -d , | tr ' ' ','); do
         select_fld=$(echo $fld | sed "s|,|','|g")
         echo " desire(-1,['$(echo $fld | sed "s|,|','|g")'],-1,-1,-1,$mn)" >>dir_climatos
      done

      cmcdate=$(r.date ${modeldatetime})
      cat << EOF >> ./dir_climatos
 zap(-1,-1,-1,${cmcdate},-1,-1,-1)
 stdcopi(-1)
 end
EOF
      editfst -s ${input_file} -d canam_gem_clim_forcings.fst -m errors -i ./dir_climatos
      mn=$(( mn + 1 ))
   done

   editfst -s ${input_file} -d canam_gem_clim_forcings.fst -m errors -i << EOF
 desire(-1,['^^','>>','^>'])
 end
EOF

done
rm -f ./dir_climatos

# Store the resulting file in the input directory
rm -f $phys_forcing_dir/canam_gem_clim_forcings.fst
mv canam_gem_clim_forcings.fst $phys_forcing_dir/canam_gem_clim_forcings.fst
