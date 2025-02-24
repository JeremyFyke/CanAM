#!/bin/bash
set -x
#~~~~~~~~~~~~~~~~~~~~~~~
# Prep GEM climatological forcing fields
#~~~~~~~~~~~~~~~~~~~~~~~

# Check necessary arguments/environment
#---------------------------------------
[[ -z "$CANAM_GEM_OXIDANTS_FILE" ]] && { >&2 echo "CANAM_GEM_OXIDANTS_FILE must be defined!"; exit 1; }
[[ -z "$CANAM_GEM_IPEMI_FILE" ]]    && { >&2 echo "CANAM_GEM_IPEMI_FILE must be defined!"; exit 1; }
[[ -z "$job_start_year" ]]          && { >&2 echo "job_start_year must be defined!"; exit 1; }
command -v r.date >/dev/null 2>&1   || { >&2 echo "r.date must be on your PATH!"; exit 1; }
command -v editfst >/dev/null 2>&1  || { >&2 echo "editfst must be on your PATH!"; exit 1; }

modelyear=$job_start_year
monthdates=(121600000000 011600000000 021412000000 031600000000 041512000000 051600000000 061512000000 071600000000 081600000000 091512000000 101600000000 111512000000 121600000000 011600000000)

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

   modeldatetime=()
   dmodelyear=$(printf "%04d" ${modelyear})
   modeldatetime0=$(printf "%04d%02d%02d00" ${dmodelyear} $job_start_month $job_start_day)
   modeldatetime+=( ${modeldatetime0} )

   for mm in {1..12} ; do
      modeldatetime+=( $(echo ${dmodelyear}${monthdates[$mm]}) )
   done
   modelyear_next=$(( modelyear + 1 ))
   dmodelyear_next=$(printf "%04d" ${modelyear_next})
   modeldatetime+=( $(echo ${dmodelyear_next}${monthdates[13]}) )

   for dt in ${!modeldatetime[@]} ; do
      incmcdate=$(r.date ${modeldatetime[$dt]})
      mm=$dt
      if [ $dt == 0 ] ; then
         mm=12
      elif [ $dt == 13 ] ; then
         mm=1
      fi
      rm -f dir_climatos
      for fld in $(echo ${clim_fields} | xargs -n 8 -d , | tr ' ' ','); do
         select_fld=$(echo $fld | sed "s|,|','|g")
         echo " desire(-1,['$(echo $fld | sed "s|,|','|g")'],-1,-1,-1,$mm)" >>dir_climatos
      done

      oucmcdate=$(r.date ${modeldatetime[$dt]})
      cat << EOF >> ./dir_climatos
 zap(-1,-1,-1,${oucmcdate},-1,-1,-1)
 stdcopi(-1)
 end
EOF
      editfst -s ${input_file} -d canam_gem_clim_forcings.fst -i ./dir_climatos

   done

   editfst -s ${input_file} -d canam_gem_clim_forcings.fst -i << EOF
 desire(-1,['^^','>>','^>'])
 end
EOF

done #climato_loop
rm -f ./dir_climatos

# Store the resulting file in the input directory
rm -f $phys_forcing_dir/canam_gem_clim_forcings.fst
mv canam_gem_clim_forcings.fst $phys_forcing_dir/canam_gem_clim_forcings.fst
