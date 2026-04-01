#!/bin/bash
set -x
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Prep GEM landcover input fields
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Check necessary arguments/environment
#---------------------------------------
[[ -z "$CANAM_GEM_LNDCVR_DIR" ]] && { >&2 echo "CANAM_GEM_LNDCVR_DIR must be defined!"; exit 1; }
[[ -z "$CANAM_GEM_POPD_DIR" ]]   && { >&2 echo "CANAM_GEM_POPD_DIR must be defined!"; exit 1; }
[[ -z "$job_start_year" ]]       && { >&2 echo "job_start_year must be defined!"; exit 1; }
[[ -z "$job_start_month" ]]      && { >&2 echo "job_start_month must be defined!"; exit 1; }
[[ -z "$job_start_day" ]]        && { >&2 echo "job_start_day must be defined!"; exit 1; }
[[ -z "$lndcvrmod" ]]            && { >&2 echo "lndcvrmod must be defined!"; exit 1; }
[[ -z "$transientPOPD" ]]        && { >&2 echo "transientPOPD must be defined!"; exit 1; }
[[ -z "$phys_forcing_dir" ]]     && { >&2 echo "phys_forcing_dir must be defined!"; exit 1; }
command -v r.date >/dev/null 2>&1  || { >&2 echo "r.date must be on your PATH!"; exit 1; }
command -v editfst >/dev/null 2>&1 || { >&2 echo "editfst must be on your PATH!"; exit 1; }

# Get the land cover file
#-------------------------
modelyear=$job_start_year

# First, if not repeated annual cycle run
if [ $((10#$lndcvrmod)) == 12345 ] ; then
  lndcvr_ref_year=${modelyear}
  if [ ${modelyear} -lt 1850 ] ; then
     lndcvr_ref_year=1850
  fi
  next_year=$(( lndcvr_ref_year + 1 ))
  if [ ${modelyear} -gt 2100 ] ; then
     lndcvr_ref_year=2100
     next_year=${lndcvr_ref_year}
  fi
else  #if repeated anual cycle
  lndcvr_ref_year=$(echo $((10#$lndcvrmod)) | cut -c1-4)
fi

sameyear=0
if [ ${modelyear} == ${lndcvr_ref_year} ] ; then
  sameyear=1
fi
  
rm -f lndcvr_tmp.fst lndcvr_file.fst dir_frac dir_frac2

lndcvr_infile=$(echo ${CANAM_GEM_LNDCVR_DIR}/*_${lndcvr_ref_year}.fst | xargs -n 1 basename)
ln -sf ${CANAM_GEM_LNDCVR_DIR}/${lndcvr_infile} lndcvr_tmp.fst
if [ -n "${next_year}" ] ; then
   lndcvr_infile2=$(echo ${CANAM_GEM_LNDCVR_DIR}/*_${next_year}.fst | xargs -n 1 basename)
   ln -sf ${CANAM_GEM_LNDCVR_DIR}/${lndcvr_infile2} lndcvr_tmp2.fst
fi

if [ ${run_start_year} == ${modelyear} ] ; then
   date_string=$(printf "%04d%02d%02d000000" ${modelyear} $job_start_month $job_start_day)
   oucmcdate=$(r.date ${date_string})
   cat << EOF > ./dir_frac
   desire(-1,"FRAC",-1,-1,-1,-1,-1)
   zap(-1,"FCNP",-1,${oucmcdate},-1,-1,-1)
   stdcopi(-1)
EOF

   editfst -s lndcvr_tmp.fst -d lndcvr_file.fst -m errors -i ./dir_frac
   editfst -s lndcvr_tmp.fst -d lndcvr_file.fst -m errors -i  << EOF
  desire(-1,['^^','>>','^>'])
  end
EOF
fi

# Extract next year data for the rest of the year 
if [ $((10#$lndcvrmod)) == 12345 ] ; then
  cat << EOF2 > ./dir_frac2
 desire(-1,"FRAC",-1,-1,-1,-1,-1)
 zap(-1,-1,-1,${oucmcdate},-1,-1,-1)
 stdcopi(-1)
EOF2

  editfst -s lndcvr_tmp2.fst -d lndcvr_file.fst -m errors -i ./dir_frac2
  editfst -s lndcvr_tmp2.fst -d lndcvr_file.fst -m errors -i  << EOF
 desire(-1,['^^','>>','^>'])
 end
EOF
fi

# Population density forcing
if [[ "${transientPOPD}" == ".false." ]] ; then
   [[ -z "$fixedYearPOPD" ]] && { >&2 echo "fixedYearPOPD must be defined!"; exit 1 ;}
   popd_ref_year=$fixedYearPOPD
else
   popd_ref_year=${modelyear}
fi
pop_infile=$(echo ${CANAM_GEM_POPD_DIR}/*_${popd_ref_year}.fst | xargs -n 1 basename)
editfst -s ${CANAM_GEM_POPD_DIR}/${pop_infile} -d lndcvr_file.fst -m errors -i 0

if [[ "${Ncycle_on}" == ".true." ]] ; then
  # Repeat similar POPD treatment for Nitrogen cycle deposition and fertilizar forcing fields
  if [[ "${transientDEP}" == ".false." ]] ; then
     [[ -z "$fixedYearDEP" ]] && { >&2 echo "fixedYearDEP must be defined!"; exit 1 ;}
     ndep_ref_year=$fixedYearDEP
  else
     ndep_ref_year=${modelyear}
  fi
  ndep_infile=$(echo ${CANAM_GEM_NDEP_DIR}/*_${ndep_ref_year}.fst | xargs -n 1 basename)
  editfst -s ${CANAM_GEM_NDEP_DIR}/${ndep_infile} -d lndcvr_file.fst -m errors -i 0

  if [[ "${transientFER}" == ".false." ]] ; then
     [[ -z "$fixedYearFER" ]] && { >&2 echo "fixedYearER must be defined!"; exit 1 ;}
     nfer_ref_year=$fixedYearFER
  else
     nfer_ref_year=${modelyear}
  fi
  nfer_infile=$(echo ${CANAM_GEM_NFER_DIR}/*_${nfer_ref_year}.fst | xargs -n 1 basename)
  editfst -s ${CANAM_GEM_NFER_DIR}/${nfer_infile} -d lndcvr_file.fst -m errors -i 0
fi

#--------------------
rm -f ${phys_forcing_dir}/lndcvr_file.fst
mv lndcvr_file.fst ${phys_forcing_dir}/lndcvr_file.fst
