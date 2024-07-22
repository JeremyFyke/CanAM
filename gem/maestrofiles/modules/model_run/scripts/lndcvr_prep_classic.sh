#!/bin/bash

set -x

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
  
rm -f lndcvr_tmp.fst lndcvr_file dir_frac dir_frac2

lndcvr_infile=$(echo ${CANAM_GEM_lndcvr_dir}/*_${lndcvr_ref_year}.fst | xargs -n 1 basename)
ln -sf ${CANAM_GEM_lndcvr_dir}/${lndcvr_infile} lndcvr_tmp.fst
if [ -n "${next_year}" ] ; then
   lndcvr_infile2=$(echo ${CANAM_GEM_lndcvr_dir}/*_${next_year}.fst | xargs -n 1 basename)
   ln -sf ${CANAM_GEM_lndcvr_dir}/${lndcvr_infile2} lndcvr_tmp2.fst
fi

oucmcdate=$(${TASK_BIN}/r.date ${modelyear}0101000000)
cat << EOF > ./dir_frac
   desire(-1,"FRAC",-1,-1,-1,-1,-1)
   zap(-1,"FCNP",-1,${oucmcdate},-1,-1,-1)
   stdcopi(-1)
EOF

# Extract next year data for the rest of the year 
if [ $((10#$lndcvrmod)) == 12345 ] ; then
  cat << EOF2 >> ./dir_frac2
 desire(-1,"FRAC",-1,-1,-1,-1,-1)
 zap(-1,-1,-1,${oucmcdate},-1,-1,-1)
 stdcopi(-1)
EOF2
fi

if [ -e ./dir_frac ]; then
  ${TASK_BIN}/editfst -s lndcvr_tmp.fst -d lndcvr_file.fst -i ./dir_frac
  ${TASK_BIN}/editfst -s lndcvr_tmp.fst -d lndcvr_file.fst -i  << EOF
 desire(-1,['^^','>>','^>'])
 end
EOF
fi
if [ -e ./dir_frac2 ]; then
  ${TASK_BIN}/editfst -s lndcvr_tmp2.fst -d lndcvr_file.fst -i ./dir_frac2
  ${TASK_BIN}/editfst -s lndcvr_tmp2.fst -d lndcvr_file.fst -i  << EOF
 desire(-1,['^^','>>','^>'])
 end
EOF
fi

popd_ref_year=${modelyear}
pop_infile=$(echo ${CANAM_GEM_popd_dir}/*_${popd_ref_year}.fst | xargs -n 1 basename)
${TASK_BIN}/editfst -s ${CANAM_GEM_popd_dir}/${pop_infile} -d lndcvr_file.fst -i 0
