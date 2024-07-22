#!/bin/bash

set -x

# First, if not repeated annual cycle run
if [ $((10#$lndcvrmod)) == 12345 ] ; then
  lndcvr_ref_year=${modelyear}
  if [ ${modelyear} -gt 2014 ] ; then
     lndcvr_ref_year=2014
  fi
  if [ ${modelyear} -lt 1850 ] ; then
     lndcvr_ref_year=1850
  fi
  thismm=$(echo ${SEQ_SHORT_DATE} | cut -c5-6)
  prevmm=$(echo $(${TASK_BIN}/r.date ${SEQ_SHORT_DATE} -4W) | cut -c5-6)
else  #if repeated anual cycle
  lndcvr_ref_year=$(echo $((10#$lndcvrmod)) | cut -c1-4)
  thismm=7
  prevmm=7
fi

sameyear=0
if [ ${modelyear} == ${lndcvr_ref_year} ] ; then
  sameyear=1
fi
  
monthdates=(121600000000 011600000000 021412000000 031600000000 041512000000 051600000000 061512000000 071600000000 081600000000 091512000000 101600000000 111512000000 121600000000 011600000000)

rm -f lndcvr_tmp.fst lndcvr_file dir_frac

lndcvr_infile=$(echo ${CANAM_GEM_lndcvr_dir}/*_${lndcvr_ref_year}.fst | xargs -n 1 basename)
ln -sf ${CANAM_GEM_lndcvr_dir}/${lndcvr_infile} lndcvr_tmp.fst

if [ ${run_start_year} == ${modelyear} ] ; then
  if [ ${prevmm} == 12 ] ; then
    prev_year=$(( lndcvr_ref_year - 1 ))
    timestamp0=${prev_year}${monthdates[0]}
  else
    prevmm=$((10#$prevmm))
    timestamp0=${lndcvr_ref_year}${monthdates[$prevmm]}  
  fi
  incmcdate=$(${TASK_BIN}/r.date ${timestamp0})
  oucmcdate=$(${TASK_BIN}/r.date ${modelyear}0101000000)
       cat << EOF > ./dir_frac
   desire(-1,-1,-1,${incmcdate},-1,-1,-1)
   zap(-1,"FCNP",-1,${oucmcdate},-1,-1,-1)
   stdcopi(-1)
EOF
fi

# Extract mid-month data for the rest of the year 
if [ $((10#$lndcvrmod)) == 12345 ] ; then
  if [ $sameyear == 1 ] ; then
     cat << EOF2 >> ./dir_frac
 desire(-1,"FRAC",-1,-1,-1,-1,-1)
 stdcopi(-1)
EOF2
  else
    for mm in {1..12} ; do
       incmcdate=$(${TASK_BIN}/r.date ${lndcvr_ref_year}${monthdates[$mm]})
       oucmcdate=$(${TASK_BIN}/r.date ${modelyear}${monthdates[$mm]})
       cat << EOF2 >> ./dir_frac
 desire(-1,-1,-1,${incmcdate},-1,-1,-1)
 zap(-1,-1,-1,${oucmcdate},-1,-1,-1)
 stdcopi(-1)
EOF2
    done
    # Add data for the first month in the following year
    next_year=$(( lndcvr_ref_year + 1 ))
    incmcdate=$(${TASK_BIN}/r.date ${next_year}${monthdates[13]})
    next_year=$(( modelyear + 1 ))
    oucmcdate=$(${TASK_BIN}/r.date ${next_year}${monthdates[13]})
    cat << EOF3 >> ./dir_frac
 desire(-1,-1,-1,${incmcdate},-1,-1,-1)
 zap(-1,-1,-1,${oucmcdate},-1,-1,-1)
 stdcopi(-1)
 end
EOF3
  fi
fi

if [ -e ./dir_frac ]; then
  ${TASK_BIN}/editfst -s lndcvr_tmp.fst -d lndcvr_file.fst -i ./dir_frac
  ${TASK_BIN}/editfst -s lndcvr_tmp.fst -d lndcvr_file.fst -i  << EOF
 desire(-1,['^^','>>','^>'])
 end
EOF
fi
