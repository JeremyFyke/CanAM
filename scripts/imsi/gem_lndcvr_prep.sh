#!/bin/bash
set -x
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Prep GEM landcover input fields
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Check necessary arguments/environment
#---------------------------------------
[[ -z "$job_start_year" ]]       && { >&2 echo "job_start_year must be defined!"; exit 1; }
[[ -z "$job_start_month" ]]      && { >&2 echo "job_start_month must be defined!"; exit 1; }
[[ -z "$job_start_day" ]]        && { >&2 echo "job_start_day must be defined!"; exit 1; }
[[ -z "$lndcvrmod" ]]            && { >&2 echo "lndcvrmod must be defined!"; exit 1; }
[[ -z "$phys_forcing_dir" ]]     && { >&2 echo "phys_forcing_dir must be defined!"; exit 1; }
command -v r.date >/dev/null 2>&1  || { >&2 echo "r.date must be on your PATH!"; exit 1; }
command -v editfst >/dev/null 2>&1 || { >&2 echo "editfst must be on your PATH!"; exit 1; }

# Get the land cover file
#-------------------------

# First, if not repeated annual cycle run
if [ $((10#$lndcvrmod)) == 12345 ] ; then
  date_string=$(printf "%04d%02d%02d" $job_start_year $job_start_month $job_start_day)
  thismm=$job_start_month
  prevmm=$(echo $(r.date ${date_string} -4W) | cut -c5-6)
else  #if repeated anual cycle
  thismm=7
  prevmm=7
fi

  
monthdates=(121600000000 011600000000 021412000000 031600000000 041512000000 051600000000 061512000000 071600000000 081600000000 091512000000 101600000000 111512000000 121600000000 011600000000)

rm -f lndcvr_file dir_frac

if [ ${run_start_year} == ${job_start_year} ] ; then
  if [ ${prevmm} == 12 ] ; then
    prev_year=$(( job_start_year - 1 ))
    timestamp0=${prev_year}${monthdates[0]}
  else
    prevmm=$((10#$prevmm))
    timestamp0=${job_start_year}${monthdates[$prevmm]}  
  fi
  date_string=$(printf "%04d%02d%02d000000" ${job_start_year} $job_start_month $job_start_day)
  incmcdate=$(r.date ${timestamp0})
  oucmcdate=$(r.date ${date_string})
       cat << EOF > ./dir_frac
   desire(-1,-1,-1,${incmcdate},-1,-1,-1)
   zap(-1,"FCNP",-1,${oucmcdate},-1,-1,-1)
   stdcopi(-1)
EOF
fi

# Extract mid-month data for the rest of the year 
if [ $((10#$lndcvrmod)) == 12345 ] ; then
     cat << EOF2 >> ./dir_frac
 desire(-1,"FRAC",-1,-1,-1,-1,-1)
 stdcopi(-1)
EOF2
fi

rm -f lndcvr_file.fst
if [ -e ./dir_frac ]; then
  editfst -s landcover_inputs -d lndcvr_file.fst -i ./dir_frac
  editfst -s landcover_inputs -d lndcvr_file.fst -i  << EOF
 desire(-1,['^^','>>','^>'])
 end
EOF

#--------------------
rm -f ${phys_forcing_dir}/lndcvr_file.fst
mv lndcvr_file.fst ${phys_forcing_dir}/lndcvr_file.fst
fi
