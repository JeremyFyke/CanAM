#!/bin/bash
set -x
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Prep GEM landcover input fields
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Check necessary arguments/environment
#---------------------------------------
[[ -z "$job_start_year" ]]      && { >&2 echo "job_start_year must be defined!"; exit 1; }
[[ -z "$job_start_month" ]]     && { >&2 echo "job_start_month must be defined!"; exit 1; }
[[ -z "$job_start_day" ]]       && { >&2 echo "job_start_day must be defined!"; exit 1; }
[[ -z "$lndcvrmod" ]]           && { >&2 echo "lndcvrmod must be defined!"; exit 1; }
[[ -z "$phys_forcing_dir" ]]    && { >&2 echo "phys_forcing_dir must be defined!"; exit 1; }
[[ -z "$Ncycle_on" ]]           && { >&2 echo "Ncycle_on must be defined!"; exit 1; }
command -v r.date >/dev/null 2>&1  || { >&2 echo "r.date must be on your PATH!"; exit 1; }
command -v editfst >/dev/null 2>&1 || { >&2 echo "editfst must be on your PATH!"; exit 1; }

rm -f lndcvr_file.fst dir_frac dir_frac2

# determine if this is a repeated annual cycle run 
#   (if not we expect and landcover file for next year too)
repeated_cycle=1
if [ $((10#$lndcvrmod)) == 12345 ] ; then
    repeated_cycle=0
fi

date_string=$(printf "%04d%02d%02d000000" $((10#$inner_loop_start_YYYY)) $((10#$inner_loop_start_MM)) $((10#$inner_loop_start_DD)))
oucmcdate=$(r.date ${date_string})
if [[ $run_start_year == $inner_loop_start_YYYY ]]; then
    cat << EOF > ./dir_frac
 desire(-1,"FRAC",-1,-1,-1,-1,-1)
 zap(-1,"FCNP",-1,${oucmcdate},-1,-1,-1)
 stdcopi(-1)
EOF

    editfst -s landcover_inputs -d lndcvr_file.fst -m errors -i ./dir_frac
    editfst -s landcover_inputs -d lndcvr_file.fst -m errors -i  << EOF
 desire(-1,['^^','>>','^>'])
 end
EOF
fi

# for non-repeated cycles, generate directive to get data from the next year
if (( repeated_cycle == 0 )); then
  cat << EOF2 > ./dir_frac2
 desire(-1,"FRAC",-1,-1,-1,-1,-1)
 zap(-1,-1,-1,${oucmcdate},-1,-1,-1)
 stdcopi(-1)
EOF2

  editfst -s landcover_inputs_next_year -d lndcvr_file.fst -m errors -i ./dir_frac2
  editfst -s landcover_inputs_next_year -d lndcvr_file.fst -m errors -i  << EOF
 desire(-1,['^^','>>','^>'])
 end
EOF
fi

# Population density forcing
editfst -s population_density_inputs -d lndcvr_file.fst -m errors -i 0

if [[ "$Ncycle_on" == ".true." ]]; then
    # Nitrogen deposition forcing
    editfst -s n_deposition_inputs -d lndcvr_file.fst -m errors -i 0

    # Nitrogen fertilizer forcing
    editfst -s n_fertilizer_inputs -d lndcvr_file.fst -m errors -i 0
fi

#--------------------
rm -f ${phys_forcing_dir}/lndcvr_file.fst
mv lndcvr_file.fst ${phys_forcing_dir}/lndcvr_file.fst
