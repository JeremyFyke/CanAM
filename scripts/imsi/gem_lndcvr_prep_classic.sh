#!/bin/bash
set -x
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Prep GEM landcover input fields
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Check necessary arguments/environment
#---------------------------------------
[[ -z "$phys_forcing_dir" ]]    && { >&2 echo "phys_forcing_dir must be defined!"; exit 1; }
[[ -z "$Ncycle_on" ]]           && { >&2 echo "Ncycle_on must be defined!"; exit 1; }
command -v r.date >/dev/null 2>&1  || { >&2 echo "r.date must be on your PATH!"; exit 1; }
command -v editfst >/dev/null 2>&1 || { >&2 echo "editfst must be on your PATH!"; exit 1; }

rm -f lndcvr_file.fst

# Land-cover input
editfst -s landcover_inputs -d lndcvr_file.fst -m errors -i 0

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
