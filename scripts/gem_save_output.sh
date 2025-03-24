#!/bin/bash
# TODO:
#   - think on how this _could_ work for runs that cross year boundaries
is_defined $gem_output_dir  || { >&2 echo "gem_output_dir must be defined!"; exit 1; }
is_defined $gem_config_dir  || { >&2 echo "gem_config_dir must be defined!"; exit 1; }
is_defined $model           || { >&2 echo "model must be defined!"; exit 1; }
is_defined $model_rs        || { >&2 echo "model_rs must be defined!"; exit 1; }

# Tracers info file
#   Note: this file is constant throughout the simulation so we only need one
tracers_info_file=$(find ${gem_output_dir}/cfg_0000 -name "TRACERS_INFO" | head -n 1)
mv $tracers_info_file .
save TRACERS_INFO ${model_rs}tracers_info
release TRACERS_INFO

#Save a copy of the output setting file, for use in post-processing script(s)
cp ${gem_config_dir}/output_settings ./
save output_settings ${model_rs}canamg_outcfg
release output_settings

# Raw Gem Output
mkdir GEM_OUTPUT
mv ${gem_output_dir}/cfg_0000/laststep_* GEM_OUTPUT
save GEM_OUTPUT ${model}tiled_gem
release GEM_OUTPUT

