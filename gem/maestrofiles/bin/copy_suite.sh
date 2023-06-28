#!/bin/bash
origin=$1
dest=$2
[[ -z "${CANESM_SOURCE_DIR}" ]] && { echo "CANESM_SOURCE_DIR must bet set. Source env_setup_file"; exit 1; }

# copy main suite files
cd $origin
here=$PWD
rsync -az --exclude=listings --exclude=hub --exclude=sequencing --exclude=logs ${here}/ ${dest}

# set up extra suite reqs
cd ${dest}
mkdir -p logs sequencing listings hub
export SEQ_EXP_HOME=${PWD}
makelinks -d $HOME/.suites/.default_links

# store necessary vars in experiment.cfg file
echo "CANESM_SRC_ROOT=${CANESM_SOURCE_DIR}" >> experiment.cfg
cat ${WRK_DIR}/gem_build_env >> experiment.cfg
