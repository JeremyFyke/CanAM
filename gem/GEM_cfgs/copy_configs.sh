#!/bin/bash

if [ -n ${SEQ_EXP_HOME} ]  ; then
  expdir=${SEQ_EXP_HOME}
elif [ -n "${CANESM_RUNID}" ] ; then
  expdir=${HOME}/.suites/canesm/${CANESM_RUNID}
else
  echo "SEQ_EXP_HOME or CANESM_RUNID must bet set. Source env_setup_file if it exists"
  exit
fi

### make sure machine names are correctly defined
FRONTEND=${TRUE_HOST}
[[ $TRUE_HOST == underhill ]] && FRONTEND=ppp5
[[ $TRUE_HOST == robert   ]] && FRONTEND=ppp6
BACKEND=${TRUE_HOST}
[[ $TRUE_HOST == *ppp5 ]] && BACKEND=underhill
[[ $TRUE_HOST == *ppp6 ]] && BACKEND=robert

if [[ $FRONTEND == ppp* ]]; then
  sed -i -e "s/FRONTEND=.*/FRONTEND=$FRONTEND/" -e "s/BACKEND=.*/BACKEND=$BACKEND/" -e "s/SEQ_DEFAULT_MACHINE=.*/SEQ_DEFAULT_MACHINE=$FRONTEND/" $expdir/resources/resources.def
fi

cp canesm.cfg          ${expdir}/config
cp model_run.cfg       ${expdir}/config/canesm/runcycle
cp postproc.cfg        ${expdir}/config/canesm/runcycle
cp outcfg.out          ${expdir}/config/canesm/runcycle/model_run/gem
cp gem_settings.nml    ${expdir}/config/canesm/runcycle/model_run/gem
cp physics_input_table ${expdir}/config/canesm/runcycle/model_run/gem
cp resources.def       ${expdir}/resources
if [[ -e canam_settings ]]; then
  cp canam_settings    ${expdir}/config/canesm/runcycle/model_run/gem/canam_settings
fi

if [ -n ${WRK_DIR} ] ; then
   cat ${WRK_DIR}/gem_build_env >> ${expdir}/config/canesm.cfg
fi
