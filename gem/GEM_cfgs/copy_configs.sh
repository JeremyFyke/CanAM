#!/bin/bash

dircfg=$(pwd)

### make sure machine names are correctly defined
FRONTEND=${TRUE_HOST}
[[ $TRUE_HOST == banting ]] && FRONTEND=eccc-ppp3
[[ $TRUE_HOST == daley   ]] && FRONTEND=eccc-ppp4
BACKEND=${TRUE_HOST}
[[ $TRUE_HOST == *ppp3 ]] && BACKEND=banting
[[ $TRUE_HOST == *ppp4 ]] && BACKEND=daley
sed -i -e "s/FRONTEND=.*/FRONTEND=$FRONTEND/" -e "s/BACKEND=.*/BACKEND=$BACKEND/" -e "s/SEQ_DEFAULT_MACHINE=.*/SEQ_DEFAULT_MACHINE=$FRONTEND/" $dircfg/resources.def

cp canesm.cfg          ${dircfg%/GEM_cfgs*}/maestrofiles/config
cp CanAM_GEM.cfg       ${dircfg%/GEM_cfgs*}/maestrofiles/config/canesm/runcycle
cp CanDIAG.cfg         ${dircfg%/GEM_cfgs*}/maestrofiles/config/canesm/runcycle
cp outcfg.out          ${dircfg%/GEM_cfgs*}/maestrofiles/config/canesm/runcycle/CanAM_GEM
cp gem_settings.nml    ${dircfg%/GEM_cfgs*}/maestrofiles/config/canesm/runcycle/CanAM_GEM
cp physics_input_table ${dircfg%/GEM_cfgs*}/maestrofiles/config/canesm/runcycle/CanAM_GEM
cp resources.def       ${dircfg%/GEM_cfgs*}/maestrofiles/resources


