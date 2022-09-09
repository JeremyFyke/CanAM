DOMAIN=`hostname -d`

if [[ -z "${DOMAIN}" || ${DOMAIN} = "science.gc.ca" ]]; then
   echo "(INFO) SCIENCE network detected" 
   if  [[ -z ${ORDENV_SETUP} ]]; then
      export ORDENV_SITE_PROFILE=20220330
      export ORDENV_COMM_PROFILE=eccc/20220331
      export ORDENV_GROUP_PROFILE=eccc/cmc/1.9.7
      . /fs/ssm/main/env/ordenv-boot-20201118.sh

      export EC_ATOMIC_PROFILE_VERSION=1.17.0
 
      #----- Speed up shell commands on RHEL
      [ "$ORDENV_DIST" = "rhel" ] && export LD_PRELOAD=/lib64/libc.so.6:$LD_PRELOAD
   fi

   #----- CI Test data directory
   export ECCI_DATA_DIR=/home/sici000/ci_data
else 
   echo "(INFO) CMC network detected"
   if  [[ -z ${ORDENV_SETUP} ]]; then
      export ORDENV_SITE_PROFILE=20220214
      export ORDENV_COMM_PROFILE=eccc/20220217
      export ORDENV_GROUP_PROFILE=/ssm/net/rpn/ordenv/cmc/1.6.0.sh
      . /fs/ssm/main/env/ordenv-boot-20201118.sh

      export EC_ATOMIC_PROFILE_VERSION=1.11.0
   fi

   #----- CI Test data directory
   export ECCI_DATA_DIR=/users/dor/armn/sci/ci_data
fi

export ECCI_ENV=$(basename $(readlink -f $(dirname "${BASH_SOURCE[0]}")))
. ssmuse-sh -d main/opt/cmake/cmake-3.21.1
