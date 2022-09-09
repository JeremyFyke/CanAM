DOMAIN=`hostname -d`

if [[ -z "${DOMAIN}" || ${DOMAIN} = "science.gc.ca" ]]; then
   echo "(INFO) SCIENCE network detected" 
   export ORDENV_SITE_PROFILE=20210129
   export ORDENV_COMM_PROFILE=eccc/20210604
   export ORDENV_GROUP_PROFILE=eccc/cmc/1.9.6
   . /fs/ssm/main/env/ordenv-boot-20201118.sh

   export EC_ATOMIC_PROFILE_VERSION=1.14.0

   #----- CI Test data directory
   export ECCI_DATA_DIR=/home/sici000/ci_data
else 
   echo "(INFO) CMC network detected"
   export ORDENV_SITE_PROFILE=20210129
   export ORDENV_COMM_PROFILE=eccc/20210604
   export ORDENV_GROUP_PROFILE=/ssm/net/rpn/ordenv/cmc/1.5.0.sh
   . /fs/ssm/main/env/ordenv-boot-20201118.sh

   export EC_ATOMIC_PROFILE_VERSION=1.10.0

   #----- CI Test data directory
   export ECCI_DATA_DIR=/users/dor/armn/sci/ci_data
fi

export ECCI_ENV=$(basename $(readlink -f $(dirname "${BASH_SOURCE[0]}")))
. ssmuse-sh -d main/opt/cmake/cmake-3.16.4
