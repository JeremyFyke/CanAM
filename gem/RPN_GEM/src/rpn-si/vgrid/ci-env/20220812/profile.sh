DOMAIN=`hostname -d`

if [[ -z "${DOMAIN}" || ${DOMAIN} = "science.gc.ca" ]]; then
   echo "(INFO) SCIENCE network detected" 
   if  [[ -z ${ORDENV_SETUP} ]]; then
      export ORDENV_SITE_PROFILE=20220603
      export ORDENV_COMM_PROFILE=eccc/20220722
      export ORDENV_GROUP_PROFILE=eccc/cmc/1.10.0
      . /fs/ssm/main/env/ordenv-boot-20220607.sh

      export EC_ATOMIC_PROFILE_VERSION=1.25.0
 
      #----- Speed up shell commands on RHEL
      [ "$ORDENV_DIST" = "rhel" ] && export LD_PRELOAD=/lib64/libc.so.6 && export LD_LIBRARY_PATH=$SSMUSE_LD_PREPEND:$LD_LIBRARY_PATH
   fi

   #----- CI Test data directory
   export ECCI_DATA_DIR=/home/sici000/ci_data

   # Temporary definition until proposed changes to SSM are implemented
   export PATH=/home/sici000/ssm/ssmuse/static/bin/:/home/sici000/ssm/ssm11/bin/:$PATH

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

#----- Dependencies
export ECCI_PACK_libs=rpn/libs/20220216 
export ECCI_PACK_utils=rpn/utils/20220509
export ECCI_PACK_vgrid=rpn/vgrid/20220216

#----- Alias to load defined versions of packages (ex: rload libs vgrid)
function rload() {
   for p in "$@" ; do 
      var=ECCI_PACK_$p
      . r.load.dot ${!var}
   done
}
