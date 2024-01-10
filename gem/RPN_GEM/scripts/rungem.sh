#!/bin/bash
printf "\n=====>  rungem.sh starts: $(date) ###########\n"

# Store command line arguments
arguments=$*
printf "$0 ${arguments}\n\n"

# Process command line arguments
. r.entry.dot
eval `cclargs_lite -D "" $0 \
  -npex      "1"     "1"     "[Block partitioning along-x     ]"\
  -npey      "1"     "1"     "[Block partitioning along-y     ]"\
  -nomp      "1"     "1"     "[Number of OMP threads          ]"\
  -nodespec  "NoNe"  "NoNe"  "[Node distribution specification]"\
  -dom_start "1"     "1"     "[Starting domain number         ]"\
  -dom_end   "1"     "1"     "[Ending domain number           ]"\
  -inorder   "0"     "5"     "[Ordered listing                ]"\
  -barrier   "0"     "0"     "[DO NOT run binary              ]"\
  -debug     "0"     "gdb"   "[Debug option: gdb, ddt         ]"\
  -_status   "ABORT" "ABORT" "[return status                  ]"\
  -_endstep  ""      ""      "[return last time step performed]"\
  ++ $arguments`

_status="ABORT"

ndomains=$((dom_end - dom_start + 1))
npe_total=$(( npex * npey * ndomains ))
unset cfglist
idom=${dom_start}
while [ ${idom} -le ${dom_end} ] ; do
   cfglist="${cfglist} cfg_$(printf "%4.4d" ${idom})"
   idom=$((idom+1))
done

export DOMAINS_this_instance=${cfglist}
#export OMP_STACKSIZE=4G
export OMP_NUM_THREADS=$nomp

printf "\n Running `readlink ${TASK_BIN}/ATM_MOD.Abs` on $npe_total ($npex x $npey) PEs:\n"
printf " OMP_STACKSIZE=$OMP_STACKSIZE\n"
printf " OMP_NUM_THREADS=$OMP_NUM_THREADS\n\n"
printf " ##### UM_TIMING: Um_model.sh STARTING AT: `date`\n"

if [ $barrier -gt 0 ] ; then

  printf "GEM_Mtask 1\n"
  r.barrier
  printf "GEM_Mtask 2\n"
  r.barrier
  printf "\n =====> Um_model.sh CONTINUING after last r.barrier\n\n"

else

  unset INORDER
#   if [ ${inorder} -gt 0 ] ; then INORDER="-inorder -tag"; fi
#   CMD="${TASK_BIN}/r.mpirun -pgm ${TASK_BIN}/ATM_MOD.Abs -npex $((npex*npey)) -npey $ndomains $INORDER -nodespec ${nodespec} -minstdout ${inorder} -nocleanup"
#   if [[ "x${debug}" != "x0" ]] ; then
#      [[ "x${debug}" == "xgdb" || "x${debug}" == "x1"  ]] && export debug=gdb || true
#      if [[ "x$(which ${debug} 2>/dev/null)" == "x" ]] ; then
#         printf "ERROR: cannot find requested debug tool '${debug}'\n"
#         if [[ "x${debug}" == "xddt" ]] ; then
#            printf "    Maybe you forgot to load forge? Try:\n    . ssmuse-sh -x main/opt/forge/20.0.3\n"
#         fi
#         exit 1
#      fi
#      CMD="${CMD} -debug ${debug}" ;
#   fi
  npe_ocn=160
  CMD="mpirun -outfile-pattern rank.%r.oe -errfile-pattern rank.%r.oe"
  CMD+=" -n ${npe_total} -env OMP_NUM_THREADS ${nomp} ${TASK_BIN}/ATM_MOD.Abs"
  if (( MOD_GEM_coupled == 1 )); then
     CMD+=" : -n 1 -env OMP_NUM_THREADS 1 ${TASK_BIN}/CPL_MOD.Abs"
     CMD+=" : -n ${npe_ocn} -env OMP_NUM_THREADS 1 ${TASK_BIN}/OCN_MOD.Abs"
  fi

  echo "Executing:"
  echo "  $CMD"
  #printf "\n EXECUTING: $CMD\n\n"
  $CMD

  RANK_OUTPUT_PRFX="rank"
  RANK_OUTPUT_SFX="oe"
  component_output_file=agcm_stdout_stderr.txt
  cpl_output_file=${RANK_OUTPUT_PRFX}.${npe_total}.${RANK_OUTPUT_SFX}
  rm -f $component_output_file
  touch $component_output_file
  for rank in $(seq 0 $(( npe_total - 1 ))); do
      echo "========== Runmod mpi rank ${rank} =============" >> $component_output_file
      rank_id=$(printf "oe %05d:" $rank)
      rank_out_file=${RANK_OUTPUT_PRFX}.${rank}.${RANK_OUTPUT_SFX}
      [ -f ${rank_out_file} ] && sed -e "s/^/$rank_id/" ${rank_out_file} >> $component_output_file
  done
  ln -sf $component_output_file stdout
  cat $component_output_file
  mv $cpl_output_file cpl_stdout_stderr.txt
  rm -f ${RANK_OUTPUT_PRFX}.*.${RANK_OUTPUT_SFX}
fi

set +x
printf " ##### UM_TIMING: Um_model.sh ENDING AT: `date`\n"

status_file=./status_MOD.dot
nb_abort=0
nb_restart=0
nb_end=0

printf " ##### UM_TIMING: POST Um_model.sh STARTING AT: `date`\n"
set -x
for i in ${cfglist} ; do
  fn=${TASK_OUTPUT}/${i}/${status_file}
  if [ -s ${fn} ] ; then
    . ${fn}
    printf "STATUS_FROM_DOMAIN: ${i} $_status\n"
    if [ "$_status" = "ABORT" ] ; then ((nb_abort=nb_abort+1))    ; fi
    if [ "$_status" = "RS"    ] ; then ((nb_restart=nb_restart+1)); fi
    if [ "$_status" = "ED"    ] ; then ((nb_end=nb_end+1))        ; fi
  else
    _status="ABORT"
    ((nb_abort=nb_abort+1))
  fi

# Deal with special files: time_series*.bin, zonaux_* and *.hpm*
# Files will be transfered from ${TASK_WORK}/$i to ${TASK_OUTPUT}/$i

  cd ${i}
  /bin/rm -rf busper
  if [ "$_status" = "ED" ] ; then
    REP=${TASK_OUTPUT}/${i}/`cat ${TASK_OUTPUT}/${i}/output_ready_MASTER | grep "\^last" | cut -d " " -f3 | sed 's/\^last//g'`/endstep_misc_files
    mkdir -p ${REP}
    if [ -d YIN ] ; then
      mkdir ${REP}/YIN         ${REP}/YAN   2> /dev/null || true
      mv YIN/time_series*.bin* ${REP}/YIN   2> /dev/null || true
      mv YAN/time_series*.bin* ${REP}/YAN   2> /dev/null || true
      mv YIN/[0-9]*/*.hpm      ${REP}/YIN   2> /dev/null || true
      mv YAN/[0-9]*/*.hpm      ${REP}/YAN   2> /dev/null || true
    else
      mv time_series*.bin* ${REP} 2> /dev/null || true
      mv [0-9]*/*.hpm      ${REP} 2> /dev/null || true
    fi
    liste_busper=`find ./ -type f -name "BUSPER4spinphy*"`
    fn=`echo $liste_busper| awk '{print $1}'`
    if [ -n "${fn}" ] ; then
      mkdir -p ${REP}
      fn=`basename $fn`
      tar cvf ${REP}/${fn}.tar $liste_busper
      /bin/rm -f $liste_busper
    fi
    cd ../

    if (( MOD_GEM_coupled == 1 )); then
       mkdir -p ${REP}
       runid=${SEQ_EXP_NAME}
       rm -f ${REP}/ocn_cpl_output.tar
       tar -cvf ${REP}/ocn_cpl_output.tar cpl_history.nc cpl_restart_out.nc nl_coupler_par
       ocn_restart_files="time.step ocean.output final.state timing.output xnemo_access_log"
       ocn_restart_files="${ocn_restart_files} $(find ./ -type f -name "namelist*")"
       ocn_restart_files="${ocn_restart_files} $(find ./ -type f -name "restart*.nc")"
       ocn_restart_files="${ocn_restart_files} $(find ./ -type f -name "mesh_mask*.nc")"
       ocn_restart_files="${ocn_restart_files} $(find ./ -type f -name "mask*.nc")"
       ocn_restart_files="${ocn_restart_files} $(find ./ -type f -name "*.orca.nc")"
       ocn_restart_files="${ocn_restart_files} M2rowdrg.nc o2.nc K1rowdrg.nc"
       ocn_restart_files="${ocn_restart_files} $(find ./ -type f -name "${runid}_*.nc")"
       # Add the output.init file created by the model, if present
       ocn_restart_files="${ocn_restart_files} $(find ./ -type f -name "output*.init*.nc")"
       tar -rvf ${REP}/ocn_cpl_output.tar ${ocn_restart_files}
       if [[ -s EMPave.dat ]] ; then
          tar -rvf ${REP}/ocn_cpl_output.tar EMPave.dat
       fi
    fi
  fi

done
printf " ##### UM_TIMING: POST Um_model.sh ENDING AT: `date`\n"

if [ $nb_abort -gt 0 ] ; then
  _status="ABORT"
else
  if [ $nb_restart -eq $ndomains ] ; then
    _status="RS"
  else
    if [ $nb_end -eq $ndomains ] ; then
      _status="ED"
    fi
  fi
fi
set +ex

# End of task
. r.return.dot
