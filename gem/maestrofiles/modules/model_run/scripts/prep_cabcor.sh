# Setup the needed/necessary env. variables and PATH for the CCCma tools/utilities
if [ -z "$F_UFMTENDIAN" ] ; then
   F_UFMTENDIAN='big' ; export F_UFMTENDIAN
fi
FORT_BUFFERED=TRUE ; export FORT_BUFFERED
FORT_BUFFERCOUNT=100 ; export FORT_BUFFERCOUNT
FORT_BLOCKSIZE=1048576 ; export FORT_BLOCKSIZE

export OMP_STACKSIZE=2G
export AWK=awk

### prepare cabcor bias for the first year run
function monthly_ccc2rpn
{
  mm=$1

  yymm=${year}${mm}
  date1=${yymm}0112
  date2=${yymm}3112

  [[ $((10#${mm})) -eq 01 ]] && date1=$((year-1))123112  ###extend one more month to prev year
  [[ $((10#${mm})) -eq 12 ]] && date2=$((year+1))010112  ###extend one more month to next year

  mkdir -p monthly_ccc2rpn_${yymm}
  cd monthly_ccc2rpn_${yymm}
  rm -f tmp*

  for var in uu vv tt hu; do
    bias1=${pfx_mod}_${year}_${sfx}_${var} # bias for the current year
    rm -f bias1
    ${TASK_BIN}/access bias1 $bias1

    echo "C*SELECT.  STEP${date1}${date2}    1     -900199999 NAME  ALL" | ccc select bias1 tmp2

    ### modify variable name
    echo "C*  NEWNAM BC${var^^}"|ccc newnam tmp2 tmp1

    ### change vertical levels into sequencial numbers
    ${TASK_BIN}/levseq tmp1 tmp2

    cat tmp2 >> tmp3
  done

  ### can be repacked to 12 bit to reduce the size of file
  ${TASK_BIN}/r.diag repack tmp3 ./tmp4 -npg=-32
  ${TASK_BIN}/r.diag convert -rpn ./tmp5 -ccrn tmp4 -newnam -keep CCC -etiket CABCOR -levtyp 3 -typvar A


  ### now bias is the file in rpn format
  bias=${pfx_mod}_${yymm}_${sfx}${lday}.rpn
  rm -f $bias
  ${TASK_BIN}/zapgrid -i tmp5 -o ${bias} -tictac ../tictac.rpn

  ### move bias file to datapath 
  mkdir -p   ${DATAPATH}/${sfx}${lday}
  mv ${bias} ${DATAPATH}/${sfx}${lday}

  ### clean up
  cd ..
  rm -rf monthly_ccc2rpn_${yymm} monthly_ccc2rpn_${yymm}.log
}

function monthly_timestamp
{
    mm=$1

    yymm=${year}${mm}
    date1=${yymm}0112
    date2=${yymm}3112

    [[ $((10#${mm})) -eq 01 ]] && date1=$((year-1))123112  ###extend one more month to prev year
    [[ $((10#${mm})) -eq 12 ]] && date2=$((year+1))010112  ###extend one more month to next year

    mkdir -p monthly_timestamp_${yymm}
    cd monthly_timestamp_${yymm}
    rm -f tmp*

    ### new bias file for current year and month
    bias=${pfx_mod}_${yymm}_${sfx}${lday}.rpn
    rm -f $bias

    ### reference bias file for current year and month
    if [[ $cabcor_ref_runid ]]; then
      refs=${cabcor_ref_path}/dc_${cabcor_ref_runid}_cabcor_rcm_${cabcor_ref_year}${mm}_${sfx}${lday}.rpn
    else
      cabcor_ref_year=$((year-1))
      refs=${DATAPATH}/${sfx}${lday}/${pfx_mod}_${cabcor_ref_year}${mm}_${sfx}${lday}.rpn
    fi

    echo "desire(-1,['>>','^^','!!','HY','PT'])" | ${TASK_BIN}/editfst -s $refs -d $bias
    while [[ $date1 -le $date2 ]]; do
      #cmcdate=$(${TASK_BIN}/r.date ${date1})
      cmcdate=$(${TASK_BIN}/r.date ${date1})
      if [[ ${date1:0:4} -eq $((year-1)) ]]; then
        refdate=$(${TASK_BIN}/r.date $((cabcor_ref_year-1))${date1:4})
      elif [[ ${date1:0:4} -eq $((year+1)) ]] ; then
        refdate=$(${TASK_BIN}/r.date $((cabcor_ref_year+1))${date1:4})
      else
        refdate=$(${TASK_BIN}/r.date $((cabcor_ref_year+0))${date1:4})
      fi

      echo "desire(-1,-1,-1,${refdate},-1,-1) "  > cabcor_directive
      echo "zap(-1,-1,-1,${cmcdate},-1,-1)    " >> cabcor_directive
      echo "stdcopi(-1)                       " >> cabcor_directive
      ${TASK_BIN}/editfst -s ${refs} -d ${bias} -i ./cabcor_directive

      date1=$(${TASK_BIN}/r.date -V ${date1} +24H)
      date1=${date1:0:10}
    done

    ### move bias file to datapath 
    mkdir -p   ${DATAPATH}/${sfx}${lday}
    mv ${bias} ${DATAPATH}/${sfx}${lday}

    ### clean up
    cd ..
    rm -rf monthly_timestamp_${yymm} monthly_timestamp_${yymm}.log
}

######################################################
######################################################
### Create an empty database (at $DATAPATH_DB), if one does not yet exist
mkdir -p ${DATAPATH}
if [ ! -e ${DATAPATH_DB%%:*} ] ; then ${TASK_BIN}/fdb empty ; fi

pfx_mod="dc_${runid}_cabcor_rcm" # model prefix used in the file name
year=${RUNCYCLE_year}            # current model year. If (year == run_start_year-1), the script will create the initial zero tendency files for the 1st year

### Slava's cabcor script starts here
lday=31   # length of moving average window, days - use odd numbers, e.g. 15, 31, etc, not even numbers, e.g. 14 or 30.

### high-resolution binaries
select=/space/hall5/sitestore/eccc/crd/ccrn/legacy_tmp/u1home/rsk001/Jobs/bias_correction/select
tstep=/space/hall5/sitestore/eccc/crd/ccrn/legacy_tmp/u1home/rsk001/Jobs/bias_correction/tstep
movavg=/space/hall5/sitestore/eccc/crd/ccrn/legacy_tmp/u1home/rsk001/Jobs/bias_correction/movavg2

### directory where to fine era5 repeated annual cycle data
pfx_obs="dc_era5-nam22_1991_2020_daily_anncyc" # observed climatology prefix - need to be unique for a particular RCM configuration.
cabcor_obs=/space/hall5/sitestore/eccc/crd/ccrn/users/ryj001/rcmplot/cabcor/era5out

# observed and model variable names
obslist="sttm suum svvm sqqm" # the observed variables
varlist="tt uu vv hu" # the corresponding model variables
nvars=4
sfx="daily_bias"
  
Bcor_cabcor_S=$(fetchnml.sh Bcor_cabcor_S spn gem_settings.nml)
  
if [[ $RUNCYCLE_year -eq $run_start_time && -z $cabcor_ref_runid ]] ; then
  ### for cabcor adaptation run and non-cabcor run
  ### create a file with zero tendencies for the very first year to start the run
  for n in `seq 1 $nvars` ; do
    ovar=`echo $obslist | cut -f$n -d' '` # observed variable name
    mvar=`echo $varlist | cut -f$n -d' '` # model variable name
  
    bias=${pfx_mod}_${year}_${sfx}_${mvar} # bias file name
    if [ ! -s $bias ] ; then
      ln -sfn $cabcor_obs/${pfx_obs}_${ovar} $ovar
      MVAR=`fmtselname $mvar`
      echo "C*XLIN          0.E0      0.E0$MVAR" | ccc xlin $ovar $mvar
      rm -f $ovar .ccc_cards
  
      # change the time stamp into current year
      dyear=$(echo $year | awk '{printf "%5d",$1-1991}') 
      echo "C*TSTEP                  ${dyear}     YYYYMMDDHH     YYYYMMDDHH" | ccc $tstep $mvar $mvar.0

      # extend input file by a day on both ends
      echo "C*SELECT.  STEP${year}010100${year}010124    1     -900199999 NAME  ALL" | ccc $select $mvar.0 $mvar.1
      echo "C*SELECT.  STEP${year}123100${year}123124    1     -900199999 NAME  ALL" | ccc $select $mvar.0 $mvar.2
      # change year (+/-1 year)
      echo "C*TSTEP                     +1     YYYYMMDDHH     YYYYMMDDHH" | ccc $tstep $mvar.1 $mvar.12
      echo "C*TSTEP                     -1     YYYYMMDDHH     YYYYMMDDHH" | ccc $tstep $mvar.2 $mvar.22
      if [[ $year == 1900 ]]; then
        printf "C*RELABL   GRID \nC*RELABL   GRID1900010100 " | ccc relabl $mvar.22 tmp; mv tmp $mvar.22
      fi

      ### merge
      cat $mvar.22 $mvar.0 $mvar.12 > $bias
      rm -f $mvar.0 $mvar.1 $mvar.2 $mvar.12 $mvar.22 $mvar

      ### save data to 
      mv ${bias} ${DATAPATH}/${bias}.001
      ${TASK_BIN}/fdb delete ${bias} 001 || :
      ${TASK_BIN}/fdb save   ${DATAPATH}/${bias}.001
    fi
  done # n

  pids=""
  failure=0
  for mm in {01..12}; do
    ### convert monthly bias into rpn format
    (monthly_ccc2rpn $mm > monthly_ccc2rpn_${year}${mm}.log 2>&1) &
    pids="$pids $!"
  done
  ### check job status to make sure all months are completed
  for pid in $pids; do
    wait $pid || failure=1
  done
  if [[ $failure == 1 ]]; then
    exit 1
  fi
elif [[ $cabcor_ref_runid || -z $Bcor_cabcor_S ]] ; then
  ### for cabcor bias correction run and non-cabcor run
  ### modify the timestamp of the reference file 
  pids=""
  failure=0
  for mm in {01..12}; do
    (monthly_timestamp $mm > monthly_timestamp_${year}${mm}.log 2>&1) &
    pids="$pids $!"
  done
  
    ### check job status to make sure all background jobs are completed
  for pid in $pids; do
    wait $pid || failure=1
  done
  if [[ $failure == 1 ]]; then
    exit 1
  fi
fi

### create links in extra_input directory
for mm in {01..12}; do
  bias=${pfx_mod}_${year}${mm}_${sfx}${lday}.rpn
  ln -sfn ${DATAPATH}/${sfx}${lday}/${bias} ${TASK_OUTPUT}/extra_input/${bias}
done
