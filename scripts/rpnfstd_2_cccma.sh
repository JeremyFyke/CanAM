#!/bin/bash
#
# Currently assumes:
#   - we aren't crossing year boundaries
#   - we start at the beginning of a month, and end at the end of one
#
#   TODO:
#       - assess what the GEM_TICTAC_FILE is
set -ex

is_defined $runid               || { >&2 echo "runid must be defined!"; exit 1; }
is_defined $job_start_date      || { >&2 echo "job_start_date must be defined!"; exit 1; }
is_defined $job_start_year      || { >&2 echo "job_start_year must be defined!"; exit 1; }
is_defined $job_start_month     || { >&2 echo "job_start_month must be defined!"; exit 1; }
is_defined $job_stop_date       || { >&2 echo "job_stop_date must be defined!"; exit 1; }
is_defined $job_stop_year       || { >&2 echo "job_stop_year must be defined!"; exit 1; }
is_defined $job_stop_month      || { >&2 echo "job_stop_month must be defined!"; exit 1; }
is_defined $POSTPROC_CHUNK_SIZE || { >&2 echo "POSTPROC_CHUNK_SIZE must be defined!"; exit 1; }
is_defined $months              || { >&2 echo "months (model chunk size) must be defined!"; exit 1; }
is_defined $delt                || { >&2 echo "delt must be defined!"; exit 1; }
is_defined $isgg                || { >&2 echo "isgg must be defined!"; exit 1; }
is_defined $isbeg               || { >&2 echo "isbeg must be defined!"; exit 1; }
is_defined $israd               || { >&2 echo "israd must be defined!"; exit 1; }
is_defined $issp                || { >&2 echo "issp must be defined!"; exit 1; }
is_defined $GEM_TICTAC_FILE     || { >&2 echo "GEM_TICTAC_FILE must be defined!"; exit 1; }
is_defined $uxxx                || { >&2 echo "uxxx (model file prefix) must be defined!"; exit 1; }
is_on_path access               || { >&2 echo "access must be on your PATH!"; exit 1; }
is_on_path r.fstliste           || { >&2 echo "r.fstliste must be on your PATH!"; exit 1; }
is_on_path editfst              || { >&2 echo "editfst must be on your PATH!"; exit 1; }
is_on_path pgsm                 || { >&2 echo "pgsm must be on your PATH!"; exit 1; }
is_on_path r.diag               || { >&2 echo "r.diag must be on your PATH!"; exit 1; }
is_on_path sortlab              || { >&2 echo "sortlab must be on your PATH!"; exit 1; }
is_on_path spltall              || { >&2 echo "spltall must be on your PATH!"; exit 1; }
is_on_path ccc                  || { >&2 echo "ccc must be on your PATH!"; exit 1; }
is_on_path sortlev              || { >&2 echo "sortlev must be on your PATH!"; exit 1; }
is_on_path sortvar              || { >&2 echo "sortvar must be on your PATH!"; exit 1; }
is_on_path select               || { >&2 echo "select must be on your PATH!"; exit 1; }
is_on_path relabl               || { >&2 echo "relabl must be on your PATH!"; exit 1; }
is_on_path txt2bin              || { >&2 echo "txt2bin must be on your PATH!"; exit 1; }
is_on_path sortime              || { >&2 echo "sortime must be on your PATH!"; exit 1; }
is_on_path save                 || { >&2 echo "save must be on your PATH!"; exit 1; }

# TODO: move this environment consideration.. it should be coming from a PLATFORM config file
if [ -z "$F_UFMTENDIAN" ] ; then
    F_UFMTENDIAN='big' ; export F_UFMTENDIAN
fi
FORT_BUFFERED=TRUE ; export FORT_BUFFERED
FORT_BUFFERCOUNT=100 ; export FORT_BUFFERCOUNT
FORT_BLOCKSIZE=1048576 ; export FORT_BLOCKSIZE
export OMP_STACKSIZE=2G
export AWK=awk

function rotate_wind {
  ### rotate uu vv; su sv; ufs vfs and oufs ovfs from tic/tac wind to lon/lat wind, if they exist
  set -x

  infile=$1
  outfile=$2
  
  export BIG_TMPDIR=$(pwd)
  
  wind=""
  for var in uu vv su sv ufs vfs oufs ovfs suu svv suum svvm; do
    cvar=$(printf "%-4s" ${var^^})
    [[ $(r.fstliste -izfst $infile -nomvar "${cvar}" -col 1) ]] && wind="$wind $var"
  done

  rm -f $wind *.rot
  if [[ -n "$wind" ]]; then
    r.diag select $infile $wind -name $wind
    r.diag enleve $infile cccWindTmp -name $wind
  fi

  if [[ -e uu ]]; then
    ### sort uu and vv
    rm -f u1 v1
    r.diag fsttri -s uu -d u1 -ip1 1
    r.diag fsttri -s vv -d v1 -ip1 1
    ### rotate sorted uu and vv
    r.diag ggvecz u1 v1 uu.rot vv.rot
    rm -f u1 v1
  fi

  if [[ -e suu ]]; then
    ### sort suu and svv
    rm -f u1 v1
    r.diag fsttri -s suu -d u1 -ip1 1
    r.diag fsttri -s svv -d v1 -ip1 1
    ### rotate sorted uu and vv
    r.diag ggvecz u1 v1 suu.rot svv.rot
    rm -f u1 v1
  fi

  if [[ -e suum ]]; then
    ### sort suum and svvm
    rm -f u1 v1
    r.diag fsttri -s suum -d u1 -ip1 1
    r.diag fsttri -s svvm -d v1 -ip1 1
    ### rotate sorted uu and vv
    r.diag ggvecz u1 v1 suum.rot svvm.rot
    rm -f u1 v1
  fi

  ### rotate surface vectors
  [[ -e su   ]] && r.diag ggvecz   su   sv   su.rot   sv.rot
  [[ -e ufs  ]] && r.diag ggvecz  ufs  vfs  ufs.rot  vfs.rot
  [[ -e oufs ]] && r.diag ggvecz oufs ovfs oufs.rot ovfs.rot

  # Check if there any files to join.  If there is join then
  # if not just copy the input file.
  if [[ -n "$wind" ]]; then
    r.diag joinup $outfile cccWindTmp *.rot
  else
    cp $infile $outfile
  fi

  r.diag joinup $outfile cccWindTmp *.rot 
  rm -f $wind *.rot
}

function daily_convert {
  set -x

  day=$1
  is_the_1st_day=$2
  day0=$3
  echo day=$day is_the_1st_day=$is_the_1st_day day0=$day0

  gsday=gs${day}
  tempdir=${workdir}/daily_convert_${day}
  mkdir -p ${tempdir}
  cd ${tempdir}
  rm -rf $gsday
  mkdir $gsday

  # Single-level tracer diagnostics.
  # VInn - vertical integral,
  # XKnn/XLnn - lowest level concentration,
  # XFnn - surface flux.
  #tracer diagnostics
  tracer_diag_fields=(VIXX VMXX VSXX XFXX XKXX XLXX)
  # get the run's tracer info
  if [[ ! -e TRACERS_INFO ]]; then
      access TRACERS_INFO ${uxxx}_${runid}_${padded_stop_year}_m${padded_stop_month}_tracers_info nocp=off
  fi
  source TRACERS_INFO

  #Obtain and process each model output file within the month
  # Note: This assumes the output are requested from outcfg.out in hourly steps
  is_defined $outfreq || { >&2 echo "outfreq must be defined!"; exit 1; }
  file_suffix_end=""
  day=$((10#${day}))
  if [[ $day -gt 0 ]] ; then
     file_out_start=$(( (day-day0) * 24 + $outfreq ))
#     file_out_start=$(( file_out_start + outfreq ))
     file_out_stop=$(( (day-day0+1) * 24 ))
  else
     #special case, only for the initial hour to obtain grid description fields
     file_out_start=${outfreq}
     file_out_stop=${outfreq}
  fi
  echo file_out_start=$file_out_start file_out_stop=$file_out_stop

  for file_out_suffix in $(seq ${file_out_start} ${outfreq} ${file_out_stop}) ; do
     modfile=${gem_date}_$(printf "%08d" ${file_out_suffix})${file_suffix_end}
     echo modfile=$modfile
     rm -f ccctmp* griddesc.tmp

     if [[ $modgrid == U ]] ; then #|| ${file_out_suffix} == ${runlength} ]]; then
        # for GYY output on U grid, interpolate data to target GU/GG grid
        if [[ $modgrid == U ]] ; then
          # Create a copy of the tictac on target grid here
          cp ${GEM_TICTAC_FILE} ${modfile}
          chmod +rw ${modfile}
          read -r ip1 ip2 ip3 <<<$(r.fstliste -izfst ${modfile} -nomvar ">>" -col 3-5)
          # else; in case of last step in a RCM run, the dynamical fields output
          #       are expected to be on the larger model grid (as opposed to the 'core' physics grid).
          #       Therefore, interpolate all the model output fields at this step to the physics grid
        else
          read -r ip1 ip2 ip3<<<$(r.fstliste -izfst ${workdir}/gem_output/${modfile} -nomvar "SICN" -col 15-17)
          editfst -s ${workdir}/gem_output/${modfile} -d ${modfile} <<EOF
   desire(-1,[">>","^^","!!"],-1,-1,$ip1,$ip2)
   end
EOF
        fi

        echo "
      sortie(STD,4000,R)
      setintx($setintx)
      grille(TAPE2,$ip1,$ip2,$ip3)
      heure(TOUT)
      compac=origin
      champ(TOUT)
      champ('USMK',TOUT)
      champ('VSXX',TOUT)
      champ('UV',TOUT)  " > p1.dir

        pgsm -iment ${workdir}/gem_output/${modfile} -ozsrt ${modfile} -i p1.dir
        rm -f liste p1.dir

     else
        ln -s ${workdir}/gem_output/${modfile} ${modfile}
     fi

     if [[ ${file_out_suffix} -eq ${file_out_start} ]]; then
        read -r lonsl nlat <<<$(r.fstliste -izfst ${modfile} -nomvar "SICN" -col 6-7)
        read -r ig1 ig2 <<<$(r.fstliste -izfst ${modfile} -nomvar "SICN" -col 15-16)
        # Obtain the tictac info for the grid description super-label
        if [[ $day -eq 0 ]] ; then
           rm -f zticztac.fst
           editfst -s ${modfile} -d zticztac.fst <<EOF
   desire(-1,">>",-1,-1,$ig1,$ig2)
   zap('A',"ZTIC")
   stdcopi(-1)
   desire(-1,"^^",-1,-1,$ig1,$ig2)
   zap('A',"ZTAC")
   stdcopi(-1)
   end
EOF
           #Disable the next line for now, it crashes r.diag's convert...
           #editfst -s zticztac.fst -d ${modfile} -i 0
        fi
     fi

     ### convert data from rpn format into ccc format
     # remove ES from rpn file to avoid conflict with SHUM(HU), which will be converted into ES in ccc format
     [[ -z $(r.fstliste -izfst $modfile -nomvar "ES") ]] && mv $modfile ccctmp || r.diag enleve $modfile ./ccctmp -name es

     # Rotate wind fields to true East/North
     rotate_wind ccctmp ccctmp0

     # convert SHUM into ES. Don't forget to set moist=Q in ccc diag package
     r.diag convert -opktyp PK92 -es SHUM -pmslmb -rpn ccctmp0 -ccrn ./ccctmp1

     # remove tictactoe
     sortlab ccctmp1 ccctmp2

     # split all variables by name
     spltall ccctmp2

     ### Create mask/soil parameters to go into data description
     desc_vars=(MASK DZG PORG FLND FLKU FLKR ZLAT ZLON ZTIC ZTAC)
     if [[ ${day} -eq 0 ]]; then
        if [[ $modgrid == Z && -f LO ]]; then
          echo "C*  NEWNAM ZLON"|ccc newnam LO ZLON
          sed -i '0,/  LO /s//ZLON /' .VARTABLE
          rm -f LO
        fi

        if [[ $modgrid == Z && -f LA ]]; then
          echo "C*  NEWNAM ZLAT"|ccc newnam LA ZLAT
          sed -i '0,/  LA /s//ZLAT /' .VARTABLE
          rm -f LA
        fi

        for var in ${desc_vars[@]} ; do
           if [[ -f $var ]] ; then
              sortlev $var sorted_${var}
              rm -f $var
              mv sorted_${var} $var
            fi
        done
        return 0
     fi

     if [[ $(basename $(readlink ${workdir}/gem_output)) == "pres" ]]; then
      # sort selected dynamics variables into hourly files based on the timestamps inside the file
        for var in $(cat .VARTABLE |awk '{print $1}'); do
           if [[ -s $var ]]; then
              if [[ $modfile != *d && $modhour == $nexthour ]]; then
                 :
              else
                 rm -f sortout*
                 sortime $var
                 for sortout in $(ls sortout*); do
                     [[ -s $sortout ]] && sortlev $sortout ${sortout}lev
                 done
                 cat sortout*lev >> gpres_$var
              fi
           fi
        done
     else
        if [[ $modgrid == Z ]]; then
          ### for RCM dynamic variables, strip 2 points on each side
          nlon=$(ggstat PHIS|grep GRID|head -1|awk '{print $6}')
          nlat=$(ggstat PHIS|grep GRID|head -1|awk '{print $7}')

          nlon=$(echo $nlon |awk '{printf "%5d",$1-2}')
          nlat=$(echo $nlat |awk '{printf "%5d",$1-2}')
          for var in PX PHIS LNSP PMSL U V TEMP ES PHI RHUM OMEG SSA SSC DUA DUC DMS SO2 SO4 BCO BCY OCO OCY CO2 SUUM SVVM STTM SQQM SUU SVV STT SQQ; do
            if [[ -s $var ]]; then
              echo "C*WINDOW      3${nlon}    3${nlat}"| ccc window ${var} tempo; mv tempo $var
            fi
          done
        fi

      # in gem output, phi has been output on both the momentum levels and the thermal levels
      # here we select and keep phi on the thermal levels only
        if [[ -f PHI ]]; then
          sortvar PHI TEMP tempo; mv tempo PHI
        fi

      # Rename PMSL (converted from the 'PN' field in the original RPN output format) to PNSL,
      # to avoid conflict with GCM diag PMSL
        if [[ -f PMSL ]]; then
          echo "C*  NEWNAM PNSL"|ccc newnam PMSL PNSL
          sed -i '0,/PMSL /s//PNSL /' .VARTABLE
          rm -f PMSL
        fi

      # split px into thermal levels (APT) and momentum levels (APM)
        if [[ -f PX ]]; then
          sortvar PX TEMP tempo

          echo "C*  NEWNAM  APT"|ccc newnam tempo APT
          sed -i -e '/ PX /p' -e '0,/  PX /s// APT /' .VARTABLE

          sortvar PX U tempo
          echo "C*  NEWNAM  APM"|ccc newnam tempo APM
          sed -i '0,/  PX /s// APM /' .VARTABLE
          rm -f PX
        fi

      # keep/rename omeg on level 1 into 1000
        if [[ -f OMEG ]]; then
          printf "C*RELABL   GRID           OMEG    1\nC*RELABL   GRID           OMEG 1000" | ccc relabl OMEG tempo
          mv tempo OMEG
        fi

        # Avoid doubly-listing fields in the data description superlabel
        for var in ${desc_vars[@]} LA LO; do
           if [[ -f $var ]] ; then
              rm -f $var
              sed -i '/'$var'/d' .VARTABLE
           fi
        done

        #Split up single-level tracer diagnostic fields into component vectors
        for var in ${tracer_diag_fields[@]} ; do
           if [[ -f $var ]] ; then
              ntr=1
              while [ $ntr -le $ntrac ] ; do
                 i2=$(printf "%02d" ${ntr})
                 eval xn=\${it$i2}
                 if [ -n ${xn} ] ; then
                    xnnn="${var:0:2}$i2"
                    rm -f $xnnn TMP0
                    echo "SELECT    STEPS         1 999999999    1 LEVS   $i2   $i2 NAME $var" | ccc select $var TMP0 || true
                    printf "C*RELABL   GRID           $var  $i2\nC*RELABL   GRID           $xnnn   1" | ccc relabl TMP0 $xnnn
                    rm -f TMP0
                    echo $xnnn >> .VARTABLE
                 fi
                 ntr=$(( ntr + 1 ))
              done
              rm -f $var
              sed -i '/'$var'/d' .VARTABLE
           fi
        done

         # for all other steps of the month, all variables go to gs file
        while read line; do
          var=$(echo $line | cut -d" " -f1)
          # sort vertical levels monotonically
          sortlev $var sorted_${var}
          cat sorted_${var} >> $gsday/$var
          rm -f $var sorted_${var}
        done < .VARTABLE

      # put data description at the begining of each gs file
        if [[ ${file_out_suffix} -eq ${file_out_start} && ${is_the_1st_day} -eq 1 ]]; then

          # Reset output intervals in units of model time-step
          # get israd (steps of output frequency of accumulated variables)
          israd=$((israd/delt))
          # get isgg and isbeg (unit in steps)
          isgg=$((isgg/delt))
          isbeg=$((isbeg/delt))
          rm -f dummy parm.*
          echo " +PARM                                         "   > parm.txt
          #echo "    gem_settings.nml/outcfg.out                "  >> parm.txt
          #cat ${TASK_INPUT}/gem_settings                          >> parm.txt
          #cat ${SEQ_EXP_HOME}/config/${SEQ_CURRENT_CONTAINER}.cfg >> parm.txt
          #cat ${TASK_INPUT}/outcfg                                >> parm.txt
          echo "    nlat=${nlat}                               "  >> parm.txt
          echo "    lonsl=$(( lonsl - 1 ))                     "  >> parm.txt
          echo "    ilev=${ilev}                               "  >> parm.txt
          echo "    levs=$(( ilev + 1 ))                       "  >> parm.txt
          echo "    delt=${delt}                               "  >> parm.txt
          echo "    isgg=${isgg}                               "  >> parm.txt
          echo "    isbeg=${isbeg}                             "  >> parm.txt
          echo "    israd=${israd}                             "  >> parm.txt
          txt2bin parm.txt PARM output=PARM_out
          rm -f parm.txt PARM_out

          # access tracers_info and convert to binary
          echo " +TRIN" > txt2bin_tr.in
          cat TRACERS_INFO >> txt2bin_tr.in
          txt2bin txt2bin_tr.in TRIN output=TRINFO_out
          rm -f TRINFO_out txt2bin_tr.in

          # Add directory containing TRIN and PAR records, and other invariant data description records
          for var in ${desc_vars[@]} ; do
            if [[ -f ${workdir}/daily_convert_000/$var ]] ; then
              cp ${workdir}/daily_convert_000/$var $gsday
            fi
          done
          cp TRIN PARM $gsday
        fi

     fi
  done
  rm -f ../${joblog}

}

function monthly_gsdir {
  mnt=$1
  firstday=$2
  lastday=$3

  padded_month=$(pad_integer $mnt 2)
  gsdir=${uxxx}_${runid}_${chunk_start_year}_m${padded_month}_gs
  rm -rf ${workdir}/$gsdir
  mkdir ${workdir}/$gsdir

  for dd in $(seq ${firstday} ${lastday}); do
    day=$(printf "%03d" ${dd})
    cd ${workdir}/daily_convert_${day}/gs${day}
    for var in `ls -1 [[:upper:]]* 3H*`; do
      cat ${var} >> ${workdir}/${gsdir}/${var}
    done
  done
  cd ${workdir}

  save $gsdir $gsdir
}

#--------------------------------------------------------------------
# Script start
#--------------------------------------------------------------------
workdir=$(pwd)

#number of days before the begining of the month
nmd=(1 32 60 91 121 152 182 213 244 274 305 335 366)

# Number of threads available for this task
numcpus=${OMP_NUM_THREADS:-1}

num_model_chunks_per_post_proc=$(( POSTPROC_CHUNK_SIZE / months ))
first_chunk="yes"
for n in $(seq ${num_model_chunks_per_post_proc}); do
    cd $workdir

    #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    # Determine dates for this chunk
    #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    date_array=( $(determine_job_dates segment_start_date=$job_start_date job_chunk_duration=$months num_chunks_ran=$((n-1))) )

    # populate start vars
    chunk_start_date=${date_array[0]}
    chunk_start_array=( ${chunk_start_date//-/ } )
    padded_start_year=${chunk_start_array[0]}
    padded_start_month=${chunk_start_array[1]}
    padded_start_day=${chunk_start_array[2]}
    chunk_start_year=$(strip_leading_zeros $padded_start_year)
    chunk_start_month=$(strip_leading_zeros $padded_start_month)
    chunk_start_day=$(strip_leading_zeros $padded_start_day)

    # populate stop vars
    chunk_stop_date=${date_array[1]}
    chunk_stop_array=( ${chunk_stop_date//-/ } )
    padded_stop_year=${chunk_stop_array[0]}
    padded_stop_month=${chunk_stop_array[1]}
    padded_stop_day=${chunk_stop_array[2]}
    chunk_stop_year=$(strip_leading_zeros $padded_stop_year)
    chunk_stop_month=$(strip_leading_zeros $padded_stop_month)
    chunk_stop_day=$(strip_leading_zeros $padded_stop_day)

    #~~~~~~~~~~~~~~~~~~~
    # Get the input file
    #~~~~~~~~~~~~~~~~~~~
    [[ -e gem_output ]] && rm -rf gem_output
    saved_output_directory=${uxxx}_${runid}_${padded_start_year}_m${padded_start_month}_gem
    access gem_output $saved_output_directory

    # determine the chunking of output files by looking at a single file
    #   Note: we may want to add consideration for different output
    #       step methods
    gem_date=${chunk_start_date//-/}00
    output_files=$(ls gem_output/${gem_date}* )
    test_file=$( echo $output_files | awk '{print $1}' | xargs basename )
    test_step_identifier=$( echo $test_file | awk -F_ '{print $NF}' ) # split by '_' and get last entry
    if [[ $test_step_identifier == *n ]]; then
        # output files are created monthly and have suffixes ending with "${MONTH_NUM}n"
        output_step_method="monthly"
    elif [[ $test_step_identifier == *d ]]; then
        # output files are created daily ahd have suffixes ending with "${DAY_NUM}d"
        output_step_method="daily"
    else
        # output files are created with suffixes that represent the number of hours since the
        #   simulation started
        output_step_method="hourly"
    fi

    # get the length of model run, according to the output step method
    #   and determine first and last output files for this job
    runlength_days=$( days_between $chunk_start_date $chunk_stop_date )
    if [[ $output_step_method == "hourly" ]]; then
        runlength=$(( runlength_days * 24 ))
        laststep_file=${gem_date}_$(printf "%08d" ${runlength})

        # we need to open files every n hours to get the desired vars
        if [[ $isgg -lt $isbeg ]] ; then
           outfreq=$(( isgg / 3600 ))
        else
           outfreq=$(( isbeg / 3600 ))
        fi
    elif [[ $output_step_method == "daily" ]]; then
        runlength=${runlength_days}
        fiststep_file=${gem_date}_$(printf "%08d" 0)d
        laststep_file=${gem_date}_$(printf "%08d" ${runlength})d
    elif [[ $output_step_method == "monthly" ]]; then
        runlength=${months}
        laststep_file=${gem_date}_$(printf "%08d" ${runlength})n
    fi

    # make sure we have workable dates
    # TODO: this needs to be generalized to support going across year boundaries
    dayofyear_start=$( conv_month_day_to_day_of_year $chunk_start_month $chunk_start_day )
    dayofyear_stop=$(  conv_month_day_to_day_of_year $chunk_stop_month $chunk_stop_day   )
    if (( dayofyear_start >= dayofyear_stop )) || (( runlength_days > 365 )); then
        bail "rpnfstd_2_cccma.sh: currently assumes it runs in chunks less than or a year and doesn't cross year boundaries!"
    fi
    echo dayofyear_start=$dayofyear_start dayofyear_stop=$dayofyear_stop

    # Determine the model grid from the last file
    modgrid=$(r.fstliste -izfst gem_output/${laststep_file} -nomvar TT -col 14)
    if [[ ${modgrid} == U ]] ; then
      # todo: parameter to control interpolation form GY to GU/GG grid
      setintx=lineair    #lineair or voisin or cubique
    else
      setintx=cubique
    fi

    ### day 0 is used to get grid description information
    day=000
    is_the_1st_day=0
    joblog=daily_convert_${day}_job.log
    daily_convert $day ${is_the_1st_day} $day > ${workdir}/${joblog} 2>&1
    for day in $(seq -f "%03g" ${dayofyear_start} ${dayofyear_stop}); do
      ### check if this day is the first day of the month
      is_the_1st_day=0
      for dd in ${nmd[@]} ; do
        if [[ ${dd} -eq $((10#${day})) ]]; then
          is_the_1st_day=1
        fi
      done

      ### Run the file format conversion script in parallel
      joblog=daily_convert_${day}_job.log
      (daily_convert $day ${is_the_1st_day} ${dayofyear_start} > ${workdir}/${joblog} 2>&1) &
      [[ $((10#${day}%${numcpus})) -eq 0 ]] && wait
    done
    wait
    echo "Daily conversion tasks launched!"
    echo "  See daily_convert_* logs in ${workdir} to monitor them"

    for day in $(seq -f "%03g" ${dayofyear_start} ${dayofyear_stop}); do
      joblog=daily_convert_${day}_job.log
      if [[ -e $joblog ]] ; then
        echo "Failures detected!"
        echo "================== Output from conversion for day $day ========================="
        cat $joblog
        echo ""
        exit 1
      fi
    done

    ### concatenate daily data into monthly gs directory
    for mm in $(seq $chunk_start_month $chunk_stop_month) ; do
      firstday=$((nmd[$((mm-1))]))
      lastday=$((nmd[$((mm))]-1))

      mo=$(printf "%02d" ${mm})
      (monthly_gsdir $mo ${firstday} ${lastday} > ${workdir}/monthly_concat_${mo}_job.log 2>&1) &
    done
    wait

    # Wait for each pid explicitly and check their exit status
    failures=""
    for mm in $(seq ${chunk_start_month} ${chunk_stop_month}); do
        wait ${pids[${mm}]} || failures="${failures} $mm"
    done
    if [[ -z ${failures} ]]; then
        echo "All conversion tasks completed successfully!"
        echo "  Model history files in CCCma format created"
    else
        echo "Failures detected!"
        for mm in ${failures}; do
            echo "===================== Output from conversion for month $mm ============================"
            cat ${workdir}/monthly_convert_$(printf "%02d" ${mm})_job.log
            echo ""
        done
        exit 1
    fi
    set -x

    first_chunk="no"
done
