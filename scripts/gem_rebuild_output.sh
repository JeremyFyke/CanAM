#!/bin/bash
#
# Rebuild GEM output
#
#   Assumes:
#       - dates don't cross year boundaries (we should remove this assumption later)
set -e
script_name="gem-rebuild-output.sh"
is_defined $runid                     || { >&2 echo "$script_name: runid must be defined!"; exit 1;}
is_defined $nprocs_rebuild_agcm_tiles || { >&2 echo "$script_name: nprocs_rebuild_agcm_tiles must be defined!"; exit 1;}
is_defined $POSTPROC_CHUNK_SIZE         || { >&2 echo "$script_name: POSTPROC_CHUNK_SIZE must be defined!"; exit 1;}
is_defined $months                      || { >&2 echo "$script_name: months (model chunk size) must be defined!"; exit 1;}
is_defined $job_start_date              || { >&2 echo "$script_name: job_start_date must be defined!"; exit 1;}
is_defined $uxxx                        || { >&2 echo "$script_name: uxxx (model file prefix) must be defined!"; exit 1; }
is_on_path access                     || { >&2 echo "$script_name: access must be your PATH!"; exit 1;}
is_on_path editfst                    || { >&2 echo "$script_name: editfst must be on your PATH!"; exit 1;}
file_prefix=$uxxx

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Build a history file for each unique time-step
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Define function so we can parallelize it cleanly
function rebuild_output_step(){
    set -x
    # For the given datestring/output step combo:
    #   1. Find all files associated with it
    #   2. Use editfst to combine them into one file
    #
    #   NOTES:
    #       - editfst can only handle a certain amount of files at once.
    #           As such, we limit the amount of files we send in at once
    #           via 'max_files_at_once'
    local date_string
    local output_step
    local input_dir
    local output_dir
    local file_list
    local sub_list
    local file_array
    local dest_file
    local num_files
    local max_files_at_once=100
    local f
    local i
    local vertyp
    local no_date_string_file

    # set args and downstream vars
    date_string=$1
    output_step=$2
    input_dir=$3
    output_dir_base=$4
    dest_file=${date_string}_${output_step}

    # get file list and report it
    no_date_string_file=0
    for vertyp in model pres ; do
       if [[ "$vertyp" == "model" ]] ; then
          file_list=$(find ${input_dir}/ -name "dm${date_string}-*_${output_step}" -or -name "pm${date_string}-*_${output_step}")
          output_dir=${output_dir_base}/model
       else
          file_list=$(find ${input_dir}/ -name "dp${date_string}-*_${output_step}" -or -name "pp${date_string}-*_${output_step}")
          output_dir=${output_dir_base}/pres
       fi

       if [[ -z $file_list ]]; then
           >&2 echo "Failed to find any input files for ${date_string}/${output_step} on $vertyp level in $input_dir!"
           no_date_string_file=$(( no_date_string_file + 1 ))
           continue
       fi
       num_files=$(echo $file_list | wc -w)

       set +x
       echo "Rebuilding output on $vertyp level for $date_string at output step $output_step"
       echo "  into $dest_file"
       echo "Including the following ${num_files} files.."
#           for f in $file_list; do
#               echo "  $f"
#           done
       set -x

       # rebuild!
       #   TODO: get some documentation on how the below editfst commands work..
       file_array=( $file_list )
       for (( i = 0; i < ${#file_array[@]}; i += max_files_at_once )); do
           sub_list="${file_array[@]:i:max_files_at_once}"
           editfst -s ${sub_list} -d ${dest_file} -m errors -i <<EOF
exclure (-1,[">>","^^","^>","!!"])
EOF
           editfst -s ${sub_list} -d ${dest_file} -m errors -e -i <<EOF
desire (-1,[">>","^^","^>","!!"])
EOF
       done
       mkdir -p $output_dir
       mv ${dest_file} $output_dir/
    done

    if [[ ${no_date_string_file} -gt 1 ]]; then
       >&2 echo "Failed to find any input files for ${date_string}/${output_step} in $input_dir!"
       exit 1
    fi
}

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Process each of the tiled output directories separately, to speed up the listing
# and subsequent processing of the contained output files
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
function rebuild_by_laststep_dirs(){
    set -x
    # set args and downstream vars
    this_last_step_dir=$1
    input_dir=$2
    rebuilt_output_dir=$3
    num_last_step_dirs=$4

    current_out_dir=${input_dir}/${this_last_step_dir}
    first_output_pe_folder=$(ls -d ${current_out_dir}/*/ | head -n 1)
    echo "the first output_pe is ${first_output_pe_folder}"

    #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    # Find all unique time-stamps within the first PE output directory, which is representative
    # of all files in the last_step* sub-folder
    #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    #   Note:
    #       - GEM uses a combination of a date string and a step counter, relative to that string
    output_files=$(find ${first_output_pe_folder}/ -type f -exec basename "{}" \;)
    # split the file names by '_' and get last entry, extracting unique results
    stamps_within_folder=$(for f in $output_files; do echo $f; done | awk -F_ '{print $NF}' | sort | uniq)

    # split the files by '-' and get first entry, stripping out any leading letters, to extract the date string, using tr to delete any
    #   whitespace/newline characters
    gem_date_string=$(for f in $output_files; do echo $f; done | awk -F- '{print $1}' | sed "s/^[a-z]*//" | sort | uniq | tr -d '[:space:]' )

    # check that our dates satisfy our assumptions
    num_dates=$( echo $gem_date_string | wc -w )
    if (( num_dates > 1 )); then
        >&2 echo "$script_name: dates crossing year boundaries currently not supported"
        exit 1
    elif (( num_dates == 0 )); then
        >&2 echo "$script_name: failed to find ANY date strings!"
        exit 1
    fi
    num_stamps=$( echo $stamps_within_folder | wc -w )
    if (( num_stamps == 0 )); then
        >&2 echo "$script_name: failed to find any step counters!"
        exit 1
    else
        echo "$script_name: Found $num_stamps unique output step counters within $gem_date_string"
    fi

    #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    # Build a history file for each unique time-step
    #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    # Define function so we can parallelize it cleanly
    function rebuild_output_step(){
        set -x
        # For the given datestring/output step combo:
        #   1. Find all files associated with it
        #   2. Use editfst to combine them into one file
        #
        #   NOTES:
        #       - editfst can only handle a certain amount of files at once.
        #           As such, we limit the amount of files we send in at once
        #           via 'max_files_at_once'
        local date_string
        local output_step
        local input_dir
        local output_dir
        local file_list
        local sub_list
        local file_array
        local dest_file
        local num_files
        local max_files_at_once=100
        local f
        local i
        local vertyp
        local no_date_string_file

        # set args and downstream vars
        date_string=$1
        output_step=$2
        input_dir=$3
        output_dir_base=$4
        dest_file=${date_string}_${output_step}

        # get file list and report it
        no_date_string_file=0
        for vertyp in model pres ; do
           if [[ "$vertyp" == "model" ]] ; then
              file_list=$(find ${input_dir}/ -name "dm${date_string}-*_${output_step}" -or -name "pm${date_string}-*_${output_step}")
              output_dir=${output_dir_base}/model
           else
              file_list=$(find ${input_dir}/ -name "dp${date_string}-*_${output_step}" -or -name "pp${date_string}-*_${output_step}")
              output_dir=${output_dir_base}/pres
           fi

           # make output dir and move into it
           #   NOTE: editfst seems to struggle with the output file existing in
           #       another directory
           mkdir -p $output_dir
           cd $output_dir

           if [[ -z $file_list ]]; then
               >&2 echo "Failed to find any input files for ${date_string}/${output_step} on $vertyp level in $input_dir!"
               no_date_string_file=$(( no_date_string_file + 1 ))
               continue
           fi
           num_files=$(echo $file_list | wc -w)

           set +x
           echo "Rebuilding output on $vertyp level for $date_string at output step $output_step"
           echo "  into $dest_file"
           echo "Including the following ${num_files} files.."
#           for f in $file_list; do
#               echo "  $f"
#           done
           set -x

           # rebuild!
           #   TODO: get some documentation on how the below editfst commands work..
           file_array=( $file_list )
           for (( i = 0; i < ${#file_array[@]}; i += max_files_at_once )); do
               sub_list="${file_array[@]:i:max_files_at_once}"
               editfst -s ${sub_list} -d ${dest_file} -m errors -i <<EOF
exclure (-1,[">>","^^","^>","!!"])
EOF
               editfst -s ${sub_list} -d ${dest_file} -m errors -e -i <<EOF
desire (-1,[">>","^^","^>","!!"])
EOF
           done
           cd -
        done

        if [[ ${no_date_string_file} -gt 1 ]]; then
           >&2 echo "Failed to find any input files for ${date_string}/${output_step} in $input_dir!"
           exit 1
        fi
    }

    # launch the rebuild function for all stamps, storing the pid so we can check its exit status explicitly
    echo "Launching rebuild tasks..."
    echo "  If you wish to monitor them while they proceed, go to $(pwd)"
    echo "  and check the *.log files"
    max_procs=$(( nprocs_rebuild_agcm_tiles / num_last_step_dirs ))
    process_num=0
    proc_chunk_start=1
    failed_processes=""
    set +x

    for stamp in $stamps_within_folder; do
        process_num=$((process_num + 1))
        ( rebuild_output_step $gem_date_string $stamp ${current_out_dir} ${rebuilt_output_dir} ) > "proc${process_num}_${gem_date_string}_${stamp}.log" 2>&1 &
        pids[$process_num]=$! # this defines a map between process number and pid

        # make doubly sure we have the process limit in place so we don't thrash the file system
        is_defined $max_procs   || { >&2 echo "$script_name: max_procs must be defined!"; exit 1;}

        # avoid launching more tasks than cpus
        if (( process_num % max_procs == 0 )) || (( process_num == num_stamps )); then
            echo "Waiting for rebuild tasks $proc_chunk_start - $process_num"
            echo "  to complete!"
            for i in $(seq $proc_chunk_start $process_num ); do
                wait ${pids[$i]} || failed_processes="$failed_processes $i"
            done
            proc_chunk_start=$(( process_num + 1 ))
        fi
    done
    set -x

    if [[ -z $failed_processes ]]; then
        echo "All rebuild tasks completed successfully!"
    else
        echo "Failures occurred!"
        for failed_proc in $failed_processes; do
            echo "=============== Output from Failed Process ${failed_proc} ========================="
            cat proc${failed_proc}_${gem_date_string}*.log
            echo ""
        done
        exit 1
    fi
    set -x
}

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Determine how many model chunks need to be processed
#   and loop over them
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
num_model_chunks_per_post_proc=$(( POSTPROC_CHUNK_SIZE / months ))
for n in $(seq ${num_model_chunks_per_post_proc}); do
    #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    # Determine dates for this chunk
    #   - currently only need to start date
    #       but the end date can be accessed
    #       via date_array's second element
    #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    date_array=( $(determine_job_dates segment_start_date=$job_start_date job_chunk_duration=$months num_chunks_ran=$((n-1))) )
    chunk_start_date=${date_array[0]}
    chunk_start_date_array=( ${chunk_start_date//-/ } )

    #~~~~~~~~~~~~~~~~~~~~~~~~
    # Get the GEM output file
    #~~~~~~~~~~~~~~~~~~~~~~~~
    [[ -e GEM_OUTPUT ]] && rm -rf GEM_OUTPUT
    padded_year=${chunk_start_date_array[0]}
    padded_month=${chunk_start_date_array[1]}
    stored_file=${file_prefix}_${runid}_${padded_year}_m${padded_month}_tiled_gem
    access GEM_OUTPUT ${stored_file}

    [[ -e $(pwd)/GEM_OUTPUT_REBUILT ]] && rm -rf $(pwd)/GEM_OUTPUT_REBUILT
    mkdir -p GEM_OUTPUT_REBUILT

    # Get a listing of the output last_step directories, and process them concurrently
    last_step_dirs=$(find GEM_OUTPUT/ -maxdepth 1 -mindepth 1 -type d -exec basename "{}" \;)
    laststep_dir_nums=$( echo $last_step_dirs | wc -w )
    subdir_num=0
    for dirs in $last_step_dirs; do
        subdir_num=$((subdir_num + 1))
        ( rebuild_by_laststep_dirs $dirs GEM_OUTPUT $(pwd)/GEM_OUTPUT_REBUILT $laststep_dir_nums ) > "output_dir${subdir_num}.log" 2>&1 &
    done
    wait

    #~~~~~~~~~~~~~~~~~~~~~~~
    # Save the rebuilt data
    #~~~~~~~~~~~~~~~~~~~~~~~
    saved_rebuilt_file=${file_prefix}_${runid}_${padded_year}_m${padded_month}_gem
    save GEM_OUTPUT_REBUILT $saved_rebuilt_file
    #~~~~~~~~~~~~~~~~~~~~~~~
    # Delete the tiles files
    #~~~~~~~~~~~~~~~~~~~~~~~
    delete GEM_OUTPUT
done # chunk loop
