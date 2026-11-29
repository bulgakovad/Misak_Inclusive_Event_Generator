#!/bin/csh -f
# Run on an allocated compute node. The optional argument limits concurrent ROOT jobs.
# LUND_OUTPUT_BASE and LUND_LOG_DIR can override the two output directories.

if ($#argv > 0) then
  if ("$argv[1]" == "--worker") then
    set job = "$argv[2]"
    set output_dir = "$argv[3]"
    set job_prefix = "$argv[4]/job_${job}"
    set log_file = "${job_prefix}.log"
    env ROOT_INCLUDE_PATH="$cwd" LUND_OUTPUT_DIR="$output_dir" \
      LUND_MONITOR_PATH="${job_prefix}.root" \
      root -l -b -n -q "generate_lund_events.C($job)" >& "$log_file"
    if ($status != 0) exit 1
    grep -Fqx "LUND job $job complete." "$log_file"
    if ($status != 0) exit 1
    touch "${job_prefix}.ok"
    exit $status
  endif
endif

set concurrent = 4
if ($#argv > 1) then
  echo "Usage: csh run_lund_jobs.csh [concurrent jobs, 1-20]"
  exit 2
endif
if ($#argv == 1) then
  switch ("$argv[1]")
    case [1-9]:
    case 1[0-9]:
    case 20:
      set concurrent = "$argv[1]"
      breaksw
    default:
      echo "Concurrent jobs must be an integer from 1 to 20."
      exit 2
  endsw
endif

set script_dir = "."
if ("$0" =~ */*) set script_dir = "$0:h"
set script_name = "$0:t"
cd "$script_dir"
if ($status != 0) exit 1
set launcher = "$cwd/$script_name"
which root >& /dev/null
if ($status != 0) then
  echo "Load ROOT before starting the LUND jobs."
  exit 1
endif
set table = cross_section_data/my_rgk_6.395GeV_table.dat
if (! -r "$table") then
  echo "Cannot read $table from $cwd."
  exit 1
endif

set base = /home/bulgakov/volat/lund_files/inclusive_EG_lund/rgk_6_395GeV
if ($?LUND_OUTPUT_BASE) then
  set base = "$LUND_OUTPUT_BASE"
endif
set log_dir = /scratch/bulgakov
if ($?LUND_LOG_DIR) then
  set log_dir = "$LUND_LOG_DIR"
endif
mkdir -p -- "$base" "$log_dir"
if ($status != 0) exit 1
pushd "$base" > /dev/null
if ($status != 0) exit 1
set output_dir = "$cwd"
set existing = `find . -maxdepth 1 -name 'out*.lund' -print -quit | wc -l`
popd > /dev/null
if ($status != 0) exit 1
if ($existing > 0) then
  echo "LUND files already exist in $output_dir. Move them before starting a new run."
  exit 1
endif
pushd "$log_dir" > /dev/null
if ($status != 0) exit 1
set batch_name = `mktemp -d rgk_6_395GeV_XXXXXXXX`
if ("$batch_name" == "") exit 1
set job_log_dir = "$cwd/$batch_name"
popd > /dev/null
if ($status != 0) exit 1
echo "Running 20 jobs, up to $concurrent at a time."
echo "LUND files: $output_dir"
echo "Job logs and ROOT monitoring files: $job_log_dir"

@ job = 0
@ active = 0
while ($job < 20)
  csh -f "$launcher" --worker "$job" "$output_dir" "$job_log_dir" &
  @ job++
  @ active++
  if ($active == $concurrent) then
    wait
    @ active = 0
  endif
end
wait

@ job = 0
@ failures = 0
while ($job < 20)
  if (! -f "$job_log_dir/job_${job}.ok") then
    echo "Job $job failed. See $job_log_dir/job_${job}.log"
    @ failures++
  endif
  @ job++
end
if ($failures > 0) exit 1
echo "All 20 jobs completed. Output is in $output_dir"
