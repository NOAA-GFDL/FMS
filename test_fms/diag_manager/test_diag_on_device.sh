#!/bin/sh

#***********************************************************************
#*                             Apache License 2.0
#*
#* This file is part of the GFDL Flexible Modeling System (FMS).
#*
#* Licensed under the Apache License, Version 2.0 (the "License");
#* you may not use this file except in compliance with the License.
#* You may obtain a copy of the License at
#*
#*     http://www.apache.org/licenses/LICENSE-2.0
#*
#* FMS is distributed in the hope that it will be useful, but WITHOUT
#* WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied;
#* without even the implied warranty of MERCHANTABILITY or FITNESS FOR A
#* PARTICULAR PURPOSE. See the License for the specific language
#* governing permissions and limitations under the License.
#***********************************************************************

# Checks that send_data with on_device=.true. gives the same output as posting the same data from
# the host, for the old diag_manager, for time means, sums, rms, powers, diurnal means, maxima, minima and
# instantaneous values, with valid ranges and with masks on fields without a missing value (the warnings
# have to be the same, and fatal if the host's are), with output regions, reduced k ranges and masks that change with
# time (regional output of those is fatal on the host and on the device). Some of the fields are only on the host,
# so that send_data has to copy them to the device. Without an OpenMP device both runs use the host. It also checks that on_device
# is ignored when OpenMP target regions run on the host (OMP_TARGET_OFFLOAD=disabled).

# Set common test settings.
. ../test-lib.sh

# Compares two output files. The files of a regional output have the data of their sub region axes from
# memory that write_axis_meta_data does not set (the values vary from run to run, with the host's too), so
# for these the comparison leaves the data of those axes out. The others are compared byte by byte.
same_nc () {
  case $1 in
    *_reg_*|*_rz_*|*_zb_*)
      for f in "$1" "$2"; do
        ncdump -p 9,17 "$f" | awk '/^ [a-z_0-9]*_sub[0-9]+ = / {skip=1}
          skip {if ($0 ~ /;[ ]*$/) skip=0; next} {print}' \
          > "$(dirname "$f")/dump_$(basename "$f")" || return 1
      done
      same_bytes "$(dirname "$1")/dump_$(basename "$1")" "$(dirname "$2")/dump_$(basename "$2")" ;;
    *) same_bytes "$1" "$2" ;;
  esac
}

output_dir

cat <<_EOF > diag_table
test_diag_on_device
2 1 1 0 0 0
"dev_mean", 6, "hours", 1, "hours", "time"
"dev_inst", 6, "hours", 1, "hours", "time"
"dev_max", 6, "hours", 1, "hours", "time"
"dev_min", 6, "hours", 1, "hours", "time"
"dev_sum", 6, "hours", 1, "hours", "time"
"dev_rms", 6, "hours", 1, "hours", "time"
"dev_pow", 6, "hours", 1, "hours", "time"
"dev_diur", 1, "days", 1, "hours", "time"
"test_mod", "t3", "t3", "dev_mean", "all", .true., "none", 2
"test_mod", "u3", "u3", "dev_mean", "all", .true., "none", 2
"test_mod", "t2", "t2", "dev_mean", "all", .true., "none", 2
"test_mod", "u2", "u2", "dev_mean", "all", .true., "none", 2
"test_mod", "f4", "f4", "dev_mean", "all", .true., "none", 2
"test_mod", "static", "static", "dev_mean", "all", .false., "none", 2
"test_mod", "h3", "h3", "dev_mean", "all", .true., "none", 2
"test_mod", "h2", "h2", "dev_mean", "all", .true., "none", 2
"test_mod", "l3", "l3", "dev_mean", "all", .true., "none", 2
"test_mod", "l2", "l2", "dev_mean", "all", .true., "none", 2
"test_mod", "t3", "t3", "dev_inst", "all", .false., "none", 2
"test_mod", "u3", "u3", "dev_inst", "all", .false., "none", 2
"test_mod", "t2", "t2", "dev_inst", "all", .false., "none", 2
"test_mod", "f4", "f4", "dev_inst", "all", .false., "none", 2
"test_mod", "h3", "h3", "dev_inst", "all", .false., "none", 2
"test_mod", "l2", "l2", "dev_inst", "all", .false., "none", 2
"test_mod", "t3", "t3", "dev_max", "all", "max", "none", 2
"test_mod", "u3", "u3", "dev_max", "all", "max", "none", 2
"test_mod", "t2", "t2", "dev_max", "all", "max", "none", 2
"test_mod", "f4", "f4", "dev_max", "all", "max", "none", 2
"test_mod", "h3", "h3", "dev_max", "all", "max", "none", 2
"test_mod", "h2", "h2", "dev_max", "all", "max", "none", 2
"test_mod", "l3", "l3", "dev_max", "all", "max", "none", 2
"test_mod", "l2", "l2", "dev_max", "all", "max", "none", 2
"test_mod", "t3", "t3", "dev_min", "all", "min", "none", 2
"test_mod", "u2", "u2", "dev_min", "all", "min", "none", 2
"test_mod", "t2", "t2", "dev_min", "all", "min", "none", 2
"test_mod", "f4", "f4", "dev_min", "all", "min", "none", 2
"test_mod", "h3", "h3", "dev_min", "all", "min", "none", 2
"test_mod", "h2", "h2", "dev_min", "all", "min", "none", 2
"test_mod", "l3", "l3", "dev_min", "all", "min", "none", 2
"test_mod", "l2", "l2", "dev_min", "all", "min", "none", 2
_EOF

# Sums, rms, powers and diurnal means of all kinds of fields (the diurnal ones have 4 samples a day). l3 has
# values equal to the missing value under its mask, whose square (rms) and cube (pow3) do not fit in a default r4 real.
# The output names of these fields are longer than their names (t3_out): init_output_field reads the last 3
# characters of the output name of a field with a "sum" method, out of bounds if it has less than 3.
all_fields="t3 u3 t2 u2 f4 h3 h2 l3 l2"
for spec in dev_sum:sum:"$all_fields" dev_rms:rms:"t3 u3 t2 u2 f4 h3 h2 l2" dev_pow:pow3:"t3 u3 t2 u2 f4 h3 h2 l2" \
            dev_diur:diurnal4:"$all_fields"; do
  file=${spec%%:*} ; rest=${spec#*:} ; method=${rest%%:*} ; fields=${rest#*:}
  for f in $fields; do
    echo "\"test_mod\", \"$f\", \"${f}_out\", \"$file\", \"all\", \"$method\", \"none\", 2" >> diag_table
  done
done

# Fields with a valid range that the data are partly outside of (g3, g2, w3), fields with a mask but no missing
# value (w3, w2), and fields with a mask that changes with time (v3, v2), in every file.
for spec in dev_mean:.true. dev_inst:.false. dev_max:'"max"' dev_min:'"min"' dev_sum:'"sum"' dev_rms:'"rms"' \
            dev_pow:'"pow3"' dev_diur:'"diurnal4"'; do
  file=${spec%%:*} ; method=${spec#*:}
  for f in g3 g2 w3 w2 v3 v2; do
    echo "\"test_mod\", \"$f\", \"${f}_out\", \"$file\", \"all\", $method, \"none\", 2" >> diag_table
  done
done

# Regional output (reg: a region on every PE; rz: a region and some levels, which not all PEs are in; zb: some levels
# only, the reduced k range) for every time method. l3 is not squared or raised to a power, as its values are too large.
for reg in "reg:5 25 5 20 -1 -1:t3 u3 f4 h3 l3 w3 t2 u2 h2 l2 w2" "rz:10 30 3 12 2 3:t3 u3 f4 h3 l3 w3" \
           "zb:-1 -1 -1 -1 1 2:t3 u3 f4 h3 l3 w3 v3"; do
  name=${reg%%:*} ; rest=${reg#*:} ; region=${rest%%:*} ; fields=${rest#*:}
  for m in mean:.true. sum:'"sum"' max:'"max"' min:'"min"' inst:.false. rms:'"rms"' pow:'"pow3"' diur:'"diurnal4"'; do
    kind=${m%%:*} ; method=${m#*:} ; file=dev_${name}_${kind}
    if test $kind = diur ; then echo "\"$file\", 1, \"days\", 1, \"hours\", \"time\"" >> diag_table
    else echo "\"$file\", 6, \"hours\", 1, \"hours\", \"time\"" >> diag_table ; fi
    for f in $fields; do
      if test $f = l3 && { test $kind = pow || test $kind = rms ; } ; then continue ; fi
      echo "\"test_mod\", \"$f\", \"${f}_out\", \"$file\", \"all\", $method, \"$region\", 2" >> diag_table
    done
  done
done

# Room for all the files and fields, and the axes of all the regions
sizes=" max_files = 200\n max_output_fields = 1000\n max_axes = 500\n max_num_axis_sets = 500\n"

for mode in host device host_nodev device_nodev host_np4 device_np4; do
  rm -rf $mode ; mkdir $mode
  cp diag_table $mode/
  case $mode in device*) dev=.true. ;; *) dev=.false. ;; esac
  printf "&test_diag_on_device_nml\n on_device = $dev\n/\n&diag_manager_nml\n$sizes/\n" > $mode/input.nml
done

test_expect_success "send_data from the host" '
  (cd host && mpirun -n 1 ../../test_diag_on_device)
'
test_expect_success "send_data from the device" '
  (cd device && mpirun -n 1 ../../test_diag_on_device)
'
test_expect_success "device and host output are identical" '
  n=0
  for f in host/dev_*.nc*; do
    same_nc $f device/$(basename $f) || exit 1
    n=$((n+1))
  done
  test $n -ge 8
'
test_expect_success "send_data from the host, 4 PEs" '
  (cd host_np4 && mpirun -n 4 ../../test_diag_on_device)
'
test_expect_success "send_data from the device, 4 PEs" '
  (cd device_np4 && mpirun -n 4 ../../test_diag_on_device)
'
test_expect_success "device and host output are identical, 4 PEs" '
  n=0
  for f in host_np4/dev_*.nc*; do
    same_nc $f device_np4/$(basename $f) || exit 1
    n=$((n+1))
  done
  test $n -ge 100
  same_bytes host_np4/warnfile.000000.out device_np4/warnfile.000000.out
'
test_expect_success "device and host warnings are identical" '
  grep -q "is outside the range" host/warnfile.000000.out &&
  grep -q "Mask will be ignored" host/warnfile.000000.out &&
  same_bytes host/warnfile.000000.out device/warnfile.000000.out
'
test_expect_success "an out of range value is fatal on the device if the host is" '
  for mode in host device; do
    rm -rf fatal_$mode ; mkdir fatal_$mode
    cp diag_table fatal_$mode/
    if test $mode = device ; then dev=.true. ; else dev=.false. ; fi
    printf "&test_diag_on_device_nml\n on_device = $dev\n/\n&diag_manager_nml\n oor_warnings_fatal = .true.\n$sizes/\n" \
      > fatal_$mode/input.nml
    if (cd fatal_$mode && mpirun -n 1 ../../test_diag_on_device > out.txt 2>&1) ; then exit 1 ; fi
    grep -q "is outside the range" fatal_$mode/out.txt || exit 1
  done
  # The text of the message is the same
  for mode in host device; do
    grep -a "is outside the range" fatal_$mode/out.txt | head -1 > fatal_$mode/msg.txt
  done
  same_bytes fatal_host/msg.txt fatal_device/msg.txt
'

test_expect_success "regional output with a variable mask is fatal on the device if it is on the host" '
  for mode in host device; do
    rm -rf fatal_mv_$mode ; mkdir fatal_mv_$mode
    printf "test_diag_on_device\n2 1 1 0 0 0\n\"mv_reg\", 6, \"hours\", 1, \"hours\", \"time\"\n" > fatal_mv_$mode/diag_table
    echo "\"test_mod\", \"v3\", \"v3\", \"mv_reg\", \"all\", .true., \"5 25 5 20 -1 -1\", 2" >> fatal_mv_$mode/diag_table
    if test $mode = device ; then dev=.true. ; else dev=.false. ; fi
    printf "&test_diag_on_device_nml\n on_device = $dev\n/\n&diag_manager_nml\n$sizes/\n" > fatal_mv_$mode/input.nml
    if (cd fatal_mv_$mode && mpirun -n 1 ../../test_diag_on_device > out.txt 2>&1) ; then exit 1 ; fi
    grep -q "regional output NOT supported with mask_variant" fatal_mv_$mode/out.txt || exit 1
    grep -a "regional output NOT supported with mask_variant" fatal_mv_$mode/out.txt | head -1 > fatal_mv_$mode/msg.txt
  done
  same_bytes fatal_mv_host/msg.txt fatal_mv_device/msg.txt
'

# Posts that a post from the device does not support are fatal with on_device, and work from the host.
# neg_case NAME 'program namelist settings' 'diag_manager_nml settings' 'text of the message' ['host output that
# means there is nothing to check'] [host_may_fail]. Without an OpenMP device on_device is ignored, and there is
# nothing to check. host_may_fail is for a setting that makes the run from the host crash on some compilers (the
# refactored send), which is not what is tested here.
neg_case () {
  for mode in host device; do
    d=neg_$1_$mode
    rm -rf $d ; mkdir $d
    printf "test_diag_on_device\n2 1 1 0 0 0\n\"neg_mean\", 6, \"hours\", 1, \"hours\", \"time\"\n" > $d/diag_table
    for f in t3 f4; do
      echo "\"test_mod\", \"$f\", \"$f\", \"neg_mean\", \"all\", .true., \"none\", 2" >> $d/diag_table
    done
    if test $mode = device ; then dev=.true. ; else dev=.false. ; fi
    printf "&test_diag_on_device_nml\n on_device = $dev\n $2\n/\n&diag_manager_nml\n $3\n/\n" > $d/input.nml
  done
  if ! (cd neg_$1_host && mpirun -n 1 ../../test_diag_on_device > out.txt 2>&1) ; then
    echo "neg_case $1: the run from the host failed:" >&2
    tail -n 40 neg_$1_host/out.txt >&2
    test "$6" = host_may_fail || return 1
  fi
  if grep -q "OpenMP devices: 0" neg_$1_host/out.txt ; then return 0 ; fi
  if test -n "$5" && grep -q "$5" neg_$1_host/out.txt ; then return 0 ; fi
  if (cd neg_$1_device && mpirun -n 1 ../../test_diag_on_device > out.txt 2>&1) ; then return 1 ; fi
  grep -q "$4" neg_$1_device/out.txt
}

test_expect_success "use_refactored_send is fatal on the device" '
  neg_case refactored "" "use_refactored_send = .true." "use_refactored_send is not supported" "" host_may_fail
'
test_expect_success "debug_diag_manager is fatal on the device" '
  neg_case debug "" "debug_diag_manager = .true." "debug_diag_manager is not supported"
'
# Without OpenMP threads (no OpenMP, or regions that are not run in parallel) there is nothing to check
test_expect_success "posts from OpenMP threads are fatal on the device" '
  export OMP_DYNAMIC=false
  neg_case threads "post_threads = .true." "" "posts from OpenMP threads are not supported" \
    "threads in the region: 1"
'

export OMP_TARGET_OFFLOAD=disabled
test_expect_success "send_data from the host, target regions on the host" '
  (cd host_nodev && mpirun -n 1 ../../test_diag_on_device)
'
test_expect_success "send_data with on_device, target regions on the host" '
  (cd device_nodev && mpirun -n 1 ../../test_diag_on_device)
'
unset OMP_TARGET_OFFLOAD
test_expect_success "output with on_device ignored is identical to host output" '
  n=0
  for f in host_nodev/dev_*.nc*; do
    same_nc $f device_nodev/$(basename $f) || exit 1
    n=$((n+1))
  done
  test $n -ge 8
  same_bytes host_nodev/warnfile.000000.out device_nodev/warnfile.000000.out
'
test_done
