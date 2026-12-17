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
# the host, for the modern (yaml) diag_manager, and that unmasked time-average data containing the
# missing value fail in both paths, for time means, sums, rms, powers, diurnal means, maxima, minima and
# instantaneous values, also of fields with a mask that changes with time. Some of the fields are only on
# the host, so that send_data has to copy them to the device. Without an OpenMP device both runs use the
# host. It also checks that on_device is ignored when OpenMP target regions run on the host
# (OMP_TARGET_OFFLOAD=disabled).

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

if [ -z "${parser_skip}" ]; then
output_dir

# Block style only: the FMS yaml parser does not handle flow mappings ({...}).
cat <<_EOF > diag_table.yaml
title: test_modern_diag_on_device
base_date: 2 1 1 0 0 0
diag_files:
- file_name: dev_mean
  time_units: hours
  unlimdim: time
  freq: 6 hours
  varlist:
  - module: test_mod
    var_name: t3
    reduction: average
    kind: r4
  - module: test_mod
    var_name: u3
    reduction: average
    kind: r4
  - module: test_mod
    var_name: t2
    reduction: average
    kind: r8
  - module: test_mod
    var_name: u2
    reduction: average
    kind: r4
  - module: test_mod
    var_name: f4
    reduction: average
    kind: r4
  - module: test_mod
    var_name: static
    reduction: none
    kind: r4
  - module: test_mod
    var_name: h3
    reduction: average
    kind: r8
  - module: test_mod
    var_name: h2
    reduction: average
    kind: r8
  - module: test_mod
    var_name: l3
    reduction: average
    kind: r8
  - module: test_mod
    var_name: l2
    reduction: average
    kind: r8
- file_name: dev_inst
  time_units: hours
  unlimdim: time
  freq: 6 hours
  varlist:
  - module: test_mod
    var_name: t3
    reduction: none
    kind: r8
  - module: test_mod
    var_name: u3
    reduction: none
    kind: r4
  - module: test_mod
    var_name: t2
    reduction: none
    kind: r4
  - module: test_mod
    var_name: f4
    reduction: none
    kind: r4
  - module: test_mod
    var_name: h3
    reduction: none
    kind: r8
  - module: test_mod
    var_name: l2
    reduction: none
    kind: r8
- file_name: dev_max
  time_units: hours
  unlimdim: time
  freq: 6 hours
  varlist:
  - module: test_mod
    var_name: t3
    reduction: max
    kind: r8
  - module: test_mod
    var_name: u3
    reduction: max
    kind: r4
  - module: test_mod
    var_name: t2
    reduction: max
    kind: r8
  - module: test_mod
    var_name: f4
    reduction: max
    kind: r4
  - module: test_mod
    var_name: h3
    reduction: max
    kind: r8
  - module: test_mod
    var_name: h2
    reduction: max
    kind: r8
  - module: test_mod
    var_name: l3
    reduction: max
    kind: r8
  - module: test_mod
    var_name: l2
    reduction: max
    kind: r8
- file_name: dev_min
  time_units: hours
  unlimdim: time
  freq: 6 hours
  varlist:
  - module: test_mod
    var_name: t3
    reduction: min
    kind: r8
  - module: test_mod
    var_name: u2
    reduction: min
    kind: r4
  - module: test_mod
    var_name: t2
    reduction: min
    kind: r4
  - module: test_mod
    var_name: f4
    reduction: min
    kind: r4
  - module: test_mod
    var_name: h3
    reduction: min
    kind: r8
  - module: test_mod
    var_name: h2
    reduction: min
    kind: r8
  - module: test_mod
    var_name: l3
    reduction: min
    kind: r8
  - module: test_mod
    var_name: l2
    reduction: min
    kind: r8
_EOF

# Adds a file with fields (name:kind) of one reduction to diag_table.yaml. The fourth argument is the region of the
# file ("x1 x2 y1 y2"), the fifth the range in z of the fields ("z1 z2"). Both are optional.
add_file () {
  printf -- "- file_name: $1\n  time_units: hours\n  unlimdim: time\n  freq: 6 hours\n" >> diag_table.yaml
  if [ -n "$4" ]; then
    printf -- "  sub_region:\n  - grid_type: latlon\n" >> diag_table.yaml
    x1=${4%% *} ; r=${4#* } ; x2=${r%% *} ; r=${r#* } ; y1=${r%% *} ; y2=${r#* }
    printf -- "    corner1: $x1. $y1.\n    corner2: $x2. $y1.\n    corner3: $x2. $y2.\n    corner4: $x1. $y2.\n" \
      >> diag_table.yaml
  fi
  printf -- "  varlist:\n" >> diag_table.yaml
  for fk in $3; do
    printf -- "  - module: test_mod\n    var_name: ${fk%%:*}\n    reduction: $2\n    kind: ${fk#*:}\n" \
      >> diag_table.yaml
    if [ -n "$5" ]; then printf -- "    zbounds: ${5% *}. ${5#* }.\n" >> diag_table.yaml ; fi
  done
}

# Sums, rms, powers and diurnal means (4 samples a day) of the same fields
fields="t3:r8 u3:r4 t2:r8 u2:r4 f4:r4 h3:r8 h2:r8 l3:r8 l2:r8"
add_file dev_sum sum "$fields"
add_file dev_rms rms "$fields"
add_file dev_pow pow3 "$fields"
add_file dev_diur diurnal4 "$fields"

# Fields with a mask that changes with time (mask_variant), which have a weight for every point
fields="v3:r8 v2:r4"
for red in average sum rms pow3 diurnal4 max min none; do
  add_file dev_v$red $red "$fields"
done

# Regional output (reg: a region on every PE; rz: a region and some levels, which not all PEs are in; zb: some levels
# only), of all reductions
for red in average sum rms pow3 diurnal4 max min none; do
  add_file dev_reg_$red $red "t3:r8 u3:r4 f4:r4 h3:r8 l3:r8 t2:r8 u2:r4 h2:r8 l2:r8" "5 25 5 20"
  add_file dev_rz_$red $red "t3:r8 u3:r4 f4:r4 h3:r8 l3:r8" "10 30 3 12" "2 3"
  add_file dev_zb_$red $red "t3:r8 u3:r4 f4:r4 h3:r8 l3:r8 v3:r8" "" "1 2"
done

# Room for all the files and fields, and the axes of all the regions
sizes=" max_files = 200\n max_output_fields = 1000\n max_axes = 500\n max_num_axis_sets = 500\n"

for mode in host device host_miss device_miss host_nodev device_nodev host_np4 device_np4; do
  rm -rf $mode ; mkdir $mode
  cp diag_table.yaml $mode/
  case $mode in device*) dev=.true. ;; *) dev=.false. ;; esac
  case $mode in *_miss) miss=.true. ;; *) miss=.false. ;; esac
  printf "&test_diag_on_device_nml\n on_device = $dev\n f4_missing = .false.\n u2_missing = $miss\n/\n" > $mode/input.nml
  printf "&diag_manager_nml\n use_modern_diag = .true.\n$sizes/\n" >> $mode/input.nml
done

test_expect_success "modern send_data from the host" '
  (cd host && mpirun -n 1 ../../test_diag_on_device)
'
test_expect_success "modern send_data from the device" '
  (cd device && mpirun -n 1 ../../test_diag_on_device)
'
test_expect_success "modern device and host output are identical" '
  n=0
  for f in host/dev_*.nc*; do
    same_nc $f device/$(basename $f) || exit 1
    n=$((n+1))
  done
  test $n -ge 40
'
test_expect_success "modern send_data from the host, 4 PEs" '
  (cd host_np4 && mpirun -n 4 ../../test_diag_on_device)
'
test_expect_success "modern send_data from the device, 4 PEs" '
  (cd device_np4 && mpirun -n 4 ../../test_diag_on_device)
'
test_expect_success "modern device and host output are identical, 4 PEs" '
  n=0
  for f in host_np4/dev_*.nc*; do
    same_nc $f device_np4/$(basename $f) || exit 1
    n=$((n+1))
  done
  test $n -ge 60
'
test_expect_failure "modern host post of unmasked data with a missing value" '
  (cd host_miss && mpirun -n 1 ../../test_diag_on_device)
'
test_expect_failure "modern device post of unmasked data with a missing value" '
  (cd device_miss && mpirun -n 1 ../../test_diag_on_device)
'

# Posts that a post from the device does not support (they are buffered) are fatal with on_device, and work from the
# host. neg_case NAME 'program namelist settings' ['host output that means there is nothing to check']. Without an
# OpenMP device on_device is ignored, and there is nothing to check.
neg_case () {
  for mode in host device; do
    d=neg_$1_$mode
    rm -rf $d ; mkdir $d
    printf "title: test_modern_diag_on_device\nbase_date: 2 1 1 0 0 0\ndiag_files:\n" > $d/diag_table.yaml
    printf -- "- file_name: neg_mean\n  time_units: hours\n  unlimdim: time\n  freq: 6 hours\n  varlist:\n" \
      >> $d/diag_table.yaml
    for fk in f4:r4 t2:r8; do
      printf "  - module: test_mod\n    var_name: ${fk%%:*}\n    reduction: average\n    kind: ${fk#*:}\n" \
        >> $d/diag_table.yaml
    done
    if test $mode = device ; then dev=.true. ; else dev=.false. ; fi
    printf "&test_diag_on_device_nml\n on_device = $dev\n f4_missing = .false.\n $2\n/\n" > $d/input.nml
    printf "&diag_manager_nml\n use_modern_diag = .true.\n/\n" >> $d/input.nml
  done
  (cd neg_$1_host && mpirun -n 1 ../../test_diag_on_device > out.txt 2>&1) || return 1
  if grep -q "OpenMP devices: 0" neg_$1_host/out.txt ; then return 0 ; fi
  if test -n "$3" && grep -q "$3" neg_$1_host/out.txt ; then return 0 ; fi
  if (cd neg_$1_device && mpirun -n 1 ../../test_diag_on_device > out.txt 2>&1) ; then return 1 ; fi
  grep -q "A post from the device cannot be buffered" neg_$1_device/out.txt
}

test_expect_success "modern posts from OpenMP threads are fatal on the device" '
  export OMP_DYNAMIC=false
  neg_case threads "post_threads = .true." "threads in the region: 1"
'
test_expect_success "modern posts in blocks are fatal on the device" '
  neg_case blocks "post_block = .true."
'
test_expect_success "modern posts with multiple_send_data are fatal on the device" '
  neg_case multiple "multiple_send = .true."
'

export OMP_TARGET_OFFLOAD=disabled
test_expect_success "modern send_data from the host, target regions on the host" '
  (cd host_nodev && mpirun -n 1 ../../test_diag_on_device)
'
test_expect_success "modern send_data with on_device, target regions on the host" '
  (cd device_nodev && mpirun -n 1 ../../test_diag_on_device)
'
unset OMP_TARGET_OFFLOAD
test_expect_success "modern output with on_device ignored is identical to host output" '
  n=0
  for f in host_nodev/dev_*.nc*; do
    same_nc $f device_nodev/$(basename $f) || exit 1
    n=$((n+1))
  done
  test $n -ge 40
'
fi
test_done
