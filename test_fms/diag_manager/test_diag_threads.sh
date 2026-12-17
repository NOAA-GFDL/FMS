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

# Checks that send_data of whole fields from several OpenMP threads gives the same time means as one
# thread posting them, for the old diag_manager. Every thread posts the same field, so the threads
# update the same buffer and counts. Without OpenMP (or when the threads are not run in parallel) both runs
# use one thread, and the test only checks that the posts work.

# Set common test settings.
. ../test-lib.sh

output_dir

cat <<_EOF > diag_table
test_diag_threads
2 1 1 0 0 0
"thr_mean", 6, "hours", 1, "hours", "time"
"test_mod", "a3", "a3", "thr_mean", "all", .true., "none", 2
"test_mod", "b3", "b3", "thr_mean", "all", .true., "none", 2
"test_mod", "c2", "c2", "thr_mean", "all", .true., "none", 2
_EOF

export OMP_DYNAMIC=false
for nt in 1 4; do
  rm -rf threads_$nt ; mkdir threads_$nt
  cp diag_table threads_$nt/
  printf "&test_diag_threads_nml\n nthreads = $nt\n/\n" > threads_$nt/input.nml
done

test_expect_success "send_data of whole fields from one thread" '
  (cd threads_1 && mpirun -n 1 ../../test_diag_threads)
'
test_expect_success "send_data of whole fields from four threads" '
  (cd threads_4 && mpirun -n 1 ../../test_diag_threads)
'
test_expect_success "the means from four threads are those from one thread" '
  n=0
  for f in threads_1/thr_mean.nc*; do
    same_bytes $f threads_4/$(basename $f) || exit 1
    n=$((n+1))
  done
  test $n -ge 1
'
test_done
