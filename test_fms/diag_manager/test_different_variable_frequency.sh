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

# Set common test settings.
. ../test-lib.sh

if [ -z "${parser_skip}" ]; then
# create and enter directory for in/output files
output_dir

cat <<_EOF > diag_table.yaml
title: test_diff_var_freq
base_date: 2 1 1 0 0 0
diag_files:
- file_name: test_diff_var_freq%4yr%2mo%2dy%2hr
  freq: 1 hours
  time_units: hours
  unlimdim: time
  new_file_freq: 1 hours
  module: atmos
  reduction: none
  kind: r4
  varlist:
  - var_name: ua
  - var_name: va
_EOF

# remove any existing files that would result in false passes during checks
rm -f *.nc

my_test_count=1
printf "&diag_manager_nml \n use_modern_diag=.true. \n/" | cat > input.nml
test_expect_success "Testing files that have variables that send data at different frequencies with reduction=none(test $my_test_count)" '
  mpirun -n 1 ../test_different_variable_frequency
'

cat <<_EOF > diag_table.yaml
title: test_diff_var_freq
base_date: 2 1 1 0 0 0
diag_files:
- file_name: test_diff_var_freq%4yr%2mo%2dy%2hr
  freq: 1 hours
  time_units: hours
  unlimdim: time
  new_file_freq: 1 hours
  module: atmos
  reduction: average
  kind: r4
  varlist:
  - var_name: ua
  - var_name: va
  - var_name: sa
_EOF

rm -f *.nc
my_test_count=2
cat <<_EOF > input.nml
&diag_manager_nml 
 use_modern_diag=.true. 
/

&test_different_variable_frequency_nml
 test_case = 2
/
_EOF
test_expect_success "Testing files that have variables that send data at different frequencies with reduction=average(test $my_test_count)" '
  mpirun -n 1 ../test_different_variable_frequency
'
fi
test_done
