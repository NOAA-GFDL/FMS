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

# This is an automake file for the test_fms/diag_manager directory of the FMS
# package.
# uramirez, Ed Hartnett

# Find the needed mod and .inc files.
AM_CPPFLAGS = -I$(top_srcdir)/include  -I$(top_srcdir)/diag_manager/include -I$(MODDIR)

# Link to the FMS library.
LDADD = $(top_builddir)/libFMS/libFMS.la

# Build this test program.
check_PROGRAMS = test_diag_manager test_diag_manager_time \
 test_diag_yaml test_diag_ocean test_modern_diag test_diag_buffer test_flush_nc_file\
 test_flexible_time test_diag_update_buffer test_reduction_methods check_time_none \
 check_time_min check_time_max check_time_sum check_time_avg test_diag_diurnal check_time_diurnal \
 check_time_pow check_time_rms check_subregional test_cell_measures test_var_masks \
 check_var_masks test_multiple_send_data test_diag_out_yaml test_output_every_freq \
 test_dm_weights test_prepend_date test_ens_runs test_diag_multi_file test_diag_attribute_add \
 check_new_file_freq test_zbounds_limits test_multiple_zbounds test_diag_generalized_indices check_diag_generalized_indices \
 test_wildcard_filename \
 test_diag_on_device test_diag_threads

# This is the source code for the test.
test_output_every_freq_SOURCES = test_output_every_freq.F90
test_dm_weights_SOURCES = test_dm_weights.F90
test_diag_manager_SOURCES = test_diag_manager.F90
test_diag_manager_time_SOURCES = test_diag_manager_time.F90
test_diag_update_buffer_SOURCES= test_diag_update_buffer.F90
test_diag_yaml_SOURCES = test_diag_yaml.F90
test_diag_ocean_SOURCES = test_diag_ocean.F90
test_modern_diag_SOURCES = test_modern_diag.F90
test_diag_buffer_SOURCES= test_diag_buffer.F90
test_flexible_time_SOURCES = test_flexible_time.F90
test_flush_nc_file_SOURCES = test_flush_nc_file.F90
test_diag_out_yaml_SOURCES = test_diag_out_yaml.F90
test_reduction_methods_SOURCES = testing_utils.F90 test_reduction_methods.F90
test_diag_diurnal_SOURCES = testing_utils.F90 test_diag_diurnal.F90
check_time_none_SOURCES = testing_utils.F90 check_time_none.F90
check_time_min_SOURCES = testing_utils.F90 check_time_min.F90
check_time_max_SOURCES = testing_utils.F90 check_time_max.F90
check_time_sum_SOURCES = testing_utils.F90 check_time_sum.F90
check_time_avg_SOURCES = testing_utils.F90 check_time_avg.F90
check_time_diurnal_SOURCES = testing_utils.F90 check_time_diurnal.F90
check_time_pow_SOURCES = testing_utils.F90 check_time_pow.F90
check_time_rms_SOURCES = testing_utils.F90 check_time_rms.F90
test_cell_measures_SOURCES = test_cell_measures.F90
check_subregional_SOURCES = check_subregional.F90
test_var_masks_SOURCES = test_var_masks.F90
check_var_masks_SOURCES = check_var_masks.F90
test_multiple_send_data_SOURCES = test_multiple_send_data.F90
test_prepend_date_SOURCES = test_prepend_date.F90
test_diag_multi_file_SOURCES = test_diag_multi_file.F90
test_ens_runs_SOURCES = test_ens_runs.F90
test_diag_attribute_add_SOURCES = test_diag_attribute_add.F90
check_new_file_freq_SOURCES = check_new_file_freq.F90
test_zbounds_limits_SOURCES = test_zbounds_limits.F90
test_multiple_zbounds_SOURCES = test_multiple_zbounds.F90
test_diag_generalized_indices_SOURCES = testing_utils.F90 test_diag_generalized_indices.F90
check_diag_generalized_indices_SOURCES = testing_utils.F90 check_diag_generalized_indices.F90
test_wildcard_filename_SOURCES = test_wildcard_filename.F90
test_diag_on_device_SOURCES = test_diag_on_device.F90
test_diag_threads_SOURCES = test_diag_threads.F90

TEST_EXTENSIONS = .sh
SH_LOG_DRIVER = env AM_TAP_AWK='$(AWK)' $(SHELL) \
                  $(abs_top_srcdir)/test_fms/tap-driver.sh

# Run the test.
TESTS = test_diag_manager2.sh test_time_none.sh test_time_min.sh test_time_max.sh test_time_sum.sh \
        test_time_avg.sh test_time_pow.sh test_time_rms.sh test_time_diurnal.sh test_cell_measures.sh \
        test_subregional.sh test_var_masks.sh test_multiple_send_data.sh test_output_every_freq.sh \
        test_dm_weights.sh test_flush_nc_file.sh test_prepend_date.sh test_ens_runs.sh test_diag_multi_file.sh \
        test_diag_attribute_add.sh test_time_none_netcdf4.sh test_zbounds_limits.sh test_multiple_zbounds.sh \
        test_wildcard_filename.sh \
        test_diag_on_device.sh test_diag_threads.sh test_modern_diag_on_device.sh

testing_utils.mod: testing_utils.$(OBJEXT)

# Copy over other needed files to the srcdir
EXTRA_DIST = test_diag_manager2.sh check_crashes.sh test_time_none.sh test_time_min.sh test_time_max.sh \
             test_time_sum.sh test_time_avg.sh test_time_pow.sh test_time_rms.sh test_time_diurnal.sh \
             test_cell_measures.sh test_subregional.sh test_var_masks.sh test_multiple_send_data.sh \
             test_flush_nc_file.sh test_dm_weights.sh test_output_every_freq.sh test_prepend_date.sh \
             test_ens_runs.sh test_diag_multi_file.sh test_diag_attribute_add.sh test_time_none_netcdf4.sh \
             test_zbounds_limits.sh test_multiple_zbounds.sh test_wildcard_filename.sh \
             test_diag_on_device.sh test_diag_threads.sh test_modern_diag_on_device.sh

if USING_YAML
  parser_skip=""
else
  parser_skip="skip"
endif

if SKIP_NCDUMP_CHECKS
  ncdump_skip="skip"
else
  ncdump_skip=""
endif

if SKIP_PARALLEL_TEST
  parallel_skip="skip"
else
  parallel_skip=""
endif

TESTS_ENVIRONMENT = ncdump_skip=${ncdump_skip} parallel_skip=${parallel_skip} parser_skip=${parser_skip}
CLEANFILES = *.yaml input.nml *.nc *.out diag_table* *-files/* *.dpi *.spi *.dyn *.spl *.mod

# Some tests run in sub-directories of their *-files directory, which CLEANFILES does not remove
clean-local:
	-rm -rf *-files/*

