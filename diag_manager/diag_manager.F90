!***********************************************************************
!*                             Apache License 2.0
!*
!* This file is part of the GFDL Flexible Modeling System (FMS).
!*
!* Licensed under the Apache License, Version 2.0 (the "License");
!* you may not use this file except in compliance with the License.
!* You may obtain a copy of the License at
!*
!*     http://www.apache.org/licenses/LICENSE-2.0
!*
!* FMS is distributed in the hope that it will be useful, but WITHOUT
!* WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied;
!* without even the implied warranty of MERCHANTABILITY or FITNESS FOR A
!* PARTICULAR PURPOSE. See the License for the specific language
!* governing permissions and limitations under the License.
!***********************************************************************
!> @defgroup diag_manager_mod diag_manager_mod
!> @ingroup diag_manager
!! @brief diag_manager_mod is a set of simple calls for parallel diagnostics
!!   on distributed systems. It is geared toward the writing of data in netCDF
!!   format. See @ref diag_manager for diag table information.
!! @author Matt Harrison, Giang Nong, Seth Underwood
!!
!!   <TT>diag_manager_mod</TT> provides a convenient set of interfaces for
!!   writing data to disk.  It is built upon the parallel I/O interface of FMS
!!   code <TT>/shared/mpp/mpp_io.F90</TT>.
!!
!!   A single group of calls to the <TT>diag_manager_mod</TT> interfaces
!!   provides data to disk at any number of sampling and/or averaging intervals
!!   specified at run-time. Run-time specification of diagnostics are input
!!   through the diagnostics table.
!!
!!   <H4>Usage</H4>
!!   Use of <TT>diag_manager</TT> includes the following steps:
!!   <OL>
!!     <LI> Create diag_table as described in the @ref diag_table_mod
!!          documentation.</LI>
!!     <LI> Call @ref diag_manager_init to initialize
!!          diag_manager_mod.</LI>
!!     <LI> Call @ref register_diag_field to register the field to be
!!          output.
!!          <B>NOTE:</B> ALL fields in diag_table should be registered <I>BEFORE</I>
!!          the first send_data call</LI>
!!     <LI> Call @ref send_data to send data to output fields </LI>
!!     <LI> Call @ref diag_manager_end to exit diag_manager </LI>
!!   </OL>
!!
!!   <H4>Features</H4>
!!   Features of <TT>diag_manager_mod</TT>:
!!   <OL>
!!     <LI> Ability to output from 0D arrays (scalars) to 3D arrays.</LI>
!!     <LI> Ability to output time average of fields that have time dependent
!!          mask.</LI>
!!     <LI> Give optional warning if <TT>register_diag_field</TT> fails due to
!!          misspelled module name or field name.</LI>
!!     <LI> Check if a field is registered twice.</LI>
!!     <LI> Check for duplicate lines in diag_table. </LI>
!!     <LI> @ref diag_table_mod can contain fields
!!          that are NOT written to any files. The file name in diag_table of
!!          these fields is <TT>null</TT>.</LI>
!!     <LI> By default, a field is output in its global grid.  The user can now
!!          output a field in a specified region.  See
!!          @ref send_data for more details.</LI>
!!     <LI> To check if the diag table is set up correctly, user should set
!!          <TT>debug_diag_manager=.true.</TT> in diag_manager namelist, then
!!          the content of diag_table is printed in stdout.</LI>
!!     <LI> New optional format of file information in @ref diag_table_mod.
!!          It is possible to have just
!!          one file name and reuse it many times. A time string will be appended to
!!          the base file name each time a new file is opened. The time string can be
!!          any combination from year to second of current model time.
!!
!!          Here is an example file line: <BR />
!!          <PRE>"file2_yr_dy%1yr%3dy",2,"hours",1,"hours","Time", 10, "days", "1 1 7 0 0 0", 6, "hours"</PRE>
!!          <BR />
!!
!!          From left to right we have:
!!          <UL>
!!            <LI>file name</LI>
!!            <LI>output frequency</LI>
!!            <LI>output frequency unit</LI>
!!            <LI>Format (should always be 1)</LI>
!!            <LI>time axis unit</LI>
!!            <LI>time axis name</LI>
!!            <LI>frequency for creating new file</LI>
!!            <LI>unit for creating new file</LI>
!!            <LI>start time of the new file</LI>
!!            <LI>file duration</LI>
!!            <LI>file duration unit.</LI>
!!          </UL>
!!          The 'file duration', if absent, will be equal to frequency for creating a new file.
!!
!!          Thus, the above means: create a new file every 10 days, each file will last 6 hours
!!          from creation time, no files will
!!          be created before time "1 1 7 0 0 0".
!!
!!          In this example the string
!!          <TT>10, "days", "1 1 7 0 0 0", 6, "hours"</TT> is optional.
!!
!!          Keywords for the time string suffix is
!!          <TT>%xyr,%xmo,%xdy,%xhr,%xmi,%xsc</TT> where <TT>x</TT> is a
!!          mandatory 1 digit number specifying the width of field used in
!!          writing the string</LI>
!!     <LI> New time axis for time averaged fields.  Users can use a namelist option to handle the time value written
!!          to time axis for time averaged fields.
!!
!!          If <TT>mix_snapshot_average_fields=.true.</TT> then a time averaged file will have
!!          time values corresponding to
!!          ending time_bound e.g. January monthly average is labeled Feb01. Users can have
!!          both snapshot and averaged fields in
!!          one file.
!!
!!          If <TT>mix_snapshot_average_fields=.false.</TT> The time value written to time
!!          axis for time averaged fields is the
!!          middle on the averaging time. For example, January monthly mean will be written at Jan 16 not Feb 01 as
!!          before. However, to use this new feature users should <B>separate</B> snapshot
!!          fields and time averaged fields in
!!          <B>different</B> files or a fatal error will occur.
!!
!!          The namelist <B>default</B> value is <TT>mix_snapshot_average_fields=.false.</TT></LI>
!!     <LI> Time average, Root Mean Square, Max and Min, and diurnal. In addition to time average
!!     users can also get then Root Mean Square, Max or Min value
!!          during the same interval of time as time average. For this purpose, in the diag table users must replace
!!          <TT>.true.</TT> or <TT>.false.</TT> by <TT>rms</TT>, <TT>max</TT> or <TT>min</TT>.
!!           <B><I>Note:</I></B> Currently, max
!!          and min are not available for regional output.
!!
!!          A diurnal average or the average of an integer power can also be requested using
!!          <TT>diurnal##</TT> or <TT>pow##</TT> where
!!          <TT>##</TT> are the number of diurnal sections or integer power to average.</LI>
!!     <LI> <TT>standard_name</TT> is added as optional argument in @ref register_diag_field. </LI>
!!     <LI>When namelist variable <TT>debug_diag_manager = .true.</TT> array
!!         bounds are checked in @ref send_data.</LI>
!!     <LI>Coordinate attributes can be written in the output file if the
!!         argument "aux" is given in @ref diag_axis_mod#diag_axis_init . The
!!         corresponding fields (geolat/geolon) should also be written to the
!!         same file.</LI>
!!   </OL>

!> @file
!> @ingroup diag_manager_mod
!> @brief File for @ref diag_manager_mod

MODULE diag_manager_mod
use platform_mod
  ! <NAMELIST NAME="diag_manager_nml">
  !   <DATA NAME="append_pelist_name" TYPE="LOGICAL" DEFAULT=".FALSE.">
  !   </DATA>
  !   <DATA NAME="mix_snapshot_average_fields" TYPE="LOGICAL" DEFAULT=".FALSE.">
  !     Set to .TRUE. to allow both time average and instantaneous fields in the same output file.
  !   </DATA>
  !   <DATA NAME="max_files" TYPE="INTEGER" DEFULT="31">
  !   </DATA>
  !   <DATA NAME="max_output_fields" TYPE="INTEGER" DEFAULT="300">
  !   </DATA>
  !   <DATA NAME="max_input_fields" TYPE="INTEGER" DEFAULT="300">
  !   </DATA>
  !   <DATA NAME="max_axes" TYPE="INTEGER" DEFAULT="60">
  !   </DATA>
  !   <DATA NAME="do_diag_field_log" TYPE="LOGICAL" DEFAULT=".FALSE.">
  !   </DATA>
  !   <DATA NAME="write_bytes_in_files" TYPE="LOGICAL" DEFAULT=".FALSE.">
  !   </DATA>
  !   <DATA NAME="debug_diag_manager" TYPE="LOGICAL" DEFAULT=".FALSE.">
  !   </DATA>
  !   <DATA NAME="max_num_axis_sets" TYPE="INTEGER" DEFAULT="25">
  !   </DATA>
  !   <DATA NAME="use_cmor" TYPE="LOGICAL" DEFAULT=".FALSE.">
  !     Let the <TT>diag_manager</TT> know if the missing value (if supplied) should be overridden to be the
  !     CMOR standard value of -1.0e20.
  !   </DATA>
  !   <DATA NAME="issue_oor_warnings" TYPE="LOGICAL" DEFAULT=".TRUE.">
  !     If <TT>.TRUE.</TT>, then the <TT>diag_manager</TT> will check for values outside the
  !     valid range.  This range is defined in
  !     the model, and passed to the <TT>diag_manager_mod</TT> via the OPTIONAL variable range
  !     in the <TT>register_diag_field</TT>
  !     function.
  !   </DATA>
  !   <DATA NAME="oor_warnings_fatal" TYPE="LOGICAL" DEFAULT=".FALSE.">
  !     If <TT>.TRUE.</TT> then <TT>diag_manager_mod</TT> will issue a <TT>FATAL</TT> error
  !     if any values for the output field are
  !     outside the given range.
  !   </DATA>
  !   <DATA NAME="max_field_attributes" TYPE="INTEGER" DEFAULT="4">
  !     Maximum number of user definable attributes per field.
  !   </DATA>
  !   <DATA NAME="max_file_attributes" TYPE="INTEGER" DEFAULT="2">
  !     Maximum number of user definable global attributes per file.
  !   </DATA>
  !   <DATA NAME="prepend_date" TYPE="LOGICAL" DEFAULT=".TRUE.">
  !     If <TT>.TRUE.</TT> then prepend the file start date to the output file.  <TT>.TRUE.</TT>
  !     is only supported if the
  !      diag_manager_init routine is called with the optional time_init parameter.  Note:
  !      This was usually done by FRE after the
  !     model run.
  !   </DATA>
  !   <DATA NAME="wildcard_filename_prefix" TYPE="CHARACTER(len=16)" DEFAULT="'_'">
  !     String inserted immediately before the first substituted time field when using a wildcard (%)
  !     file name.
  !   </DATA>
  !   <DATA NAME="wildcard_filename_separator" TYPE="CHARACTER(len=16)" DEFAULT="'_'">
  !     String inserted between each subsequent substituted time field when using a wildcard (%)
  !     file name.
  !   </DATA>
  !   <DATA NAME="region_out_use_alt_value" TYPE="LOGICAL" DEFAULT=".TRUE.">
  !     Will determine which value to use when checking a regional output if the region is the full axis or a sub-axis.
  !     The values are defined as <TT>GLO_REG_VAL</TT> (-999) and <TT>GLO_REG_VAL_ALT</TT>
  !     (-1) in <TT>diag_data_mod</TT>.
  !   </DATA>
  ! </NAMELIST>

  USE time_manager_mod, ONLY: set_time, set_date, get_time, time_type, OPERATOR(>=), OPERATOR(>),&
       & OPERATOR(<), OPERATOR(==), OPERATOR(/=), OPERATOR(/), OPERATOR(+), ASSIGNMENT(=), get_date, &
       & get_ticks_per_second
  USE mpp_mod, ONLY: mpp_get_current_pelist, mpp_pe, mpp_npes, mpp_root_pe, mpp_sum

  USE mpp_mod, ONLY: input_nml_file, mpp_error

  USE fms_mod, ONLY: error_mesg, FATAL, WARNING, NOTE, stdout, stdlog, write_version_number,&
       & fms_error_handler, check_nml_error, lowercase
  USE diag_axis_mod, ONLY: diag_axis_init, get_axis_length, get_axis_num, get_domain2d, get_tile_count,&
       & diag_axis_add_attribute, axis_compatible_check, CENTER, NORTH, EAST, get_diag_axis_name
  USE diag_util_mod, ONLY: get_subfield_size, log_diag_field_info, update_bounds,&
       & check_out_of_bounds, check_bounds_are_exact_dynamic, check_bounds_are_exact_static,&
       & diag_time_inc, find_input_field, init_input_field, init_output_field,&
       & diag_data_out, write_static, get_date_dif, get_subfield_vert_size, sync_file_times,&
       & prepend_attribute, attribute_init, diag_util_init, field_log_separator, &
       & get_file_start_time
  USE diag_data_mod, ONLY: max_files, CMOR_MISSING_VALUE, DIAG_OTHER, DIAG_OCEAN, DIAG_ALL, EVERY_TIME,&
       & END_OF_RUN, DIAG_SECONDS, DIAG_MINUTES, DIAG_HOURS, DIAG_DAYS, DIAG_MONTHS, DIAG_YEARS, num_files,&
       & max_input_fields, max_output_fields, num_output_fields, EMPTY, FILL_VALUE, null_axis_id,&
       & MAX_VALUE, MIN_VALUE, get_base_time, get_base_year, get_base_month, get_base_day,&
       & get_base_hour, get_base_minute, get_base_second, global_descriptor, coord_type, files, input_fields,&
       & output_fields, Time_zero, append_pelist_name, mix_snapshot_average_fields,&
       & first_send_data_call, do_diag_field_log, write_bytes_in_file, debug_diag_manager,&
       & diag_log_unit, time_unit_list, pelist_name, max_axes, module_is_initialized, max_num_axis_sets,&
       & use_cmor, issue_oor_warnings, oor_warnings_fatal, oor_warning, pack_size,&
       & max_out_per_in_field, flush_nc_files, region_out_use_alt_value, max_field_attributes, output_field_type,&
       & max_file_attributes, max_axis_attributes, prepend_date, DIAG_FIELD_NOT_FOUND, diag_init_time, diag_data_init,&
       & use_refactored_send, &
       & use_modern_diag, use_clock_average, diag_null, pack_size_str, &
       & wildcard_filename_prefix, wildcard_filename_separator
  USE diag_data_mod, ONLY:  fileobj, fileobjU, fnum_for_domain, fileobjND
  USE diag_table_mod, ONLY: parse_diag_table
  USE diag_output_mod, ONLY: get_diag_global_att, set_diag_global_att
  USE diag_grid_mod, ONLY: diag_grid_init, diag_grid_end
  use fms_diag_object_mod, only:fms_diag_object

  USE constants_mod, ONLY: SECONDS_PER_DAY
  USE fms_diag_outfield_mod, ONLY: fmsDiagOutfieldIndex_type, fmsDiagOutfield_type
  USE fms_diag_fieldbuff_update_mod, ONLY: fieldbuff_update, fieldbuff_copy_missvals, &
   & fieldbuff_copy_fieldvals
  USE fms_string_utils_mod, ONLY: string

  USE netcdf, ONLY: NF90_INT, NF90_FLOAT, NF90_CHAR

!----------
!ug support
  use diag_axis_mod, only: DIAG_AXIS_2DDOMAIN
  use diag_axis_mod, only: DIAG_AXIS_UGDOMAIN
!----------

  IMPLICIT NONE

  PRIVATE
  PUBLIC :: diag_manager_init, send_data, send_tile_averaged_data, diag_manager_end,&
       & register_diag_field, register_static_field, diag_axis_init, get_base_time, get_base_date,&
       & need_data, DIAG_ALL, DIAG_OCEAN, DIAG_OTHER, get_date_dif, DIAG_SECONDS,&
       & DIAG_MINUTES, DIAG_HOURS, DIAG_DAYS, DIAG_MONTHS, DIAG_YEARS, get_diag_global_att,&
       & set_diag_global_att, diag_field_add_attribute, diag_field_add_cell_measures,&
       & get_diag_field_id, diag_axis_add_attribute, CMOR_MISSING_VALUE, null_axis_id
  PUBLIC :: CENTER, NORTH, EAST !< Used for diag_axis_init
  ! Public interfaces from diag_grid_mod
  PUBLIC :: diag_grid_init, diag_grid_end
  PUBLIC :: diag_manager_set_time_end, diag_send_complete
  PUBLIC :: diag_send_complete_instant
  ! Public interfaces from diag_data_mod
  PUBLIC :: DIAG_FIELD_NOT_FOUND

  ! version number of this module
  ! Include variable "version" to be written to log file.
#include<file_version.h>

  type(time_type) :: Time_end
  LOGICAL :: device_posts = .FALSE. !< True if OpenMP target regions run on a device. Otherwise send_data
                                    !! ignores on_device, as the host holds the data and runs the target regions.

  !> @brief Send data over to output fields.
  !!
  !> <TT>send_data</TT> is overloaded for fields having zero dimension
  !! (scalars) to 3 dimension.  <TT>diag_field_id</TT> corresponds to the id
  !! returned from a previous call to <TT>register_diag_field</TT>. The field
  !! array is restricted to the computational range of the array. Optional
  !! argument <TT>is_in</TT> can be used to update sub-arrays of the entire
  !! field. Additionally, an optional logical or real mask can be used to
  !! apply missing values to the array.
  !!
  !! If a field is declared to be <TT>mask_variant</TT> in
  !! <TT>register_diag_field</TT> logical mask should be mandatory.
  !!
  !! For the real  mask, the mask is applied if the mask value is less than
  !! 0.5.
  !!
  !! By default, a field will be written out entirely in its global grid.
  !! Users can also specify regions in which the field will be output. The
  !! region is specified in diag-table just before the end of output_field
  !! replacing "none".
  !!
  !! For example, by default:
  !!
  !! "ocean_mod","Vorticity","vorticity","file1","all",.false.,"none",2
  !!
  !! for regional output:
  !!
  !! "ocean_mod","Vorticity","vorticity_local","file2","all",.false.,"0.5 53.5 -89.5 -28.5 -1 -1",2
  !!
  !! The format of a region is "<TT>xbegin xend ybegin yend zbegin zend</TT>".
  !! If it is a 2D field use (-1 -1) for (zbegin zend) as in the example above.
  !! For a 3D field use (-1 -1) for (zbegin zend) when you want to write the
  !! entire vertical extent, otherwise specify real coordinates.  The units
  !! used for region are the actual units used in grid_spec.nc (for example
  !! degrees for lat, lon).  <B><I>NOTE:</I></B> A FATAL error will occur if
  !! the region's boundaries are not found in grid_spec.nc.
  !!
  !! Regional output on the cubed sphere grid is also supported.  To use regional
  !! output on the cubed sphere grid, first the grid information needs to be sent to
  !! <TT>diag_manager_mod</TT> using the @ref diag_grid#diag_grid_init subroutine.
  !!
  !! @note When using regional output the files containing regional
  !! outputs should be different from files containing global (default) output.
  !! It is a FATAL error to have one file containing both regional and global
  !! results. For maximum flexibility and independence from PE counts one file
  !! should contain just one region.
  !!
  !!
  !! Time averaging is supported in regional output.
  !!
  !! Physical fields (written in "physics windows" of atmospheric code) are
  !! fully supported for regional outputs.
  !!
  !! <B><I>NOTE:</I></B> Most fields are defined in the data domain but use the
  !! compute domain. In <TT>send_data</TT> the field can be passed in either
  !! the data domain or in the compute domain.  If the data domain is used, the
  !! start and end indicies of the compute domain (isc, iec, . . .) should be
  !! passed.  If the compute domain is used no indices are needed.  The indices
  !! are for determining halo exclusively.  If users want to output the field
  !! partially they should use regional output as mentioned above.
  !!
  !! Weight in Time averaging is now supported, each time level may have a
  !! different weight. The default of weight is 1.
  !> @ingroup diag_manager_mod
  INTERFACE send_data
     MODULE PROCEDURE send_data_0d
     MODULE PROCEDURE send_data_1d
     MODULE PROCEDURE send_data_2d
     MODULE PROCEDURE send_data_3d
     MODULE PROCEDURE send_data_4d
  END INTERFACE

  !> @brief Register a diagnostic field for a given module
  !> @ingroup diag_manager_mod
  INTERFACE register_diag_field
     MODULE PROCEDURE register_diag_field_scalar
     MODULE PROCEDURE register_diag_field_array
  END INTERFACE

  !> @brief Send tile-averaged data over to output fields.
  !> @ingroup diag_manager_mod
  INTERFACE send_tile_averaged_data
     MODULE PROCEDURE send_tile_averaged_data1d
     MODULE PROCEDURE send_tile_averaged_data2d
     MODULE PROCEDURE send_tile_averaged_data3d
  END INTERFACE

  !> @brief Add a attribute to the output field
  !> @ingroup diag_manager_mod
  INTERFACE diag_field_add_attribute
     MODULE PROCEDURE diag_field_add_attribute_1d
     MODULE PROCEDURE diag_field_add_attribute_0d
  END INTERFACE diag_field_add_attribute

  !> Make the data of a send_data argument available on the OpenMP device for the post: copied there if it is not,
  !! and used as it is if it is.
  INTERFACE device_map
     MODULE PROCEDURE device_map_r4_2d, device_map_r8_2d, device_map_logical_2d
     MODULE PROCEDURE device_map_r4_3d, device_map_r8_3d, device_map_logical_3d
  END INTERFACE device_map

  !> Undo device_map. The device copy is dropped only if device_map made it.
  INTERFACE device_unmap
     MODULE PROCEDURE device_unmap_r4_2d, device_unmap_r8_2d, device_unmap_logical_2d
     MODULE PROCEDURE device_unmap_r4_3d, device_unmap_r8_3d, device_unmap_logical_3d
  END INTERFACE device_unmap

!> @addtogroup diag_manager_mod
!> @{
CONTAINS

  !> @brief Registers a scalar field
  !! @return field index for subsequent call to send_data.
  INTEGER FUNCTION register_diag_field_scalar(module_name, field_name, init_time, &
       & long_name, units, missing_value, range, standard_name, do_not_log, err_msg,&
       & area, volume, realm, multiple_send_data)
    CHARACTER(len=*),           INTENT(in) :: module_name   !< Module where the field comes from
    CHARACTER(len=*),           INTENT(in) :: field_name    !< Name of the field
    TYPE(time_type),  OPTIONAL, INTENT(in) :: init_time     !< Time to start writing data from
    CHARACTER(len=*), OPTIONAL, INTENT(in) :: long_name     !< Long_name to add as a variable attribute
    CHARACTER(len=*), OPTIONAL, INTENT(in) :: units         !< Units to add as a variable_attribute
    CHARACTER(len=*), OPTIONAL, INTENT(in) :: standard_name !< Standard_name to name the variable in the file
    CLASS(*),         OPTIONAL, INTENT(in) :: missing_value !< Missing value to add as a variable attribute
    CLASS(*),         OPTIONAL, INTENT(in) :: range(:)      !< Range to add a variable attribute
    LOGICAL,          OPTIONAL, INTENT(in) :: do_not_log    !< If TRUE, field information is not logged
    CHARACTER(len=*), OPTIONAL, INTENT(out):: err_msg       !< Error_msg from call
    INTEGER,          OPTIONAL, INTENT(in) :: area          !< Id of the area field
    INTEGER,          OPTIONAL, INTENT(in) :: volume        !< Id of the volume field
    CHARACTER(len=*), OPTIONAL, INTENT(in) :: realm         !< String to set as the modeling_realm attribute
    LOGICAL,          OPTIONAL, INTENT(in) :: multiple_send_data !< .True. if send data is called, multiple times
                                                                 !! for the same time

    ! Fatal error if range is present and its extent is not 2.
    IF ( PRESENT(range) ) THEN
       IF ( SIZE(range) .NE. 2 ) THEN
          ! <ERROR STATUS="FATAL">extent of range should be 2</ERROR>
          CALL error_mesg ('diag_manager_mod::register_diag_field', 'extent of range should be 2', FATAL)
       END IF
    END IF
    if (use_modern_diag) then
      if( do_diag_field_log) then
         if ( PRESENT(do_not_log) ) THEN
             if(.not. do_not_log) call log_diag_field_info(module_name, field_name, (/NULL_AXIS_ID/), long_name,&
                           & units, missing_value, range, dynamic=.true.)
         else
             call log_diag_field_info(module_name, field_name, (/NULL_AXIS_ID/), long_name, units,&
                           & missing_value, range, dynamic=.true.)
         endif
     endif
      register_diag_field_scalar = fms_diag_object%fms_register_diag_field_scalar( &
      & module_name, field_name, init_time, long_name=long_name, units=units, &
      & missing_value=missing_value, var_range=range, standard_name=standard_name, &
      & do_not_log=do_not_log, err_msg=err_msg, area=area, volume=volume, realm=realm, &
      multiple_send_data=multiple_send_data)
    else
      register_diag_field_scalar = register_diag_field_scalar_old(module_name, field_name, init_time, &
      & long_name=long_name, units=units, missing_value=missing_value, range=range, standard_name=standard_name, &
      & do_not_log=do_not_log, err_msg=err_msg, area=area, volume=volume, realm=realm)
    endif
  end function register_diag_field_scalar

  !> @brief Registers an array field
  !> @return field index for subsequent call to send_data.
  INTEGER FUNCTION register_diag_field_array(module_name, field_name, axes, init_time, &
       & long_name, units, missing_value, range, mask_variant, standard_name, verbose,&
       & do_not_log, err_msg, interp_method, tile_count, area, volume, realm, multiple_send_data)
    CHARACTER(len=*),           INTENT(in) :: module_name   !< Module where the field comes from
    CHARACTER(len=*),           INTENT(in) :: field_name    !< Name of the field
    INTEGER,                    INTENT(in) :: axes(:)       !< Ids corresponding to the variable axis
    TYPE(time_type),  OPTIONAL, INTENT(in) :: init_time     !< Time to start writing data from
    CHARACTER(len=*), OPTIONAL, INTENT(in) :: long_name     !< Long_name to add as a variable attribute
    CHARACTER(len=*), OPTIONAL, INTENT(in) :: units         !< Units to add as a variable_attribute
    CLASS(*),         OPTIONAL, INTENT(in) :: missing_value !< Missing value to add as a variable attribute
    CLASS(*),         OPTIONAL, INTENT(in) :: range(:)      !< Range to add a variable attribute
    LOGICAL,          OPTIONAL, INTENT(in) :: mask_variant  !< .True. if the mask changes over time
    CHARACTER(len=*), OPTIONAL, INTENT(in) :: standard_name !< Standard_name to name the variable in the file
    LOGICAL,          OPTIONAL, INTENT(in) :: verbose       !< Print more information
    LOGICAL,          OPTIONAL, INTENT(in) :: do_not_log    !< If TRUE, field information is not logged
    CHARACTER(len=*), OPTIONAL, INTENT(out):: err_msg       !< Error_msg from call
    CHARACTER(len=*), OPTIONAL, INTENT(in) :: interp_method !< The interp method to be used when
                                                            !! regridding the field in post-processing.
                                                            !! Valid options are "conserve_order1",
                                                            !! "conserve_order2", and "none".
    INTEGER,          OPTIONAL, INTENT(in) :: tile_count    !< The current tile number
    INTEGER,          OPTIONAL, INTENT(in) :: area          !< Id of the area field
    INTEGER,          OPTIONAL, INTENT(in) :: volume        !< Id of the volume field
    CHARACTER(len=*), OPTIONAL, INTENT(in) :: realm         !< String to set as the modeling_realm attribute
    LOGICAL,          OPTIONAL, INTENT(in) :: multiple_send_data !< .True. if send data is called, multiple times
                                                                 !! for the same time

    if (use_modern_diag) then
      if( do_diag_field_log) then
         if ( PRESENT(do_not_log) ) THEN
             if(.not. do_not_log) call log_diag_field_info(module_name, field_name, axes, long_name,&
                           & units, missing_value, range, dynamic=.true.)
         else
             call log_diag_field_info(module_name, field_name, axes, long_name, units,&
                           & missing_value, range, dynamic=.true.)
         endif
     endif
      register_diag_field_array = fms_diag_object%fms_register_diag_field_array( &
       & module_name, field_name, axes, init_time, long_name=long_name, &
       & units=units, missing_value=missing_value, var_range=range, mask_variant=mask_variant, &
       & standard_name=standard_name, verbose=verbose, do_not_log=do_not_log, err_msg=err_msg, &
       & interp_method=interp_method, tile_count=tile_count, area=area, volume=volume, realm=realm, &
       multiple_send_data=multiple_send_data)
    else
      register_diag_field_array = register_diag_field_array_old(module_name, field_name, axes, init_time, &
       & long_name=long_name, units=units, missing_value=missing_value, range=range, mask_variant=mask_variant, &
       & standard_name=standard_name, verbose=verbose, do_not_log=do_not_log, err_msg=err_msg, &
       & interp_method=interp_method, tile_count=tile_count, area=area, volume=volume, realm=realm)
    endif
end function register_diag_field_array

 !> @brief Return field index for subsequent call to send_data.
  !! @return field index for subsequent call to send_data.
  INTEGER FUNCTION register_static_field(module_name, field_name, axes, long_name, units,&
       & missing_value, range, mask_variant, standard_name, DYNAMIC, do_not_log, interp_method,&
       & tile_count, area, volume, realm)
    CHARACTER(len=*),                         INTENT(in) :: module_name   !< Name of the module, the field is on
    CHARACTER(len=*),                         INTENT(in) :: field_name    !< Name of the field
    INTEGER,          DIMENSION(:),           INTENT(in) :: axes          !< Axes_id of the field
    CHARACTER(len=*),               OPTIONAL, INTENT(in) :: long_name     !< Longname to be added as a attribute
    CHARACTER(len=*),               OPTIONAL, INTENT(in) :: units         !< Units to be added as a attribute
    CHARACTER(len=*),               OPTIONAL, INTENT(in) :: standard_name !< Standard name to be added as a attribute
    CLASS(*),                       OPTIONAL, INTENT(in) :: missing_value !< Missing value to be added as a attribute
    CLASS(*),         DIMENSION(:), OPTIONAL, INTENT(in) :: range         !< Range to be added as a attribute
    LOGICAL,                        OPTIONAL, INTENT(in) :: mask_variant  !< .True. if the mask changes over time
    LOGICAL,                        OPTIONAL, INTENT(in) :: DYNAMIC       !< Flag indicating if the field is dynamic
    LOGICAL,                        OPTIONAL, INTENT(in) :: do_not_log    !< if TRUE, field information is not logged
    CHARACTER(len=*),               OPTIONAL, INTENT(in) :: interp_method !< The interp method to be used when
                                                                          !! regridding the field in post-processing
                                                                          !! Valid options are "conserve_order1",
                                                                          !! "conserve_order2", and "none".
    INTEGER,                        OPTIONAL, INTENT(in) :: tile_count    !! Number of tiles
    INTEGER,                        OPTIONAL, INTENT(in) :: area          !< Field ID for the area field associated
                                                                          !! with this field
    INTEGER,                        OPTIONAL, INTENT(in) :: volume        !< Field ID for the volume field associated
                                                                          !! with this field
    CHARACTER(len=*),               OPTIONAL, INTENT(in) :: realm         !< String to set as the value to the
                                                                          !! modeling_realm attribute

    ! Fatal error if the module has not been initialized.
    IF ( .NOT.module_is_initialized ) THEN
       ! <ERROR STATUS="FATAL">diag_manager has NOT been initialized</ERROR>
       CALL error_mesg ('diag_manager_mod::register_static_field', 'diag_manager has NOT been initialized', FATAL)
    END IF

    if (use_modern_diag) then
      if( do_diag_field_log) then
         if ( PRESENT(do_not_log) ) THEN
             if(.not. do_not_log) call log_diag_field_info(module_name, field_name, axes, long_name,&
                           & units, missing_value, range, dynamic=.false.)
         else
             call log_diag_field_info(module_name, field_name, axes, long_name, units,&
                           & missing_value, range, dynamic=.false.)
         endif
     endif
      register_static_field = fms_diag_object%fms_register_static_field(module_name, field_name, axes, &
       & long_name=long_name, units=units, missing_value=missing_value, range=range, mask_variant=mask_variant, &
       & standard_name=standard_name, dynamic=DYNAMIC, do_not_log=do_not_log, interp_method=interp_method,&
       & tile_count=tile_count, area=area, volume=volume, realm=realm)
    else
      register_static_field = register_static_field_old(module_name, field_name, axes, &
       & long_name=long_name, units=units, missing_value=missing_value, range=range, mask_variant=mask_variant, &
       & standard_name=standard_name, dynamic=DYNAMIC, do_not_log=do_not_log, interp_method=interp_method,&
       & tile_count=tile_count, area=area, volume=volume, realm=realm)
    endif
END FUNCTION register_static_field

  !> @brief Registers a scalar field
  !! @return field index for subsequent call to send_data.
  INTEGER FUNCTION register_diag_field_scalar_old(module_name, field_name, init_time, &
       & long_name, units, missing_value, range, standard_name, do_not_log, err_msg,&
       & area, volume, realm)
    CHARACTER(len=*),           INTENT(in) :: module_name   !< Module where the field comes from
    CHARACTER(len=*),           INTENT(in) :: field_name    !< Name of the field
    TYPE(time_type),  OPTIONAL, INTENT(in) :: init_time     !< Time to start writing data from
    CHARACTER(len=*), OPTIONAL, INTENT(in) :: long_name     !< Long_name to add as a variable attribute
    CHARACTER(len=*), OPTIONAL, INTENT(in) :: units         !< Units to add as a variable_attribute
    CHARACTER(len=*), OPTIONAL, INTENT(in) :: standard_name !< Standard_name to name the variable in the file
    CLASS(*),         OPTIONAL, INTENT(in) :: missing_value !< Missing value to add as a variable attribute
    CLASS(*),         OPTIONAL, INTENT(in) :: range(:)      !< Range to add a variable attribute
    LOGICAL,          OPTIONAL, INTENT(in) :: do_not_log    !< If TRUE, field information is not logged
    CHARACTER(len=*), OPTIONAL, INTENT(out):: err_msg       !< Error_msg from call
    INTEGER,          OPTIONAL, INTENT(in) :: area          !< Id of the area field
    INTEGER,          OPTIONAL, INTENT(in) :: volume        !< Id of the volume field
    CHARACTER(len=*), OPTIONAL, INTENT(in) :: realm         !< String to set as the modeling_realm attribute

    IF ( PRESENT(err_msg) ) err_msg = ''

    IF ( PRESENT(init_time) ) THEN
       register_diag_field_scalar_old = register_diag_field_array(module_name, field_name,&
            & (/null_axis_id/), init_time,long_name, units, missing_value, range, &
            & standard_name=standard_name, do_not_log=do_not_log, err_msg=err_msg,&
            & area=area, volume=volume, realm=realm)
    ELSE
       register_diag_field_scalar_old = register_static_field(module_name, field_name,&
            & (/null_axis_id/),long_name, units, missing_value, range,&
            & standard_name=standard_name, do_not_log=do_not_log, realm=realm)
    END IF
  END FUNCTION register_diag_field_scalar_old

  !> @brief Registers an array field
  !> @return field index for subsequent call to send_data.
  INTEGER FUNCTION register_diag_field_array_old(module_name, field_name, axes, init_time, &
       & long_name, units, missing_value, range, mask_variant, standard_name, verbose,&
       & do_not_log, err_msg, interp_method, tile_count, area, volume, realm)
    CHARACTER(len=*), INTENT(in) :: module_name, field_name
    INTEGER, INTENT(in) :: axes(:)
    TYPE(time_type), INTENT(in) :: init_time
    CHARACTER(len=*), OPTIONAL, INTENT(in) :: long_name, units, standard_name
    CLASS(*), OPTIONAL, INTENT(in) :: missing_value
    CLASS(*), DIMENSION(:), OPTIONAL, INTENT(in) :: range
    LOGICAL, OPTIONAL, INTENT(in) :: mask_variant,verbose
    LOGICAL, OPTIONAL, INTENT(in) :: do_not_log !< if TRUE, field info is not logged
    CHARACTER(len=*), OPTIONAL, INTENT(out):: err_msg
    CHARACTER(len=*), OPTIONAL, INTENT(in) :: interp_method !< The interp method to be used when
                                                            !! regridding the field in post-processing.
                                                            !! Valid options are "conserve_order1",
                                                            !! "conserve_order2", and "none".
    INTEGER,          OPTIONAL, INTENT(in) :: tile_count    !< The current tile number
    INTEGER,          OPTIONAL, INTENT(in) :: area          !< Id of the area field
    INTEGER,          OPTIONAL, INTENT(in) :: volume        !< Id of the volume field
    CHARACTER(len=*), OPTIONAL, INTENT(in) :: realm         !< String to set as the modeling_realm attribute

    INTEGER :: field, j, ind, file_num, freq
    INTEGER :: output_units
    INTEGER :: stdout_unit
    LOGICAL :: mask_variant1, verbose1
    CHARACTER(len=128) :: msg
    TYPE(time_type) :: diag_file_init_time !< The initial time of the diag_file

    ! get stdout unit number
    stdout_unit = stdout()

    IF ( PRESENT(mask_variant) ) THEN
       mask_variant1 = mask_variant
    ELSE
       mask_variant1 = .FALSE.
    END IF

    IF ( PRESENT(verbose) ) THEN
       verbose1 = verbose
    ELSE
       verbose1 = .FALSE.
    END IF

    IF ( PRESENT(err_msg) ) err_msg = ''

    ! Fatal error if range is present and its extent is not 2.
    IF ( PRESENT(range) ) THEN
       IF ( SIZE(range) .NE. 2 ) THEN
          ! <ERROR STATUS="FATAL">extent of range should be 2</ERROR>
          CALL error_mesg ('diag_manager_mod::register_diag_field', 'extent of range should be 2', FATAL)
       END IF
    END IF

    ! Call register static, then set static back to false
    register_diag_field_array_old = register_static_field(module_name, field_name, axes,&
         & long_name, units, missing_value, range, mask_variant1, standard_name=standard_name,&
         & DYNAMIC=.TRUE., do_not_log=do_not_log, interp_method=interp_method, tile_count=tile_count, realm=realm)

    IF ( .NOT.first_send_data_call ) THEN
       ! <ERROR STATUS="WARNING">
       !   module/output_field <module_name>/<field_name> registered AFTER first
       !   send_data call, TOO LATE
       ! </ERROR>
       IF ( mpp_pe() == mpp_root_pe() ) &
            & CALL  error_mesg ('diag_manager_mod::register_diag_field', 'module/output_field '&
            &//TRIM(module_name)//'/'// TRIM(field_name)//&
            &' registered AFTER first send_data call, TOO LATE', WARNING)
    END IF

    IF ( register_diag_field_array_old < 0 ) THEN
       ! <ERROR STATUS="WARNING">
       !   module/output_field <modul_name>/<field_name> NOT found in diag_table
       ! </ERROR>
       IF ( debug_diag_manager .OR. verbose1 ) THEN
          IF ( mpp_pe() == mpp_root_pe() ) &
               & CALL error_mesg ('diag_manager_mod::register_diag_field', 'module/output_field '&
               &//TRIM(module_name)//'/'// TRIM(field_name)//' NOT found in diag_table',&
               & WARNING)
       END IF
    ELSE
       input_fields(register_diag_field_array_old)%static = .FALSE.
       field = register_diag_field_array_old


       ! Verify that area and volume do not point to the same variable
       IF ( PRESENT(volume).AND.PRESENT(area) ) THEN
          IF ( area.EQ.volume ) THEN
             IF (PRESENT(err_msg)) THEN
                err_msg = 'diag_manager_mod::register_diag_field: module/output_field '&
                  &//TRIM(module_name)//'/'// TRIM(field_name)//' AREA and VOLUME CANNOT be the same variable.&
                  & Contact the developers.'
                register_diag_field_array_old = -1
                RETURN
             ELSE
                CALL error_mesg ('diag_manager_mod::register_diag_field', 'module/output_field '&
                  &//TRIM(module_name)//'/'// TRIM(field_name)//' AREA and VOLUME CANNOT be the same variable.&
                  & Contact the developers.',&
                  & FATAL)
             ENDIF
          END IF
       END IF

       ! Check for the existence of the area/volume field(s)
       IF ( PRESENT(area) ) THEN
          IF ( area < 0 ) THEN
             IF (PRESENT(err_msg)) THEN
                err_msg = 'diag_manager_mod::register_diag_field: module/output_field '&
                  &//TRIM(module_name)//'/'// TRIM(field_name)//' AREA measures field NOT found in diag_table.&
                  & Contact the model liaison.'
                register_diag_field_array_old = -1
                RETURN
             ELSE
                CALL error_mesg ('diag_manager_mod::register_diag_field', 'module/output_field '&
                  &//TRIM(module_name)//'/'// TRIM(field_name)//' AREA measures field NOT found in diag_table.&
                  & Contact the model liaison.',&
                  & FATAL)
             ENDIF
          END IF
       END IF
       IF ( PRESENT(volume) ) THEN
          IF ( volume < 0 ) THEN
             IF (PRESENT(err_msg)) THEN
                err_msg = 'diag_manager_mod::register_diag_field: module/output_field '&
                  &//TRIM(module_name)//'/'// TRIM(field_name)//' VOLUME measures field NOT found in diag_table.&
                  & Contact the model liaison.'
                register_diag_field_array_old = -1
                RETURN
             ELSE
                CALL error_mesg ('diag_manager_mod::register_diag_field', 'module/output_field '&
                  &//TRIM(module_name)//'/'// TRIM(field_name)//' VOLUME measures field NOT found in diag_table.&
                  & Contact the model liaison.',&
                  & FATAL)
             ENDIF
          END IF
       END IF

       IF ( PRESENT(standard_name) ) input_fields(field)%standard_name = standard_name

       DO j = 1, input_fields(field)%num_output_fields
          ind = input_fields(field)%output_fields(j)
          output_fields(ind)%static = .FALSE.
          ! Set up times in output_fields
          ! Get output frequency from for the appropriate output file
          file_num = output_fields(ind)%output_file
          IF ( file_num == max_files ) CYCLE
          IF ( output_fields(ind)%local_output ) THEN
             IF ( output_fields(ind)%need_compute) THEN
                files(file_num)%local = .TRUE.
             END IF
          END IF

          ! Need to sync start_time of file with init time of model
          ! and close_time calculated with the duration of the file.
          ! Also, increase next_open until it is greater than init_time.
          CALL sync_file_times(file_num, init_time, err_msg=msg)
          IF ( msg /= '' ) THEN
             IF ( fms_error_handler('diag_manager_mod::register_diag_field', TRIM(msg), err_msg) ) RETURN
          END IF

          freq = files(file_num)%output_freq
          diag_file_init_time = get_file_start_time(file_num)
          output_units = files(file_num)%output_units
          output_fields(ind)%last_output = diag_file_init_time
          output_fields(ind)%next_output = diag_time_inc(diag_file_init_time, freq, output_units, err_msg=msg)
          IF ( msg /= '' ) THEN
             IF ( fms_error_handler('diag_manager_mod::register_diag_field',&
                  & ' file='//TRIM(files(file_num)%name)//': '//TRIM(msg),err_msg)) RETURN
          END IF
          output_fields(ind)%next_next_output = &
               & diag_time_inc(output_fields(ind)%next_output, freq, output_units, err_msg=msg)
          IF ( msg /= '' ) THEN
             IF ( fms_error_handler('diag_manager_mod::register_diag_field',&
                  &' file='//TRIM(files(file_num)%name)//': '//TRIM(msg),err_msg) ) RETURN
          END IF
          IF ( debug_diag_manager .AND. mpp_pe() == mpp_root_pe() .AND. output_fields(ind)%local_output ) THEN
             WRITE (msg,'(" lon(",F5.1,", ",F5.1,"), lat(",F5.1,", ",F5.1,"), dep(",F5.1,", ",F5.1,")")') &
                  & output_fields(ind)%output_grid%start(1),output_fields(ind)%output_grid%end(1),&
                  & output_fields(ind)%output_grid%start(2),output_fields(ind)%output_grid%end(2),&
                  & output_fields(ind)%output_grid%start(3),output_fields(ind)%output_grid%end(3)
             WRITE(stdout_unit,* ) 'module/output_field '//TRIM(module_name)//'/'//TRIM(field_name)// &
                  & ' will be output in region:'//TRIM(msg)
          END IF

          ! Set the cell_measures attribute in the out file
          CALL init_field_cell_measures(output_fields(ind), area=area, volume=volume, err_msg=err_msg)
          IF ( LEN_TRIM(err_msg).GT.0 ) THEN
             CALL error_mesg ('diag_manager_mod::register_diag_field',&
                  & TRIM(err_msg)//' for module/field '//TRIM(module_name)//'/'//TRIM(field_name),&
                  & FATAL)
          END IF

       END DO
    END IF

  END FUNCTION register_diag_field_array_old
  !> @brief Return field index for subsequent call to send_data.
  !! @return field index for subsequent call to send_data.
  INTEGER FUNCTION register_static_field_old(module_name, field_name, axes, long_name, units,&
       & missing_value, range, mask_variant, standard_name, DYNAMIC, do_not_log, interp_method,&
       & tile_count, area, volume, realm)
    CHARACTER(len=*), INTENT(in) :: module_name, field_name
    INTEGER, DIMENSION(:), INTENT(in) :: axes
    CHARACTER(len=*), OPTIONAL, INTENT(in) :: long_name, units, standard_name
    CLASS(*), OPTIONAL, INTENT(in) :: missing_value
    CLASS(*), DIMENSION(:), OPTIONAL, INTENT(in) :: range
    LOGICAL, OPTIONAL, INTENT(in) :: mask_variant
    LOGICAL, OPTIONAL, INTENT(in) :: DYNAMIC
    LOGICAL, OPTIONAL, INTENT(in) :: do_not_log !< if TRUE, field information is not logged
    CHARACTER(len=*), OPTIONAL, INTENT(in) :: interp_method !< The interp method to be used when
                                                            !! regridding the field in post-processing.
                                                            !! Valid options are "conserve_order1",
                                                            !! "conserve_order2", and "none".
    INTEGER,          OPTIONAL, INTENT(in) :: tile_count
    INTEGER,          OPTIONAL, INTENT(in) :: area !< Field ID for the area field associated with this field
    INTEGER,          OPTIONAL, INTENT(in) :: volume !< Field ID for the volume field associated with this field
    CHARACTER(len=*), OPTIONAL, INTENT(in) :: realm !< String to set as the value to the modeling_realm attribute

    REAL :: missing_value_use !< Local copy of missing_value
    REAL, DIMENSION(2) :: range_use !< Local copy of range
    INTEGER :: field, num_axes, j, out_num, k
    INTEGER, DIMENSION(3) :: siz, local_siz, local_start, local_end ! indices of local domain of global axes
    INTEGER :: tile, file_num
    LOGICAL :: mask_variant1, dynamic1, allow_log
    CHARACTER(len=128) :: msg
    INTEGER :: domain_type, i
    character(len=256) :: axis_name

    ! Fatal error if the module has not been initialized.
    IF ( .NOT.module_is_initialized ) THEN
       ! <ERROR STATUS="FATAL">diag_manager has NOT been initialized</ERROR>
       CALL error_mesg ('diag_manager_mod::register_static_field_old', 'diag_manager has NOT been initialized', FATAL)
    END IF

    ! Check if OPTIONAL parameters were passed in.
    IF ( PRESENT(missing_value) ) THEN
       IF ( use_cmor ) THEN
          missing_value_use = CMOR_MISSING_VALUE
       ELSE
          SELECT TYPE (missing_value)
          TYPE IS (real(kind=r4_kind))
             missing_value_use = missing_value
          TYPE IS (real(kind=r8_kind))
             missing_value_use = real(missing_value)
          CLASS DEFAULT
             CALL error_mesg ('diag_manager_mod::register_static_field',&
                  & 'The missing_value is not one of the supported types of real(kind=4) or real(kind=8)', FATAL)
          END SELECT
       END IF
    END IF

    IF ( PRESENT(mask_variant) ) THEN
       mask_variant1 = mask_variant
    ELSE
       mask_variant1 = .FALSE.
    END IF

    IF ( PRESENT(DYNAMIC) ) THEN
       dynamic1 = DYNAMIC
    ELSE
       dynamic1 = .FALSE.
    END IF

    IF ( PRESENT(tile_count) ) THEN
       tile = tile_count
    ELSE
       tile = 1
    END IF

    IF ( PRESENT(do_not_log) ) THEN
       allow_log = .NOT.do_not_log
    ELSE
       allow_log = .TRUE.
    END IF

    ! Fatal error if range is present and its extent is not 2.
    IF ( PRESENT(range) ) THEN
       IF ( SIZE(range) .NE. 2 ) THEN
          ! <ERROR STATUS="FATAL">extent of range should be 2</ERROR>
          CALL error_mesg ('diag_manager_mod::register_static_field', 'extent of range should be 2', FATAL)
       END IF
    END IF

    ! only writes log if do_diag_field_log is true in the namelist (default false)
    ! if do_diag_field_log is true and do_not_log arg is present as well, it will only print if do_not_log = false
    IF ( do_diag_field_log.AND.allow_log ) THEN
        CALL log_diag_field_info (module_name, field_name, axes, &
            & long_name, units, missing_value=missing_value, range=range, &
            & DYNAMIC=dynamic1)
    END IF

    register_static_field_old = find_input_field(module_name, field_name, 1)
    field = register_static_field_old
    ! Negative index returned if this field was not found in the diag_table.
    IF ( register_static_field_old < 0 ) RETURN

    ! Check that the axes are compatible with each other
    domain_type = axis_compatible_check(axes,field_name)

    IF ( tile > 1 ) THEN
       IF ( .NOT.input_fields(field)%register ) THEN
          ! <ERROR STATUS="FATAL">
          !   module/output_field <module_name>/<field_name> is not registered for tile_count = 1,
          !   should not register for tile_count > 1
          ! </ERROR>
          CALL error_mesg ('diag_manager_mod::register_diag_field', 'module/output_field '//trim(module_name)//'/'//&
           & TRIM(field_name)//' is not registered for tile_count = 1, should not register for tile_count > 1',&
           & FATAL)
       END IF

       CALL init_input_field(module_name, field_name, tile)
       register_static_field_old = find_input_field(module_name, field_name, tile)
       DO j = 1, input_fields(field)%num_output_fields
          out_num = input_fields(field)%output_fields(j)
          file_num = output_fields(out_num)%output_file
          IF(input_fields(field)%local) THEN
             CALL init_output_field(module_name, field_name,output_fields(out_num)%output_name,&
                  & files(file_num)%name,output_fields(out_num)%time_method, output_fields(out_num)%pack,&
                  & tile, input_fields(field)%local_coord)
          ELSE
             CALL init_output_field(module_name, field_name,output_fields(out_num)%output_name,&
                  & files(file_num)%name,output_fields(out_num)%time_method, output_fields(out_num)%pack, tile)
          END IF
       END DO
       field = register_static_field_old
    END IF

    ! Store information for this input field into input field table

    ! Set static to true, if called by register_diag_field this is
    ! flipped back to false
    input_fields(field)%static = .TRUE.
    ! check if the field is registered twice
    IF ( input_fields(field)%register .AND. mpp_pe() == mpp_root_pe() ) THEN
       ! <ERROR STATUS="FATAL">
       !   module/output_field <module_name>/<field_name> ALREADY Registered, should
       !   not register twice
       ! </ERROR>
       CALL error_mesg ('diag_manager_mod::register_diag_field', 'module/output_field '//trim(module_name)//'/'//&
            & TRIM(field_name)//' ALREADY registered, should not register twice', FATAL)
    END IF

    ! Verify that area and volume do not point to the same variable
    IF ( PRESENT(volume).AND.PRESENT(area) ) THEN
       IF ( area.EQ.volume ) THEN
          CALL error_mesg ('diag_manager_mod::register_static_field_old', 'module/output_field '&
               &//TRIM(module_name)//'/'// TRIM(field_name)//' AREA and VOLUME CANNOT be the same variable.&
               & Contact the developers.',&
               & FATAL)
       END IF
    END IF

    ! Check for the existence of the area/volume field(s)
    IF ( PRESENT(area) ) THEN
       IF ( area < 0 ) THEN
          CALL error_mesg ('diag_manager_mod::register_static_field_old', 'module/output_field '&
               &//TRIM(module_name)//'/'// TRIM(field_name)//' AREA measures field NOT found in diag_table.&
               & Contact the model liaison.n',&
               & FATAL)
       END IF
    END IF
    IF ( PRESENT(volume) ) THEN
       IF ( volume < 0 ) THEN
          CALL error_mesg ('diag_manager_mod::register_static_field_old', 'module/output_field '&
               &//TRIM(module_name)//'/'// TRIM(field_name)//' VOLUME measures field NOT found in diag_table&
               & Contact the model liaison.',&
               & FATAL)
       END IF
    END IF

    ! Set flag that this field was registered
    input_fields(field)%register = .TRUE.
    ! set flag for mask: does it change with time?
    input_fields(field)%mask_variant = mask_variant1
    ! Set flag for mask warning
    input_fields(field)%issued_mask_ignore_warning = .FALSE.

    ! Check for more OPTIONAL parameters.
    IF ( PRESENT(long_name) ) THEN
       input_fields(field)%long_name = TRIM(long_name)
    ELSE
       input_fields(field)%long_name = input_fields(field)%field_name
    END IF

    IF ( PRESENT(standard_name) ) input_fields(field)%standard_name = standard_name

    IF ( PRESENT(units) ) THEN
       input_fields(field)%units = TRIM(units)
    ELSE
       input_fields(field)%units = 'none'
    END IF

    IF ( PRESENT(missing_value) ) THEN
       input_fields(field)%missing_value = missing_value_use
       input_fields(field)%missing_value_present = .TRUE.
    ELSE
       input_fields(field)%missing_value_present = .FALSE.
    END IF

    IF ( PRESENT(range) ) THEN
       SELECT TYPE (range)
       TYPE IS (real(kind=r4_kind))
          range_use = range
       TYPE IS (real(kind=r8_kind))
          range_use = real(range)
       CLASS DEFAULT
          CALL error_mesg ('diag_manager_mod::register_static_field',&
               & 'The range is not one of the supported types of real(kind=4) or real(kind=8)', FATAL)
       END SELECT
       input_fields(field)%range = range_use
       ! don't use the range if it is not a valid range
       input_fields(field)%range_present = range_use(2) .gt. range_use(1)
    ELSE
       input_fields(field)%range = (/ 1., 0. /)
       input_fields(field)%range_present = .FALSE.
    END IF

    IF ( PRESENT(interp_method) ) THEN
       IF ( TRIM(interp_method) .NE. 'conserve_order1' .AND.&
            & TRIM(interp_method) .NE. 'conserve_order2' .AND.&
            & TRIM(interp_method) .NE. 'none' ) THEN
          ! <ERROR STATUS="FATAL">
          !   when registering module/output_field <module_name>/<field_name> then optional
          !   argument interp_method = <interp_method>, but it should be "conserve_order1",
          !   "conserve_order2", or "none"
          ! </ERROR>
          CALL error_mesg ('diag_manager_mod::register_diag_field',&
               & 'when registering module/output_field '//TRIM(module_name)//'/'//&
               & TRIM(field_name)//', the optional argument interp_method = '//TRIM(interp_method)//&
               & ', but it should be "conserve_order1", "conserve_order2", or "none"', FATAL)
       END IF
       input_fields(field)%interp_method = TRIM(interp_method)
    ELSE
       input_fields(field)%interp_method = ''
    END IF

    ! Store the axis info
    num_axes = SIZE(axes(:)) ! num_axes should be <= 3.
    input_fields(field)%axes(1:num_axes) = axes
    input_fields(field)%num_axes = num_axes

    siz = 1
    DO j = 1, num_axes
       IF ( axes(j) .LE. 0 ) THEN
          ! <ERROR STATUS="FATAL">
          !   module/output_field <module_name>/<field_name> has non-positive axis_id
          ! </ERROR>
          CALL error_mesg ('diag_manager_mod::register_diag_field', 'module/output_field '//trim(module_name)//'/'//&
               & TRIM(field_name)//' has non-positive axis_id', FATAL)
       END IF
       siz(j) = get_axis_length(axes(j))
    END DO

    ! Default length for axes is 1
    DO j = 1, 3
       input_fields(field)%size(j) = siz(j)
    END DO

    local_siz = 1
    local_start = 1
    local_end= 1
    ! Need to loop through all output_fields associated and allocate their buffers
    DO j = 1, input_fields(field)%num_output_fields
       out_num = input_fields(field)%output_fields(j)
       ! Range is required when pack >= 4
       IF ( output_fields(out_num)%pack>=4 .AND. .NOT.input_fields(field)%range_present ) THEN
          IF(mpp_pe() .EQ. mpp_root_pe()) THEN
             ! <ERROR STATUS="FATAL">
             !   output_field <field_name> has pack >= 4, range is REQUIRED in register_diag_field
             ! </ERROR>
             CALL error_mesg ('diag_manager_mod::register_diag_field ', 'output_field '//TRIM(field_name)// &
                  ' has pack >=4, range is REQUIRED in register_diag_field', FATAL)
          END IF
       END IF
       ! reset the number of diurnal samples to 1 if the field is static (and, therefore,
       ! doesn't vary diurnally)
       IF ( .NOT.dynamic1 ) output_fields(out_num)%n_diurnal_samples = 1

       !Check that the domain associated with the inputted field matches
       !the domain associated output files to which it will be written.
       file_num = output_fields(out_num)%output_file
       if (domain_type .eq. DIAG_AXIS_2DDOMAIN) then
           if (files(file_num)%use_domainUG) then
               call error_mesg("diag_manager_mod::register_static_field_old", &
                               "Diagnostics living on a structured grid" &
                               //" and an unstructured grid cannot exist" &
                               //" in the same file (" &
                               //trim(files(file_num)%name)//")", &
                               FATAL)
           elseif (.not. files(file_num)%use_domain2D) then
               files(file_num)%use_domain2D = .true.
           endif
       elseif (domain_type .eq. DIAG_AXIS_UGDOMAIN) then
           if (files(file_num)%use_domain2D) then
               call error_mesg("diag_manager_mod::register_static_field_old", &
                               "Diagnostics living on a structured grid" &
                               //" and an unstructured grid cannot exist" &
                               //" in the same file (" &
                               //trim(files(file_num)%name)//")", &
                               FATAL)
           elseif (.not. files(file_num)%use_domainUG) then
               files(file_num)%use_domainUG = .true.
           endif
       endif


       !  if local_output (size of output_fields does NOT equal size of input_fields)
       IF ( output_fields(out_num)%reduced_k_range ) THEN
          CALL get_subfield_vert_size(axes, out_num)

!----------
!ug support
         !Send_data requires that the reduced k dimension be the 3rd dimension
         !of the buffer, so set it to be the correct size.  If the diagnostic
         !is unstructured, set the second dimension of the buffer to be 1.
          if (domain_type .eq. DIAG_AXIS_UGDOMAIN) then
              local_start(2) = output_fields(out_num)%output_grid%l_start_indx(2)
              local_end(2) = output_fields(out_num)%output_grid%l_end_indx(2)
              local_siz(2) = local_end(2) - local_start(2) + 1
              allocate(output_fields(out_num)%buffer(siz(1),local_siz(2),siz(3), &
                                                     output_fields(out_num)%n_diurnal_samples))
              output_fields(out_num)%region_elements = siz(1)*local_siz(2)*siz(3)
              output_fields(out_num)%reduced_k_unstruct = .true.
          else
              local_start(3) = output_fields(out_num)%output_grid%l_start_indx(3)
              local_end(3) = output_fields(out_num)%output_grid%l_end_indx(3)
              local_siz(3) = local_end(3) - local_start(3) + 1
              allocate(output_fields(out_num)%buffer(siz(1),siz(2),local_siz(3), &
                                                     output_fields(out_num)%n_diurnal_samples))
              output_fields(out_num)%region_elements = siz(1)*siz(2)*local_siz(3)
              output_fields(out_num)%reduced_k_unstruct = .false.
          endif
          output_fields(out_num)%total_elements = siz(1)*siz(2)*siz(3)
!----------

          IF ( output_fields(out_num)%time_max ) THEN
             output_fields(out_num)%buffer = MAX_VALUE
          ELSE IF ( output_fields(out_num)%time_min ) THEN
             output_fields(out_num)%buffer = MIN_VALUE
          ELSE
             output_fields(out_num)%buffer = EMPTY
          END IF
       ELSE IF ( output_fields(out_num)%local_output ) THEN
          IF ( SIZE(axes(:)) .LE. 1 ) THEN
             ! <ERROR STATUS="FATAL">axes of <field_name> must >= 2 for local output</ERROR>
             CALL error_mesg ('diag_manager_mod::register_diag_field', 'axes of '//TRIM(field_name)//&
                  & ' must >= 2 for local output', FATAL)
          END IF
          CALL get_subfield_size(axes, out_num)
          IF ( output_fields(out_num)%need_compute ) THEN
             DO k = 1, num_axes
                local_start(k) = output_fields(out_num)%output_grid%l_start_indx(k)
                local_end(k) = output_fields(out_num)%output_grid%l_end_indx(k)
                local_siz(k) = local_end(k) - local_start(k) +1
             END DO
             ALLOCATE(output_fields(out_num)%buffer(local_siz(1), local_siz(2), local_siz(3),&
                  & output_fields(out_num)%n_diurnal_samples))
             IF(output_fields(out_num)%time_max) THEN
                output_fields(out_num)%buffer = MAX_VALUE
             ELSE IF(output_fields(out_num)%time_min) THEN
                output_fields(out_num)%buffer = MIN_VALUE
             ELSE
                output_fields(out_num)%buffer = EMPTY
             END IF
             output_fields(out_num)%region_elements = local_siz(1)*local_siz(2)*local_siz(3)
             output_fields(out_num)%total_elements = siz(1)*siz(2)*siz(3)
             files(output_fields(out_num)%output_file)%local = .true.
          END IF
       ELSE ! the field is output globally
          ! size of output_fields equal size of input_fields
          ALLOCATE(output_fields(out_num)%buffer(siz(1), siz(2), siz(3),&
               & output_fields(out_num)%n_diurnal_samples))
          IF(output_fields(out_num)%time_max) THEN
             output_fields(out_num)%buffer = MAX_VALUE
          ELSE IF(output_fields(out_num)%time_min) THEN
             output_fields(out_num)%buffer = MIN_VALUE
          ELSE
             output_fields(out_num)%buffer = EMPTY
          END IF
          output_fields(out_num)%total_elements = siz(1)*siz(2)*siz(3)
       END IF

       ! Reset to false in register_field if this is not static
       output_fields(out_num)%static = .TRUE.
       ! A static field is not output on a schedule, but send_data compares its last_output with the time of the
       ! post and skips the post if it is later, so the times must not be left undefined.
       output_fields(out_num)%last_output = set_time(0, 0)
       output_fields(out_num)%next_output = set_time(0, 0)
       output_fields(out_num)%next_next_output = set_time(0, 0)
       ! check if time average is true for static field
       IF ( .NOT.dynamic1 .AND. output_fields(out_num)%time_ops ) THEN
          WRITE (msg,'(a,"/",a)') TRIM(module_name), TRIM(field_name)
          IF ( mpp_pe() .EQ. mpp_root_pe() ) THEN
             ! <ERROR STATUS="WARNING">
             !   module/field <module_name>/<field_name> is STATIC.
             !   Cannot perform time operations average, maximum or
             !   minimum on static fields.  Setting the time operation to 'NONE'
             !   for this field.
             ! </ERROR>
             CALL error_mesg ('diag_manager_mod::register_static_field_old',&
                  & 'module/field '//TRIM(msg)//' is STATIC.  Cannot perform time operations&
                  & average, maximum, or minimum on static fields.  Setting the time operation&
                  & to "NONE" for this field.', WARNING)
          END IF
          output_fields(out_num)%time_ops = .FALSE.
          output_fields(out_num)%time_average = .FALSE.
          output_fields(out_num)%time_method = 'point'
       END IF

       ! assume that the number of axes of output_fields = that of input_fields
       ! this should be changed later to take into account time-of-day axis
       output_fields(out_num)%num_axes = input_fields(field)%num_axes
       ! Axes are copied from input_fields if output globally or from subaxes if output locally
       IF ( .NOT.output_fields(out_num)%local_output ) THEN
          output_fields(out_num)%axes(1:input_fields(field)%num_axes) =&
               & input_fields(field)%axes(1:input_fields(field)%num_axes)
       ELSE
          output_fields(out_num)%axes(1:input_fields(field)%num_axes) =&
               & output_fields(out_num)%output_grid%subaxes(1:input_fields(field)%num_axes)
       END IF

       ! if necessary, initialize the diurnal time axis and append its index in the
       ! output field axes array
       IF ( output_fields(out_num)%n_diurnal_samples > 1 ) THEN
          output_fields(out_num)%axes(output_fields(out_num)%num_axes+1) =&
               & init_diurnal_axis(output_fields(out_num)%n_diurnal_samples)
          output_fields(out_num)%num_axes = output_fields(out_num)%num_axes+1
       END IF

       IF ( output_fields(out_num)%reduced_k_range ) THEN
!----------
!ug support
          if (domain_type .eq. DIAG_AXIS_UGDOMAIN) then
              output_fields(out_num)%axes(2) = output_fields(out_num)%output_grid%subaxes(2)
          else
              output_fields(out_num)%axes(3) = output_fields(out_num)%output_grid%subaxes(3)
          endif
!----------
       END IF

       ! Initialize a time variable used in an error check
       output_fields(out_num)%Time_of_prev_field_data = Time_zero

       ! Set the cell_measures attribute in the out file
       CALL init_field_cell_measures(output_fields(out_num), area=area, volume=volume, err_msg=msg)
       IF ( LEN_TRIM(msg).GT.0 ) THEN
          CALL error_mesg ('diag_manager_mod::register_static_field_old',&
               & TRIM(msg)//' for module/field '//TRIM(module_name)//'/'//TRIM(field_name),&
               & FATAL)
       END IF

       ! Add the modeling_realm attribute
       IF ( PRESENT(realm) ) THEN
          CALL prepend_attribute(output_fields(out_num), 'modeling_realm', lowercase(TRIM(realm)))
       END IF
    END DO

    IF ( input_fields(field)%mask_variant ) THEN
       DO j = 1, input_fields(field)%num_output_fields
          out_num = input_fields(field)%output_fields(j)
          IF(output_fields(out_num)%time_average) THEN
!----------
!ug support
             !Send_data requires that the reduced k dimension be the 3rd dimension
             !of the counter array, so set it to be the correct size.  If the diagnostic
             !is unstructured, set the second dimension of the counter array to be 1.
              if (output_fields(out_num)%reduced_k_range .and. &
                  domain_type .eq. DIAG_AXIS_UGDOMAIN) then
                  allocate(output_fields(out_num)%counter(siz(1),local_siz(2),siz(3), &
                                                          output_fields(out_num)%n_diurnal_samples))
              else
                  allocate(output_fields(out_num)%counter(siz(1),siz(2),siz(3), &
                                                          output_fields(out_num)%n_diurnal_samples))
              endif
!----------
             output_fields(out_num)%counter = 0.0
          END IF
       END DO
    END IF
  END FUNCTION register_static_field_old

  !> @brief Return the diagnostic field ID of a given variable.
  !! @return get_diag_field_id will return the ID returned during the register_diag_field call.
  !!   If the variable is not in the diag_table, then the value "DIAG_FIELD_NOT_FOUND" will be
  !!   returned.
  INTEGER FUNCTION get_diag_field_id(module_name, field_name)
    CHARACTER(len=*), INTENT(in) :: module_name !< Module name that registered the variable
    CHARACTER(len=*), INTENT(in) :: field_name !< Variable name

    integer :: i !< For do loops

    get_diag_field_id = DIAG_FIELD_NOT_FOUND
    if (use_modern_diag) then
      get_diag_field_id = fms_diag_object%fms_get_diag_field_id_from_name(module_name, field_name)
    else
      ! find_input_field will return DIAG_FIELD_NOT_FOUND if the field is not
      ! included in the diag_table
      get_diag_field_id = find_input_field(module_name, field_name, tile_count=1)
    endif
  END FUNCTION get_diag_field_id

  !> @brief Finds the corresponding related output field and file for a given input field
  !! @return Logical get_related_field
  LOGICAL FUNCTION get_related_field(field, rel_field, out_field_id, out_file_id)
    INTEGER, INTENT(in) :: field !< input field ID to find the corresponding
    TYPE(output_field_type), INTENT(in) :: rel_field !< Output field that field must correspond to
    INTEGER, INTENT(out) :: out_field_id !< output_field index of related output field
    INTEGER, INTENT(out) :: out_file_id !< file index of the out_field_id output field

    INTEGER :: i, cm_ind, cm_file_num
    INTEGER :: rel_file

    ! Output file index of field to compare to
    rel_file = rel_field%output_file

    ! Default return values
    out_field_id = -1
    out_file_id = -1
    get_related_field = .FALSE.

    ! First check if any fields are in the same file as rel_field
    DO i = 1, input_fields(field)%num_output_fields
       cm_ind = input_fields(field)%output_fields(i)
       cm_file_num = output_fields(cm_ind)%output_file

       IF ( cm_file_num.EQ.rel_file.AND.&
            & (( (output_fields(cm_ind)%time_ops.EQV.rel_field%time_ops) .AND.&
            & (output_fields(cm_ind)%next_output.EQ.rel_field%next_output) .AND.&
            & (output_fields(cm_ind)%last_output.EQ.rel_field%last_output) ).OR.&
            & (output_fields(cm_ind)%static.OR.rel_field%static) ) ) THEN
          get_related_field = .TRUE.
          out_field_id = cm_ind
          out_file_id = cm_file_num
          EXIT
       END IF
    END DO

    ! Now look for the field in a different file
    IF ( .NOT.get_related_field ) THEN
       DO i = 1, input_fields(field)%num_output_fields
          cm_ind = input_fields(field)%output_fields(i)
          cm_file_num = output_fields(cm_ind)%output_file

          ! If time_method, freq, output_units, next_output, and last_output the same, or
          ! the output_field is static then valid for cell_measures
!!$ For now, only static fields can be in an external file
!!$          IF ( ( (files(cm_file_num)%output_freq.EQ.files(rel_file)%output_freq) .AND.&
!!$               & (files(cm_file_num)%output_units.EQ.files(rel_file)%output_units) .AND.&
!!$               & (output_fields(cm_ind)%time_ops.EQV.rel_field%time_ops) .AND.&
!!$               & (output_fields(cm_ind)%next_output.EQ.rel_field%next_output) .AND.&
!!$               & (output_fields(cm_ind)%last_output.EQ.rel_field%last_output) ).OR.&
!!$               & ( output_fields(cm_ind)%static.OR.rel_field%static ) ) THEN
          IF ( output_fields(cm_ind)%static.OR.rel_field%static ) THEN
             get_related_field = .TRUE.
             out_field_id = cm_ind
             out_file_id = cm_file_num
             EXIT
          END IF
       END DO
    END IF
  END FUNCTION get_related_field

  !> @brief If needed, add cell_measures and associated_file attribute to out field/file
  SUBROUTINE init_field_cell_measures(output_field, area, volume, err_msg)
    TYPE(output_field_type), INTENT(inout) :: output_field !< Output field that needs the cell_measures
    INTEGER, INTENT(in), OPTIONAL :: area !< Field ID for area
    INTEGER, INTENT(in), OPTIONAL :: volume !< Field ID for volume
    CHARACTER(len=*), INTENT(out), OPTIONAL :: err_msg

    INTEGER :: cm_ind, cm_file_num, file_num

    IF ( PRESENT(err_msg) ) THEN
       err_msg = ''
    END IF

    ! Verify that area/volume are defined (.gt.0
    IF ( PRESENT(area) ) THEN
       IF ( area.LE.0 ) THEN
          IF ( fms_error_handler('diag_manager_mod::init_field_cell_measure',&
               & 'AREA field not in diag_table for field '//TRIM(input_fields(output_field%input_field)%module_name)//&
               & '/'//TRIM(input_fields(output_field%input_field)%field_name), err_msg) ) RETURN
       END IF
    END IF

    IF ( PRESENT(volume) ) THEN
       IF ( volume.LE.0 ) THEN
          IF ( fms_error_handler('diag_manager_mod::init_field_cell_measure',&
              &'VOLUME field not in diag_table for field '//TRIM(input_fields(output_field%input_field)%module_name)//&
              & '/'//TRIM(input_fields(output_field%input_field)%field_name), err_msg) ) RETURN
       END IF
    END IF

    ! Get the file number that the output_field will be written to
    file_num = output_field%output_file

    ! Take care of the cell_measures attribute
    IF ( PRESENT(area) ) THEN
       IF ( get_related_field(area, output_field, cm_ind, cm_file_num) ) THEN
          CALL prepend_attribute(output_field, 'cell_measures',&
               & 'area: '//TRIM(output_fields(cm_ind)%output_name))
          IF ( cm_file_num.NE.file_num ) THEN
             ! Not in the same file, set the global attribute associated_files
             CALL add_associated_files(file_num, cm_file_num, cm_ind)
          END IF
       ELSE
          IF ( fms_error_handler('diag_manager_mod::init_field_cell_measures',&
               & 'AREA measures field "'//TRIM(input_fields(area)%module_name)//'/'//&
               & TRIM(input_fields(area)%field_name)//&
               & '" NOT in diag_table with correct output frequency for field '//&
               & TRIM(input_fields(output_field%input_field)%module_name)//&
               & '/'//TRIM(input_fields(output_field%input_field)%field_name), err_msg) ) RETURN
       END IF
    END IF


    IF ( PRESENT(volume) ) THEN
       IF ( get_related_field(volume, output_field, cm_ind, cm_file_num) ) THEN
          CALL prepend_attribute(output_field, 'cell_measures',&
               & 'volume: '//TRIM(output_fields(cm_ind)%output_name))
          IF ( cm_file_num.NE.file_num ) THEN
             ! Not in the same file, set the global attribute associated_files
             CALL add_associated_files(file_num, cm_file_num, cm_ind)
          END IF
       ELSE
          IF ( fms_error_handler('diag_manager_mod::init_field_cell_measures',&
               & 'VOLUME measures field "'//TRIM(input_fields(volume)%module_name)//'/'//&
               & TRIM(input_fields(volume)%field_name)//&
               & '" NOT in diag_table with correct output frequency for field '//&
               & TRIM(input_fields(output_field%input_field)%module_name)//&
               & '/'//TRIM(input_fields(output_field%input_field)%field_name), err_msg) ) RETURN
       END IF
    END IF
  END SUBROUTINE init_field_cell_measures

  !> @brief Add to the associated files attribute
  !!
  !! @throw FATAL, "Length of asso_file_name is not long enough to hold the associated file name."
  !!     The length of character array asso_file_name is not long enough to hold the full file name
  !!     of the associated_file.  Please contact the developer to increase the length of the  variable.
  SUBROUTINE add_associated_files(file_num, cm_file_num, cm_ind)
    INTEGER, intent(in) :: file_num !< File number that needs the associated_files attribute
    INTEGER, intent(in) :: cm_file_num !< file number that contains the associated field
    INTEGER, intent(in) :: cm_ind !< index of the output_field in the associated file

    INTEGER :: year, month, day, hour, minute, second
    INTEGER :: n
    CHARACTER(len=25) :: date_prefix
    CHARACTER(len=FMS_FILE_LEN) :: asso_file_name

    ! Create the date_string
    IF ( prepend_date ) THEN
       CALL get_date(diag_init_time, year, month, day, hour, minute, second)
       WRITE (date_prefix, '(1I20.4, 2I2.2,".")') year, month, day
       date_prefix=ADJUSTL(date_prefix)
    ELSE
       date_prefix=''
    END IF

    ! Get the base file name
    ! Verify asso_file_name is long enough to hold the file name,
    ! plus 17 for the additional '.ens_??.tile?.nc' (and a null character)
    IF ( LEN_TRIM(files(cm_file_num)%name)+17 > LEN(asso_file_name) ) THEN
       CALL error_mesg ('diag_manager_mod::add_associated_files',&
            & 'Length of asso_file_name is not long enough to hold the associated file name. '&
            & //'Contact the developer', FATAL)
    ELSE
       asso_file_name = TRIM(files(cm_file_num)%name)
    END IF

    ! Add the ensemble number string into the file name
    ! As frepp does not have native support for multiple ensemble runs
    ! this will not be done.  However, the code is left here for the time
    ! frepp does.
    !CALL get_instance_filename(TRIM(asso_file_name), asso_file_name)

    ! Append .nc suffix, if needed. Note that we no longer try to append cubic sphere tile
    ! number to the name of the associated file.
    n = max(len_trim(asso_file_name),3)
    if (asso_file_name(n-2:n).NE.'.nc') asso_file_name = trim(asso_file_name)//'.nc'

    ! Should look like :associated_files = " output_name: output_file_name " ;
    CALL prepend_attribute(files(file_num), 'associated_files',&
         & TRIM(output_fields(cm_ind)%output_name)//': '//&
         & TRIM(date_prefix)//TRIM(asso_file_name))
  END SUBROUTINE add_associated_files

  !> @return true if send is successful
  LOGICAL FUNCTION send_data_0d(diag_field_id, field, time, err_msg)
    INTEGER, INTENT(in) :: diag_field_id
    CLASS(*), INTENT(in) :: field
    TYPE(time_type), INTENT(in), OPTIONAL :: time
    CHARACTER(len=*), INTENT(out), OPTIONAL :: err_msg

    CLASS(*), allocatable :: field_out(:, :, :) !< Local copy of field

    ! If diag_field_id is < 0 it means that this field is not registered, simply return
    IF ( diag_field_id <= 0 ) THEN
       send_data_0d = .FALSE.
       RETURN
    END IF

    ! First copy the data to a three d array with last element 1
    SELECT TYPE (field)
    TYPE IS (real(kind=r4_kind))
       allocate(real(r4_kind) :: field_out(1,1,1))
       select type(field_out)
         type is (real(r4_kind))
           field_out(1, 1, 1) = field
         class default
           call error_mesg('diag_manager_mod::send_data_0d', &
               & 'Error allocating field out as real(r4_kind)', FATAL)
       end select
    TYPE IS (real(kind=r8_kind))
       allocate(real(r8_kind) :: field_out(1,1,1))
       select type(field_out)
         type is (real(r8_kind))
           field_out(1, 1, 1) = field
         class default
           call error_mesg('diag_manager_mod::send_data_0d', &
               & 'Error allocating field out as real(r8_kind)', FATAL)
       end select
    CLASS DEFAULT
       CALL error_mesg ('diag_manager_mod::send_data_0d',&
            & 'The field is not one of the supported types of real(kind=4) or real(kind=8)', FATAL)
    END SELECT

    send_data_0d = diag_send_data(diag_field_id, field_out, time, err_msg=err_msg)
  END FUNCTION send_data_0d

  !> @return true if send is successful
  LOGICAL FUNCTION send_data_1d(diag_field_id, field, time, is_in, mask, rmask, ie_in, weight, err_msg)
    INTEGER, INTENT(in) :: diag_field_id
    CLASS(*), DIMENSION(:), INTENT(in) :: field
    CLASS(*), INTENT(in), OPTIONAL :: weight
    CLASS(*), INTENT(in), DIMENSION(:), OPTIONAL :: rmask
    TYPE (time_type), INTENT(in), OPTIONAL :: time
    INTEGER, INTENT(in), OPTIONAL :: is_in, ie_in
    LOGICAL, INTENT(in), DIMENSION(:), OPTIONAL :: mask
    CHARACTER(len=*), INTENT(out), OPTIONAL :: err_msg

    CLASS(*), ALLOCATABLE :: field_out(:,:,:) !< Local copy of field
    LOGICAL, DIMENSION(SIZE(field(:)), 1, 1) ::  mask_out !< Local copy of mask

    ! If diag_field_id is < 0 it means that this field is not registered, simply return
    IF ( diag_field_id <= 0 ) THEN
       send_data_1d = .FALSE.
       RETURN
    END IF

    ! First copy the data to a three d array with last element 1
    ! type checking done in diag_send_data
    SELECT TYPE (field)
    TYPE IS (real(kind=r4_kind))
       allocate(real(r4_kind) :: field_out(SIZE(field),1,1))
       select type(field_out)
         type is (real(r4_kind))
           field_out(:, 1, 1) = field
         class default
           call error_mesg('diag_manager_mod::send_data_1d', &
               & 'Error allocating field out as real(r4_kind)', FATAL)
       end select
    TYPE IS (real(kind=r8_kind))
       allocate(real(r8_kind) :: field_out(SIZE(field),1,1))
       select type(field_out)
         type is (real(r8_kind))
           field_out(:, 1, 1) = field
         class default
           call error_mesg('diag_manager_mod::send_data_1d', &
               & 'Error allocating field out as real(r8_kind)', FATAL)
       end select
    CLASS DEFAULT
       CALL error_mesg ('diag_manager_mod::send_data_1d',&
            & 'The field is not one of the supported types of real(kind=4) or real(kind=8)', FATAL)
    END SELECT

    ! Default values for mask
    IF ( PRESENT(mask) ) THEN
       mask_out(:, 1, 1) = mask
    ELSE
       mask_out = .TRUE.
    END IF

    IF ( PRESENT(rmask) ) THEN
       SELECT TYPE (rmask)
       TYPE IS (real(kind=r4_kind))
          WHERE (rmask < 0.5_r4_kind) mask_out(:, 1, 1) = .FALSE.
       TYPE IS (real(kind=r8_kind))
          WHERE (rmask < 0.5_r8_kind) mask_out(:, 1, 1) = .FALSE.
       CLASS DEFAULT
          CALL error_mesg ('diag_manager_mod::send_data_1d',&
               & 'The rmask is not one of the supported types of real(kind=4) or real(kind=8)', FATAL)
       END SELECT
    END IF

    IF ( PRESENT(mask) .OR. PRESENT(rmask) ) THEN
       IF ( PRESENT(is_in) .OR. PRESENT(ie_in) ) THEN
          send_data_1d = diag_send_data(diag_field_id, field_out, time, is_in=is_in, js_in=1, ks_in=1,&
               & mask=mask_out, ie_in=ie_in, je_in=1, ke_in=1, weight=weight, err_msg=err_msg)
       ELSE
          send_data_1d = diag_send_data(diag_field_id, field_out, time, mask=mask_out,&
               & weight=weight, err_msg=err_msg)
       END IF
    ELSE
       IF ( PRESENT(is_in) .OR. PRESENT(ie_in) ) THEN
          send_data_1d = diag_send_data(diag_field_id, field_out, time, is_in=is_in, js_in=1, ks_in=1,&
               & ie_in=ie_in, je_in=1, ke_in=1, weight=weight, err_msg=err_msg)
       ELSE
          send_data_1d = diag_send_data(diag_field_id, field_out, time, weight=weight, err_msg=err_msg)
       END IF
    END IF
  END FUNCTION send_data_1d

  !> @return true if send is successful
  LOGICAL FUNCTION send_data_2d(diag_field_id, field, time, is_in, js_in, &
       & mask, rmask, ie_in, je_in, weight, err_msg, on_device)
    INTEGER, INTENT(in) :: diag_field_id
    CLASS(*), INTENT(in), DIMENSION(:,:), TARGET :: field
    CLASS(*), INTENT(in), OPTIONAL :: weight
    TYPE (time_type), INTENT(in), OPTIONAL :: time
    INTEGER, INTENT(in), OPTIONAL :: is_in, js_in, ie_in, je_in
    LOGICAL, INTENT(in), DIMENSION(:,:), OPTIONAL :: mask
    CLASS(*), INTENT(in), DIMENSION(:,:),OPTIONAL, TARGET :: rmask
    CHARACTER(len=*), INTENT(out), OPTIONAL :: err_msg
    LOGICAL, INTENT(in), OPTIONAL :: on_device !< If true, the output buffers are updated on the OpenMP device
                                               !! from field, mask and rmask, which must be contiguous. An array
                                               !! that is on the device is used as it is, so its device copy
                                               !! must be current. An array that is not is copied there for
                                               !! the post. The default is false. It is ignored if OpenMP
                                               !! target regions run on the host. A field that has been posted
                                               !! with it must always be, and it is fatal to post from several
                                               !! host OpenMP threads, or with use_refactored_send or
                                               !! debug_diag_manager. The modern diag manager also does not
                                               !! take posts that it buffers (in blocks, or of a field
                                               !! registered with multiple_send_data).

    CLASS(*), ALLOCATABLE :: field_out(:,:,:) !< Local copy of field
    LOGICAL, DIMENSION(SIZE(field,1),SIZE(field,2),1) ::  mask_out !< Local copy of mask
    REAL(kind=r4_kind), POINTER :: field_r4(:,:), rmask_r4(:,:) !< field or rmask with lower bounds of 1
    REAL(kind=r8_kind), POINTER :: field_r8(:,:), rmask_r8(:,:) !< field or rmask with lower bounds of 1
    LOGICAL :: dev_post !< True if the data were posted from the device
    INTEGER :: i, j, n1, n2

    ! If diag_field_id is < 0 it means that this field is not registered, simply return
    IF ( diag_field_id <= 0 ) THEN
       send_data_2d = .FALSE.
       RETURN
    END IF
    dev_post = .FALSE.
    IF ( PRESENT(on_device) ) dev_post = on_device .AND. device_posts
    n1 = SIZE(field,1)
    n2 = SIZE(field,2)

    ! First copy the data to a three d array with last element 1. For a post from the device, the copies of the
    ! data and the mask are made on the device. Bounds remapping gives the pointers lower bounds of 1, which
    ! nvfortran does not give polymorphic dummies.
    SELECT TYPE (field)
    TYPE IS (real(kind=r4_kind))
       allocate(real(r4_kind) :: field_out(n1,n2,1))
       select type(field_out)
         type is (real(r4_kind))
           IF ( dev_post ) CALL device_alloc_r4_3d(field_out)
           field_r4(1:,1:) => field
           IF ( dev_post ) CALL device_map(field_r4)
           !$omp target teams loop collapse(2) if(dev_post)
           DO j = 1, n2
              DO i = 1, n1
                 field_out(i,j,1) = field_r4(i,j)
              END DO
           END DO
           IF ( dev_post ) CALL device_unmap(field_r4)
         class default
           call error_mesg('diag_manager_mod::send_data_2d', &
               & 'Error allocating field out as real(r4_kind)', FATAL)
       end select
    TYPE IS (real(kind=r8_kind))
       allocate(real(r8_kind) :: field_out(n1,n2,1))
       select type(field_out)
         type is (real(r8_kind))
           IF ( dev_post ) CALL device_alloc_r8_3d(field_out)
           field_r8(1:,1:) => field
           IF ( dev_post ) CALL device_map(field_r8)
           !$omp target teams loop collapse(2) if(dev_post)
           DO j = 1, n2
              DO i = 1, n1
                 field_out(i,j,1) = field_r8(i,j)
              END DO
           END DO
           IF ( dev_post ) CALL device_unmap(field_r8)
         class default
           call error_mesg('diag_manager_mod::send_data_2d', &
               & 'Error allocating field out as real(r8_kind)', FATAL)
       end select
    CLASS DEFAULT
       CALL error_mesg ('diag_manager_mod::send_data_2d',&
            & 'The field is not one of the supported types of real(kind=4) or real(kind=8)', FATAL)
    END SELECT

    ! Default values for mask
    IF ( dev_post ) CALL device_alloc_logical_3d(mask_out)
    IF ( PRESENT(mask) ) THEN
       IF ( dev_post ) CALL device_map(mask)
       !$omp target teams loop collapse(2) if(dev_post)
       DO j = 1, n2
          DO i = 1, n1
             mask_out(i,j,1) = mask(i,j)
          END DO
       END DO
       IF ( dev_post ) CALL device_unmap(mask)
    ELSE
       !$omp target teams loop collapse(2) if(dev_post)
       DO j = 1, n2
          DO i = 1, n1
             mask_out(i,j,1) = .TRUE.
          END DO
       END DO
    END IF

    IF ( PRESENT(rmask) ) THEN
       SELECT TYPE (rmask)
       TYPE IS (real(kind=r4_kind))
          rmask_r4(1:,1:) => rmask
          IF ( dev_post ) CALL device_map(rmask_r4)
          !$omp target teams loop collapse(2) if(dev_post)
          DO j = 1, n2
             DO i = 1, n1
                IF ( rmask_r4(i,j) < 0.5_r4_kind ) mask_out(i,j,1) = .FALSE.
             END DO
          END DO
          IF ( dev_post ) CALL device_unmap(rmask_r4)
       TYPE IS (real(kind=r8_kind))
          rmask_r8(1:,1:) => rmask
          IF ( dev_post ) CALL device_map(rmask_r8)
          !$omp target teams loop collapse(2) if(dev_post)
          DO j = 1, n2
             DO i = 1, n1
                IF ( rmask_r8(i,j) < 0.5_r8_kind ) mask_out(i,j,1) = .FALSE.
             END DO
          END DO
          IF ( dev_post ) CALL device_unmap(rmask_r8)
       CLASS DEFAULT
          CALL error_mesg ('diag_manager_mod::send_data_2d',&
               & 'The rmask is not one of the supported types of real(kind=4) or real(kind=8)', FATAL)
       END SELECT
    END IF

    IF ( PRESENT(mask) .OR. PRESENT(rmask) ) THEN
       send_data_2d = diag_send_data(diag_field_id, field_out, time, is_in=is_in, js_in=js_in, ks_in=1,&
            & mask=mask_out, ie_in=ie_in, je_in=je_in, ke_in=1, weight=weight, err_msg=err_msg, on_device=dev_post)
    ELSE
       send_data_2d = diag_send_data(diag_field_id, field_out, time, is_in=is_in, js_in=js_in, ks_in=1,&
            & ie_in=ie_in, je_in=je_in, ke_in=1, weight=weight, err_msg=err_msg, on_device=dev_post)
    END IF

    IF ( dev_post ) THEN
       SELECT TYPE (field_out)
       TYPE IS (real(kind=r4_kind))
          CALL device_delete_r4_3d(field_out)
       TYPE IS (real(kind=r8_kind))
          CALL device_delete_r8_3d(field_out)
       END SELECT
       CALL device_delete_logical_3d(mask_out)
    END IF
  END FUNCTION send_data_2d

  !> @return true if send is successful
  LOGICAL FUNCTION send_data_3d(diag_field_id, field, time, is_in, js_in, ks_in, &
             & mask, rmask, ie_in, je_in, ke_in, weight, err_msg, on_device)
    INTEGER, INTENT(in) :: diag_field_id
    CLASS(*), DIMENSION(:,:,:), INTENT(in), TARGET :: field
    CLASS(*), INTENT(in), OPTIONAL :: weight
    TYPE (time_type), INTENT(in), OPTIONAL :: time
    INTEGER, INTENT(in), OPTIONAL :: is_in, js_in, ks_in,ie_in,je_in, ke_in
    LOGICAL, DIMENSION(:,:,:), INTENT(in), OPTIONAL :: mask
    CLASS(*), DIMENSION(:,:,:), INTENT(in), OPTIONAL, TARGET :: rmask
    CHARACTER(len=*), INTENT(out), OPTIONAL :: err_msg
    LOGICAL, INTENT(in), OPTIONAL :: on_device !< If true, the output buffers are updated on the OpenMP device
                                               !! from field, mask and rmask, which must be contiguous. An array
                                               !! that is on the device is used as it is, so its device copy
                                               !! must be current. An array that is not is copied there for
                                               !! the post. The default is false. It is ignored if OpenMP
                                               !! target regions run on the host. A field that has been posted
                                               !! with it must always be, and it is fatal to post from several
                                               !! host OpenMP threads, or with use_refactored_send or
                                               !! debug_diag_manager. The modern diag manager also does not
                                               !! take posts that it buffers (in blocks, or of a field
                                               !! registered with multiple_send_data).

    REAL(kind=r4_kind), POINTER :: field_r4(:,:,:), rmask_r4(:,:,:) !< field or rmask with lower bounds of 1
    REAL(kind=r8_kind), POINTER :: field_r8(:,:,:), rmask_r8(:,:,:) !< field or rmask with lower bounds of 1
    LOGICAL :: dev_post  !< True if the data were posted from the device
    LOGICAL :: dev_mask  !< True if the post is from the device and a logical mask was passed
    LOGICAL :: dev_rmask !< True if the post is from the device and an rmask was passed

    ! diag_send_data reads field, mask and rmask in target regions. Copy them to the device for the whole post
    ! if they are not there.
    dev_post = .FALSE. ; dev_mask = .FALSE. ; dev_rmask = .FALSE.
    IF ( PRESENT(on_device) ) THEN
       dev_post = on_device .AND. device_posts
       dev_mask = dev_post .AND. PRESENT(mask)
       dev_rmask = dev_post .AND. PRESENT(rmask)
    END IF
    IF ( dev_post ) THEN
       SELECT TYPE (field)
       TYPE IS (real(kind=r4_kind))
          field_r4(1:,1:,1:) => field
          CALL device_map(field_r4)
       TYPE IS (real(kind=r8_kind))
          field_r8(1:,1:,1:) => field
          CALL device_map(field_r8)
       END SELECT
    END IF
    IF ( dev_mask ) CALL device_map(mask)
    IF ( dev_rmask ) THEN
       SELECT TYPE (rmask)
       TYPE IS (real(kind=r4_kind))
          rmask_r4(1:,1:,1:) => rmask
          CALL device_map(rmask_r4)
       TYPE IS (real(kind=r8_kind))
          rmask_r8(1:,1:,1:) => rmask
          CALL device_map(rmask_r8)
       END SELECT
    END IF

    if (present(mask) .and. present(rmask)) then
      send_data_3d = diag_send_data(diag_field_id, field, time=time, is_in=is_in, js_in=js_in, ks_in=ks_in, &
                               mask=mask, rmask=rmask, ie_in=ie_in, je_in=je_in, ke_in=ke_in, weight=weight, &
                               err_msg=err_msg, on_device=on_device)
    elseif (present(rmask)) then
      send_data_3d = diag_send_data(diag_field_id, field, time=time, is_in=is_in, js_in=js_in, ks_in=ks_in, &
                               rmask=rmask, ie_in=ie_in, je_in=je_in, ke_in=ke_in, weight=weight, err_msg=err_msg, &
                               on_device=on_device)
    elseif (present(mask)) then
      send_data_3d = diag_send_data(diag_field_id, field, time=time, is_in=is_in, js_in=js_in, ks_in=ks_in, &
                               mask=mask, ie_in=ie_in, je_in=je_in, ke_in=ke_in, weight=weight, err_msg=err_msg, &
                               on_device=on_device)
    else
      send_data_3d = diag_send_data(diag_field_id, field, time=time, is_in=is_in, js_in=js_in, ks_in=ks_in, &
                               ie_in=ie_in, je_in=je_in, ke_in=ke_in, weight=weight, err_msg=err_msg, &
                               on_device=on_device)
    endif

    IF ( dev_post ) THEN
       SELECT TYPE (field)
       TYPE IS (real(kind=r4_kind))
          CALL device_unmap(field_r4)
       TYPE IS (real(kind=r8_kind))
          CALL device_unmap(field_r8)
       END SELECT
    END IF
    IF ( dev_mask ) CALL device_unmap(mask)
    IF ( dev_rmask ) THEN
       SELECT TYPE (rmask)
       TYPE IS (real(kind=r4_kind))
          CALL device_unmap(rmask_r4)
       TYPE IS (real(kind=r8_kind))
          CALL device_unmap(rmask_r8)
       END SELECT
    END IF
  END FUNCTION send_data_3d

  !> @return true if send is successful
!TODO documentation, separate the old and new
  LOGICAL FUNCTION diag_send_data(diag_field_id, field, time, is_in, js_in, ks_in, &
             & mask, rmask, ie_in, je_in, ke_in, weight, err_msg, on_device)
    INTEGER, INTENT(in) :: diag_field_id
    CLASS(*), DIMENSION(:,:,:), INTENT(in),TARGET :: field
    CLASS(*), INTENT(in), OPTIONAL :: weight
    TYPE (time_type), INTENT(in), OPTIONAL :: time
    INTEGER, INTENT(in), OPTIONAL :: is_in, js_in, ks_in,ie_in,je_in, ke_in
    LOGICAL, DIMENSION(:,:,:), INTENT(in), OPTIONAL, target :: mask
    CLASS(*), DIMENSION(:,:,:), INTENT(in), OPTIONAL, target :: rmask
    CHARACTER(len=*), INTENT(out), OPTIONAL :: err_msg
    LOGICAL, INTENT(in), OPTIONAL :: on_device !< If true, the output buffers are updated on the OpenMP device
                                               !! from field, mask and rmask, which must be contiguous. An array
                                               !! that is on the device is used as it is, so its device copy
                                               !! must be current. An array that is not is copied there for
                                               !! the post. The default is false. It is ignored if OpenMP
                                               !! target regions run on the host. A field that has been posted
                                               !! with it must always be, and it is fatal to post from several
                                               !! host OpenMP threads, or with use_refactored_send or
                                               !! debug_diag_manager. The modern diag manager also does not
                                               !! take posts that it buffers (in blocks, or of a field
                                               !! registered with multiple_send_data).

    REAL :: weight1
    REAL :: missvalue
    INTEGER :: pow_value
    INTEGER :: ksr, ker
    INTEGER :: i, out_num, file_num, n1, n2, n3, number_of_outputs, ii,f1,f2,f3,f4
    INTEGER :: freq, units, is, js, ks, ie, je, ke, i1, j1,k1, j, k
    INTEGER, DIMENSION(3) :: l_start !< local start indices on 3 axes for regional output
    INTEGER, DIMENSION(3) :: l_end !< local end indices on 3 axes for regional output
    INTEGER   :: hi !< halo size in x direction
    INTEGER   :: hj !< halo size in y direction
    INTEGER   :: twohi !< halo size in x direction
    INTEGER   :: twohj !< halo size in y direction
    INTEGER :: sample !< index along the diurnal time axis
    INTEGER :: day !< components of the current date
    INTEGER :: second !< components of the current date
    INTEGER :: tick !< components of the current date
    INTEGER :: status
    INTEGER :: numthreads
    INTEGER :: active_omp_level
#if defined(_OPENMP)
    INTEGER :: omp_get_num_threads !< OMP function
    INTEGER :: omp_get_level !< OMP function
#endif
    LOGICAL :: average, phys_window, need_compute
    LOGICAL :: reduced_k_range, local_output
    LOGICAL :: time_max, time_min, time_rms, time_sum
    LOGICAL :: missvalue_present
    LOGICAL, ALLOCATABLE, DIMENSION(:,:,:) :: oor_mask
    CHARACTER(len=256) :: err_msg_local
    CHARACTER(len=128) :: error_string, error_string1

    REAL, ALLOCATABLE, DIMENSION(:,:,:) :: field_out !< Local copy of field
    class(*), allocatable, dimension(:,:,:,:) :: field_remap !< 4d remapped array
    logical,  allocatable, dimension(:,:,:,:) :: mask_remap  !< 4d remapped array
    class(*), allocatable, dimension(:,:,:,:) :: rmask_remap !< 4d remapped array
    REAL(kind=r4_kind), POINTER, DIMENSION(:,:,:) :: rmask_ptr_r4 !< A pointer to r4 type of rmask
    REAL(kind=r8_kind), POINTER, DIMENSION(:,:,:) :: rmask_ptr_r8 !<A pointer to r8 type of rmask
    REAL(kind=r4_kind), POINTER, DIMENSION(:,:,:) :: field_ptr_r4 !< field with lower bounds of 1, if r4
    REAL(kind=r8_kind), POINTER, DIMENSION(:,:,:) :: field_ptr_r8 !< field with lower bounds of 1, if r8
    LOGICAL :: any_found !< True if a value of the post counts towards count_0d
    LOGICAL :: oor_found !< True if a value of the post is outside the valid range
    INTEGER :: i_lo, i_hi !< Range in i of the region of regional output, in indices of the post
    INTEGER :: j_lo, j_hi !< Range in j of the region of regional output, in indices of the post
    LOGICAL :: mask_all !< True if the mask of the post does not mask any value
    REAL :: oor_lower !< Lower end of the valid range
    REAL :: oor_upper !< Upper end of the valid range
    REAL :: oor_min !< Smallest value of the post that is not masked
    REAL :: oor_max !< Largest value of the post that is not masked
    LOGICAL :: dev_post !< True if the data were posted from the device
    CHARACTER(len=128) :: reason !< Why a post from the device is not supported

    TYPE(fmsDiagOutfieldIndex_type), ALLOCATABLE:: ofield_index_cfg !<Instance used in calling math functions.
    TYPE(fmsDiagOutfield_type), ALLOCATABLE:: ofield_cfg !<Instance  used in calling math functions.
    LOGICAL :: mf_result !<Logical result returned from some math (buffer udate) functions.

    REAL :: rmask_threshold !< Holds the values 0.5_r4_kind or 0.5_r8_kind, or related threhold values
                            !! needed to be passed to the math/buffer update functions.
    character(len=:), allocatable :: field_name !< Name of the field

    ! If diag_field_id is < 0 it means that this field is not registered, simply return
    IF ( diag_field_id <= 0 ) THEN
       diag_send_data = .FALSE.
       RETURN
    ELSE
       diag_send_data = .TRUE.
    END IF

    IF ( PRESENT(err_msg) ) err_msg = ''
    IF ( .NOT.module_is_initialized ) THEN
       IF ( fms_error_handler('diag_manager_mod::send_data_3d', 'diag_manager NOT initialized', err_msg) ) RETURN
    END IF
    err_msg_local = ''
    ! The following lines are commented out as they have not been included in the code prior to now,
    ! and there are a lot of send_data calls before register_diag_field calls.  A method to do this safely
    ! needs to be developed.
    !
    ! Set first_send_data_call to .FALSE. on first non-static field.
!!$    IF ( .NOT.input_fields(diag_field_id)%static .AND. first_send_data_call ) THEN
!!$       first_send_data_call = .FALSE.
!!$    END IF

    dev_post = .FALSE.
    IF ( PRESENT(on_device) ) dev_post = on_device .AND. device_posts

    ! First copy the data to a three d array. For a post from the device, the copies of the data and the masks
    ! are made on the device.
    n1 = SIZE(field, 1)
    n2 = SIZE(field, 2)
    n3 = SIZE(field, 3)
    ALLOCATE(field_out(SIZE(field,1),SIZE(field,2),SIZE(field,3)), STAT=status)
    IF ( status .NE. 0 ) THEN
       WRITE (err_msg_local, FMT='("Unable to allocate field_out(",I5,",",I5,",",I5,"). (STAT: ",I5,")")')&
            & SIZE(field,1), SIZE(field,2), SIZE(field,3), status
       IF ( fms_error_handler('diag_manager_mod::send_data_3d', err_msg_local, err_msg) ) RETURN
    END IF
    IF ( dev_post ) CALL device_alloc_real_3d(field_out)
    SELECT TYPE (field)
    TYPE IS (real(kind=r4_kind))
       ! Bounds remapping gives the pointer lower bounds of 1 (see rmask_ptr_r4 below).
       field_ptr_r4(1:,1:,1:) => field
       !$omp target teams loop collapse(3) if(dev_post)
       DO k = 1, n3
          DO j = 1, n2
             DO i = 1, n1
                field_out(i,j,k) = field_ptr_r4(i,j,k)
             END DO
          END DO
       END DO
    TYPE IS (real(kind=r8_kind))
       field_ptr_r8(1:,1:,1:) => field
       !$omp target teams loop collapse(3) if(dev_post)
       DO k = 1, n3
          DO j = 1, n2
             DO i = 1, n1
                field_out(i,j,k) = real(field_ptr_r8(i,j,k))
             END DO
          END DO
       END DO
    CLASS DEFAULT
       CALL error_mesg ('diag_manager_mod::send_data_3d',&
            & 'The field is not one of the supported types (real(kind=4) or real(kind=8)). '//&
            & 'If using an integer, please set use_modern_diag=.t. in the diag_manager_nml.', FATAL)
    END SELECT
  ! Split old and modern2023 here
  modern_if: iF (use_modern_diag) then
    field_name = fms_diag_object%fms_get_field_name_from_id(diag_field_id)
    call copy_3d_to_4d(field, field_remap, trim(field_name)//"'s data", dev_post)
    if (present(rmask)) call copy_3d_to_4d(rmask, rmask_remap, trim(field_name)//"'s mask", dev_post)
    if (present(mask)) then
      allocate(mask_remap(1:size(mask,1), 1:size(mask,2), 1:size(mask,3), 1))
      if (dev_post) call device_alloc_logical_4d(mask_remap)
      !$omp target teams loop collapse(3) if(dev_post)
      do k = 1, n3
        do j = 1, n2
          do i = 1, n1
            mask_remap(i,j,k,1) = mask(i,j,k)
          enddo
        enddo
      enddo
    endif
    call fms_diag_object%fms_diag_accept_data(diag_field_id, field_remap, mask_remap, rmask_remap, &
                                                          time, is_in, js_in, ks_in, ie_in, je_in, ke_in, weight, &
                                                          err_msg, on_device=dev_post)
    if (dev_post) then
      call device_delete_real_3d(field_out)
      call device_delete_class_4d(field_remap)
      if (allocated(mask_remap)) call device_delete_logical_4d(mask_remap)
      if (allocated(rmask_remap)) call device_delete_class_4d(rmask_remap)
    endif
    deallocate (field_remap)
    if (allocated(mask_remap)) deallocate(mask_remap)
    if (allocated(rmask_remap)) deallocate(rmask_remap)
  elSE ! modern_if
    ! oor_mask is only used for checking out of range values.
    ALLOCATE(oor_mask(SIZE(field,1),SIZE(field,2),SIZE(field,3)), STAT=status)
    IF ( status .NE. 0 ) THEN
       WRITE (err_msg_local, FMT='("Unable to allocate oor_mask(",I5,",",I5,",",I5,"). (STAT: ",I5,")")')&
            & SIZE(field,1), SIZE(field,2), SIZE(field,3), status
       IF ( fms_error_handler('diag_manager_mod::send_data_3d', err_msg_local, err_msg) ) RETURN
    END IF

    IF ( dev_post ) CALL device_alloc_logical_3d(oor_mask)

    IF ( PRESENT(mask) ) THEN
       !$omp target teams loop collapse(3) if(dev_post)
       DO k = 1, n3
          DO j = 1, n2
             DO i = 1, n1
                oor_mask(i,j,k) = mask(i,j,k)
             END DO
          END DO
       END DO
    ELSE
       !$omp target teams loop collapse(3) if(dev_post)
       DO k = 1, n3
          DO j = 1, n2
             DO i = 1, n1
                oor_mask(i,j,k) = .TRUE.
             END DO
          END DO
       END DO
    END IF

    rmask_ptr_r4  => null()
    rmask_ptr_r8  => null()
    IF ( PRESENT(rmask) ) THEN
       SELECT TYPE (rmask)
       TYPE IS (real(kind=r4_kind))
          rmask_threshold = 0.5_r4_kind
          ! Bounds remapping gives the pointer lower bounds of 1, as an assumed-shape dummy should have.
          ! nvfortran keeps the actual argument's lower bounds for polymorphic dummies, so rmask itself
          ! may not start at 1.
          rmask_ptr_r4(1:,1:,1:) => rmask
          !$omp target teams loop collapse(3) if(dev_post)
          DO k = 1, n3
             DO j = 1, n2
                DO i = 1, n1
                   IF ( rmask_ptr_r4(i,j,k) < 0.5_r4_kind ) oor_mask(i,j,k) = .FALSE.
                END DO
             END DO
          END DO
       TYPE IS (real(kind=r8_kind))
          rmask_threshold = 0.5_r8_kind
          rmask_ptr_r8(1:,1:,1:) => rmask
          !$omp target teams loop collapse(3) if(dev_post)
          DO k = 1, n3
             DO j = 1, n2
                DO i = 1, n1
                   IF ( rmask_ptr_r8(i,j,k) < 0.5_r8_kind ) oor_mask(i,j,k) = .FALSE.
                END DO
             END DO
          END DO
       CLASS DEFAULT
          CALL error_mesg ('diag_manager_mod::send_data_3d',&
               & 'The rmask is not one of the supported types of real(kind=4) or real(kind=8)', FATAL)
       END SELECT
    END IF

    ! send_data works in either one or another of two modes.
    ! 1. Input field is a window (e.g. FMS physics)
    ! 2. Input field includes halo data
    ! It cannot handle a window of data that has halos.
    ! (A field with no windows or halos can be thought of as a special case of either mode.)
    ! The logic for indexing is quite different for these two modes, but is not clearly separated.
    ! If both the beggining and ending indices are present, then field is assumed to have halos.
    ! If only beggining indices are present, then field is assumed to be a window.

    ! There are a number of ways a user could mess up this logic, depending on the combination
    ! of presence/absence of is,ie,js,je. The checks below should catch improper combinations.
    IF ( PRESENT(ie_in) ) THEN
       IF ( .NOT.PRESENT(is_in) ) THEN
          IF ( fms_error_handler('diag_manager_mod::send_data_3d', 'ie_in present without is_in', err_msg) ) THEN
             IF ( dev_post ) CALL device_release(field_out, oor_mask)
             DEALLOCATE(field_out)
             DEALLOCATE(oor_mask)
             RETURN
          END IF
       END IF
       IF ( PRESENT(js_in) .AND. .NOT.PRESENT(je_in) ) THEN
          IF ( fms_error_handler('diag_manager_modsend_data_3d',&
               & 'is_in and ie_in present, but js_in present without je_in', err_msg) ) THEN
             IF ( dev_post ) CALL device_release(field_out, oor_mask)
             DEALLOCATE(field_out)
             DEALLOCATE(oor_mask)
             RETURN
          END IF
       END IF
    END IF
    IF ( PRESENT(je_in) ) THEN
       IF ( .NOT.PRESENT(js_in) ) THEN
          IF ( fms_error_handler('diag_manager_mod::send_data_3d', 'je_in present without js_in', err_msg) ) THEN
             IF ( dev_post ) CALL device_release(field_out, oor_mask)
             DEALLOCATE(field_out)
             DEALLOCATE(oor_mask)
             RETURN
          END IF
       END IF
       IF ( PRESENT(is_in) .AND. .NOT.PRESENT(ie_in) ) THEN
          IF ( fms_error_handler('diag_manager_mod::send_data_3d',&
               & 'js_in and je_in present, but is_in present without ie_in', err_msg)) THEN
             IF ( dev_post ) CALL device_release(field_out, oor_mask)
             DEALLOCATE(field_out)
             DEALLOCATE(oor_mask)
             RETURN
          END IF
       END IF
    END IF

    ! If is, js, or ks not present default them to 1
    is = 1
    js = 1
    ks = 1
    IF ( PRESENT(is_in) ) is = is_in
    IF ( PRESENT(js_in) ) js = js_in
    IF ( PRESENT(ks_in) ) ks = ks_in
    n1 = SIZE(field, 1)
    n2 = SIZE(field, 2)
    n3 = SIZE(field, 3)
    ie = is+n1-1
    je = js+n2-1
    ke = ks+n3-1
    IF ( PRESENT(ie_in) ) ie = ie_in
    IF ( PRESENT(je_in) ) je = je_in
    IF ( PRESENT(ke_in) ) ke = ke_in
    twohi = n1-(ie-is+1)
    IF ( MOD(twohi,2) /= 0 ) THEN
       IF ( fms_error_handler('diag_manager_mod::send_data_3d', 'non-symmetric halos in first dimension', &
          & err_msg) ) THEN
          IF ( dev_post ) CALL device_release(field_out, oor_mask)
          DEALLOCATE(field_out)
          DEALLOCATE(oor_mask)
          RETURN
       END IF
    END IF
    twohj = n2-(je-js+1)
    IF ( MOD(twohj,2) /= 0 ) THEN
       IF ( fms_error_handler('diag_manager_mod::send_data_3d', 'non-symmetric halos in second dimension', &
          & err_msg) ) THEN
          IF ( dev_post ) CALL device_release(field_out, oor_mask)
          DEALLOCATE(field_out)
          DEALLOCATE(oor_mask)
          RETURN
       END IF
    END IF
    hi = twohi/2
    hj = twohj/2

    ! The next line is necessary to ensure that is,ie,js,ie are relative to field(1:,1:)
    ! But this works only when there is no windowing.
    IF ( PRESENT(ie_in) .AND. PRESENT(je_in) ) THEN
       is=1+hi
       ie=n1-hi
       js=1+hj
       je=n2-hj
    END IF

    ! used for field, mask and rmask bounds
    f1=1+hi
    f2=n1-hi
    f3=1+hj
    f4=n2-hj

    ! weight is for time averaging where each time level may has a different weight
    IF ( PRESENT(weight) ) THEN
       SELECT TYPE (weight)
       TYPE IS (real(kind=r4_kind))
          weight1 = weight
       TYPE IS (real(kind=r8_kind))
          weight1 = real(weight)
       CLASS DEFAULT
          CALL error_mesg ('diag_manager_mod::send_data_3d',&
               & 'The weight is not one of the supported types of real(kind=4) or real(kind=8)', FATAL)
       END SELECT
    ELSE
       weight1 = 1.
    END IF

    ! Is there a missing_value?
    missvalue_present = input_fields(diag_field_id)%missing_value_present
    IF ( missvalue_present ) missvalue = input_fields(diag_field_id)%missing_value

    number_of_outputs = input_fields(diag_field_id)%num_output_fields
!$OMP CRITICAL
    input_fields(diag_field_id)%numthreads = 1
    active_omp_level=0
#if defined(_OPENMP)
    input_fields(diag_field_id)%numthreads = omp_get_num_threads()
    input_fields(diag_field_id)%active_omp_level = omp_get_level()
#endif
    numthreads = input_fields(diag_field_id)%numthreads
    active_omp_level = input_fields(diag_field_id)%active_omp_level
!$OMP END CRITICAL

    if(present(time)) input_fields(diag_field_id)%time = time

    ! Issue a warning if any value in field is outside the valid range
    IF ( input_fields(diag_field_id)%range_present ) THEN
       IF ( ISSUE_OOR_WARNINGS .OR. OOR_WARNINGS_FATAL ) THEN
          ! Look for a value outside the range in loops that can run on the device. Only if there is one, the
          ! smallest and largest values are needed for the message.
          oor_lower = input_fields(diag_field_id)%range(1)
          oor_upper = input_fields(diag_field_id)%range(2)
          oor_found = .FALSE.
          IF ( missvalue_present ) THEN
             !$omp target teams loop collapse(3) reduction(.or.:oor_found) map(tofrom: oor_found) if(dev_post)
             DO k=ks, ke
                DO j=f3, f4
                   DO i=f1, f2
                      IF ( oor_mask(i,j,k) .AND. (field_out(i,j,k) < oor_lower .OR. field_out(i,j,k) > oor_upper) &
                           & .AND. field_out(i,j,k) .NE. missvalue ) oor_found = .TRUE.
                   END DO
                END DO
             END DO
          ELSE
             !$omp target teams loop collapse(3) reduction(.or.:oor_found) map(tofrom: oor_found) if(dev_post)
             DO k=ks, ke
                DO j=f3, f4
                   DO i=f1, f2
                      IF ( oor_mask(i,j,k) .AND. (field_out(i,j,k) < oor_lower .OR. field_out(i,j,k) > oor_upper) ) &
                           & oor_found = .TRUE.
                   END DO
                END DO
             END DO
          END IF
          IF ( oor_found ) THEN
             oor_min = HUGE(oor_min)
             oor_max = -HUGE(oor_max)
             !$omp target teams loop collapse(3) reduction(min:oor_min) reduction(max:oor_max) &
             !$omp& map(tofrom: oor_min, oor_max) if(dev_post)
             DO k=ks, ke
                DO j=f3, f4
                   DO i=f1, f2
                      IF ( oor_mask(i,j,k) ) THEN
                         oor_min = MIN(oor_min, field_out(i,j,k))
                         oor_max = MAX(oor_max, field_out(i,j,k))
                      END IF
                   END DO
                END DO
             END DO
             WRITE (error_string, '("[",ES14.5E3,",",ES14.5E3,"]")')&
                  & input_fields(diag_field_id)%range(1:2)
             WRITE (error_string1, '("(Min: ",ES14.5E3,", Max: ",ES14.5E3, ")")') oor_min, oor_max
             IF ( missvalue_present ) THEN
                ! <ERROR STATUS="WARNING/FATAL">
                !   A value for <module_name> in field <field_name> (Min: <min_val>, Max: <max_val>)
                !   is outside the range [<lower_val>,<upper_val>] and not equal to the missing
                !   value.
                ! </ERROR>
                CALL error_mesg('diag_manager_mod::send_data_3d',&
                     & 'A value for '//&
                     &TRIM(input_fields(diag_field_id)%module_name)//' in field '//&
                     &TRIM(input_fields(diag_field_id)%field_name)//' '&
                     &//TRIM(error_string1)//&
                     &' is outside the range '//TRIM(error_string)//',&
                     & and not equal to the missing value.',&
                     &OOR_WARNING)
             ELSE
                ! <ERROR STATUS="WARNING/FATAL">
                !   A value for <module_name> in field <field_name> (Min: <min_val>, Max: <max_val>)
                !   is outside the range [<lower_val>,<upper_val>].
                ! </ERROR>
                CALL error_mesg('diag_manager_mod::send_data_3d',&
                     & 'A value for '//&
                     &TRIM(input_fields(diag_field_id)%module_name)//' in field '//&
                     &TRIM(input_fields(diag_field_id)%field_name)//' '&
                     &//TRIM(error_string1)//&
                     &' is outside the range '//TRIM(error_string)//'.',&
                     &OOR_WARNING)
             END IF
          END IF
       END IF
    END IF

    ! Loop through each output field that depends on this input field
    num_out_fields: DO ii = 1, number_of_outputs
       ! Get index to an output field
       out_num = input_fields(diag_field_id)%output_fields(ii)

      ! is this field output on a local domain only?
       local_output = output_fields(out_num)%local_output
       ! if local_output, does the current PE take part in send_data?
       need_compute = output_fields(out_num)%need_compute

       reduced_k_range = output_fields(out_num)%reduced_k_range

      ! skip all PEs not participating in outputting this field
       IF ( local_output .AND. (.NOT.need_compute) ) CYCLE

       ! Get index to output file for this field
       file_num = output_fields(out_num)%output_file
       IF(file_num == max_files) CYCLE
       ! Output frequency and units for this file is
       freq = files(file_num)%output_freq
       units = files(file_num)%output_units
       ! Is this output field being time averaged?
       average = output_fields(out_num)%time_average
       ! Is this output field the rms?
       ! If so, then average is also .TRUE.
       time_rms = output_fields(out_num)%time_rms
       ! Power value for rms or pow(x) calculations
       pow_value = output_fields(out_num)%pow_value
       ! Looking for max and min value of this field over the sampling interval?
       time_max = output_fields(out_num)%time_max
       time_min = output_fields(out_num)%time_min
       ! Sum output over time interval
       time_sum = output_fields(out_num)%time_sum
       IF ( output_fields(out_num)%total_elements > SIZE(field_out(f1:f2,f3:f4,ks:ke)) ) THEN
          output_fields(out_num)%phys_window = .TRUE.
       ELSE
          output_fields(out_num)%phys_window = .FALSE.
       END IF
       phys_window = output_fields(out_num)%phys_window
       ! The buffers of a field posted from the device live on the device: its first post copies the buffer there,
       ! and from then on the device copy holds the current values. count_0d stays on the host.
       IF ( dev_post ) THEN
          reason = device_post_unsupported(numthreads, active_omp_level)
          IF ( LEN_TRIM(reason) > 0 ) CALL error_mesg('diag_manager_mod::send_data', 'module/output_field '//&
               & TRIM(input_fields(diag_field_id)%module_name)//'/'//TRIM(output_fields(out_num)%output_name)//&
               & ' cannot be posted from the device: '//TRIM(reason), FATAL)
          IF ( .NOT.output_fields(out_num)%buffer_on_device ) THEN
             ASSOCIATE (b => output_fields(out_num)%buffer)
                !$omp target enter data map(to: b)
             END ASSOCIATE
             ! The counts of a variable mask are on the device with the buffer (they only exist for a time average)
             IF ( input_fields(diag_field_id)%mask_variant .AND. average ) THEN
                ASSOCIATE (b => output_fields(out_num)%counter)
                   !$omp target enter data map(to: b)
                END ASSOCIATE
             END IF
             output_fields(out_num)%buffer_on_device = .TRUE.
          END IF
          output_fields(out_num)%buffer_host_current = .FALSE.
       ELSE IF ( output_fields(out_num)%buffer_on_device ) THEN
          CALL error_mesg('diag_manager_mod::send_data', 'module/output_field '//&
               & TRIM(input_fields(diag_field_id)%module_name)//'/'//TRIM(output_fields(out_num)%output_name)//&
               & ' has been posted from the device, so it must always be posted with on_device=.true.', FATAL)
       END IF
       IF ( need_compute ) THEN
          l_start = output_fields(out_num)%output_grid%l_start_indx
          l_end = output_fields(out_num)%output_grid%l_end_indx
          ! The same range as scalars, for loops that can run on the device
          i_lo = l_start(1)+hi
          i_hi = l_end(1)+hi
          j_lo = l_start(2)+hj
          j_hi = l_end(2)+hj
       END IF

       ! compute the diurnal index
       sample = 1
       IF ( PRESENT(time) ) THEN
          CALL get_time(time,second,day,tick) ! current date
          sample = floor( (second+real(tick)/get_ticks_per_second()) &
                       & * output_fields(out_num)%n_diurnal_samples/SECONDS_PER_DAY) + 1
       END IF

       ! Get the vertical layer start and end index.
       IF ( reduced_k_range ) THEN
!----------
!ug support
          if (output_fields(out_num)%reduced_k_unstruct) then
             f3 = output_fields(out_num)%output_grid%l_start_indx(2)
             f4 = output_fields(out_num)%output_grid%l_end_indx(2)
             js = 1
             je = f4 - f3 + 1
          endif
          l_start(3) = output_fields(out_num)%output_grid%l_start_indx(3)
          l_end(3) = output_fields(out_num)%output_grid%l_end_indx(3)
!----------
       END IF
       ksr= l_start(3)
       ker= l_end(3)

       ! Initialize output time for fields output every time step
       IF ( freq == EVERY_TIME .AND. .NOT.output_fields(out_num)%static ) THEN
          IF (PRESENT(time)) THEN
             IF ( numthreads .ne. 1 .or. active_omp_level .gt. 1) THEN
                ! Openmp parallel region:
                ! Outputs will be done in diag_send_complete
                ! Always overwrite next_output so that this will be used in files
                IF ( time > output_fields(out_num)%last_output ) THEN
                   output_fields(out_num)%next_output = time
                END IF
             ELSE
                ! Non-openmp parallel region:
                ! Outputs will be done in this function
                ! Only overwrite next_output time when it is equal to last_output
                IF ( output_fields(out_num)%next_output == output_fields(out_num)%last_output ) THEN
                   output_fields(out_num)%next_output = time
                END IF
             END IF
          ELSE IF ( output_fields(out_num)%next_output == output_fields(out_num)%last_output ) THEN
             WRITE (error_string,'(a,"/",a)')&
                & TRIM(input_fields(diag_field_id)%module_name),&
                & TRIM(output_fields(out_num)%output_name)
             IF ( fms_error_handler('diag_manager_mod::send_data_3d', 'module/output_field '//TRIM(error_string)//&
                & ', time must be present when output frequency = EVERY_TIME', err_msg)) THEN
                IF ( dev_post ) CALL device_release(field_out, oor_mask)
                DEALLOCATE(field_out)
                DEALLOCATE(oor_mask)
                RETURN
             END IF
          END IF
       END IF
       IF ( .NOT.output_fields(out_num)%static .AND. .NOT.PRESENT(time) ) THEN
          WRITE (error_string,'(a,"/",a)')&
               & TRIM(input_fields(diag_field_id)%module_name), &
               & TRIM(output_fields(out_num)%output_name)
          IF ( fms_error_handler('diag_manager_mod::send_data_3d', 'module/output_field '//TRIM(error_string)//&
               & ', time must be present for nonstatic field', err_msg)) THEN
             IF ( dev_post ) CALL device_release(field_out, oor_mask)
             DEALLOCATE(field_out)
             DEALLOCATE(oor_mask)
             RETURN
          END IF
       END IF

       ! Is it time to output for this field; CAREFUL ABOUT > vs >= HERE
       !--- The fields send out within openmp parallel region will be written out in
       !--- diag_send_complete.
       IF ( (numthreads == 1) .AND. (active_omp_level.LE.1) ) then
          IF ( .NOT.output_fields(out_num)%static .AND. freq /= END_OF_RUN ) THEN
             IF ( time > output_fields(out_num)%next_output ) THEN
                ! A non-static field that has skipped a time level is an error
                IF ( time > output_fields(out_num)%next_next_output .AND. freq > 0 ) THEN
                   IF ( mpp_pe() .EQ. mpp_root_pe() ) THEN
                      WRITE (error_string,'(a,"/",a)')&
                           & TRIM(input_fields(diag_field_id)%module_name), &
                           & TRIM(output_fields(out_num)%output_name)
                      IF ( fms_error_handler('diag_manager_mod::send_data_3d', 'module/output_field '//&
                           & TRIM(error_string)//' is skipped one time level in output data', err_msg)) THEN
                         IF ( dev_post ) CALL device_release(field_out, oor_mask)
                         DEALLOCATE(field_out)
                         DEALLOCATE(oor_mask)
                         RETURN
                      END IF
                   END IF
                END IF

                status = writing_field(out_num, .FALSE., error_string, time)
                IF(status == -1) THEN
                   IF ( mpp_pe() .EQ. mpp_root_pe() ) THEN
                      IF(fms_error_handler('diag_manager_mod::send_data_3d','module/output_field '//TRIM(error_string)&
                           & //', write EMPTY buffer', err_msg)) THEN
                         IF ( dev_post ) CALL device_release(field_out, oor_mask)
                         DEALLOCATE(field_out)
                         DEALLOCATE(oor_mask)
                         RETURN
                      END IF
                   END IF
                END IF
             END IF  !time > output_fields(out_num)%next_output
          END IF  !.not.output_fields(out_num)%static .and. freq /= END_OF_RUN
          ! Finished output of previously buffered data, now deal with buffering new data
       END IF

       if (present(time)) then
         !! If the last_output is greater than the time passed in, it is not time to start averaging the data
         if (output_fields(out_num)%last_output > time) CYCLE
       endif

       IF ( .NOT.output_fields(out_num)%static .AND. .NOT.need_compute .AND. debug_diag_manager ) THEN
          CALL check_bounds_are_exact_dynamic(out_num, diag_field_id, Time, err_msg=err_msg_local)
          IF ( err_msg_local /= '' ) THEN
             IF ( fms_error_handler('diag_manager_mod::send_data_3d', err_msg_local, err_msg) ) THEN
                IF ( dev_post ) CALL device_release(field_out, oor_mask)
                DEALLOCATE(field_out)
                DEALLOCATE(oor_mask)
                RETURN
             END IF
          END IF
       END IF

      IF (USE_REFACTORED_SEND) THEN
         ALLOCATE( ofield_index_cfg )
         CALL ofield_index_cfg%initialize( is, js, ks, ie, je, ke, &
                &  hi, hj,  f1, f2, f3, f4)

         ALLOCATE( ofield_cfg )
         CALL ofield_cfg%initialize( input_fields(diag_field_id), output_fields(out_num), PRESENT(mask), freq)

        IF ( average ) THEN
            !!TODO (Future work): the copy that is filed_out should not be necessary
            mf_result = fieldbuff_update(ofield_cfg, ofield_index_cfg, field_out, sample, &
               & output_fields(out_num)%buffer, output_fields(out_num)%counter ,output_fields(out_num)%buff_bounds,&
               & output_fields(out_num)%count_0d(sample), output_fields(out_num)%num_elements(sample), &
               & mask, weight1 ,missvalue, &
               & input_fields(diag_field_id)%numthreads, input_fields(diag_field_id)%active_omp_level,&
               & input_fields(diag_field_id)%issued_mask_ignore_warning, &
               & l_start, l_end, err_msg, err_msg_local )
            IF (mf_result .eqv. .FALSE.) THEN
              DEALLOCATE(ofield_index_cfg)
              DEALLOCATE(ofield_cfg)
               IF ( dev_post ) CALL device_release(field_out, oor_mask)
               DEALLOCATE(field_out)
               DEALLOCATE(oor_mask)
               RETURN
            END IF
        ELSE !!NOT AVERAGE
            mf_result = fieldbuff_copy_fieldvals(ofield_cfg, ofield_index_cfg, field_out, sample, &
               & output_fields(out_num)%buffer, output_fields(out_num)%buff_bounds , &
               & output_fields(out_num)%count_0d(sample), &
               & mask, missvalue, l_start, l_end, err_msg, err_msg_local)
            IF (mf_result .eqv. .FALSE.) THEN
              DEALLOCATE(ofield_index_cfg)
              DEALLOCATE(ofield_cfg)
               IF ( dev_post ) CALL device_release(field_out, oor_mask)
               DEALLOCATE(field_out)
               DEALLOCATE(oor_mask)
               RETURN
            END IF
        END IF

        IF ( output_fields(out_num)%static .AND. .NOT.need_compute .AND. debug_diag_manager ) THEN
          CALL check_bounds_are_exact_static(out_num, diag_field_id, err_msg=err_msg_local)
          IF ( err_msg_local /= '' ) THEN
              IF ( fms_error_handler('diag_manager_mod::send_data_3d', err_msg_local, err_msg)) THEN
                IF ( dev_post ) CALL device_release(field_out, oor_mask)
                DEALLOCATE(field_out)
                DEALLOCATE(oor_mask)
                RETURN
              END IF
          END IF
        END IF

        !!TODO: (Discusssion) One of the calls below will not compile depending
        !! on the value of REAL. This is to the mixed use of REAL, R4, R8 and CLASS(*)
        !! in send_data_3d. A copy of rmask can be made to avoid but it would be wasteful.
        !! The option used for now is that the original code to copy missing values is
        !!  is used at the end of this procedure.
        !IF ( PRESENT(rmask)  .AND. missvalue_present ) THEN
        !  SELECT TYPE (rmask)
        !  TYPE IS (real(kind=r4_kind))
        !  call fieldbuff_copy_missvals(ofield_cfg, ofield_index_cfg, &
        !  & output_fields(out_num)%buffer, sample, &
        !  & l_start, l_end, rmask_ptr_r4, rmask_threshold, missvalue)
        !  TYPE IS (real(kind=r8_kind))
        !    call fieldbuff_copy_missvals(ofield_cfg, ofield_index_cfg, &
        !    & output_fields(out_num)%buffer, sample, &
       !     & l_start, l_end, rmask_ptr_r8, rmask_threshold, missvalue)
        !  CLASS DEFAULT
        !    CALL error_mesg ('diag_manager_mod::send_data_3d',&
         !     & 'The rmask is not one of the supported types of real(kind=4) or real(kind=8)', FATAL)
        !  END SELECT
       !END IF

        IF(ALLOCATED(ofield_index_cfg)) THEN
          DEALLOCATE(ofield_index_cfg)
        ENDIF
        IF(ALLOCATED(ofield_cfg)) THEN
          DEALLOCATE(ofield_cfg)
        ENDIF

      ELSE  !! END USE_REFACTORED_SEND; Don''t use CYCLE option.

       ! Take care of submitted field data
       IF ( average ) THEN
          IF ( input_fields(diag_field_id)%mask_variant ) THEN
             IF ( need_compute ) THEN
                WRITE (error_string,'(a,"/",a)')  &
                     & TRIM(input_fields(diag_field_id)%module_name), &
                     & TRIM(output_fields(out_num)%output_name)
                IF ( fms_error_handler('diag_manager_mod::send_data_3d', 'module/output_field '//TRIM(error_string)//&
                     & ', regional output NOT supported with mask_variant', err_msg)) THEN
                   IF ( dev_post ) CALL device_release(field_out, oor_mask)
                   DEALLOCATE(field_out)
                   DEALLOCATE(oor_mask)
                   RETURN
                END IF
             END IF

             ! Should reduced_k_range data be supported with the mask_variant option   ?????
             ! If not, error message should be produced and the reduced_k_range loop below eliminated
             IF ( PRESENT(mask) ) THEN
                IF ( missvalue_present ) THEN
                   IF ( debug_diag_manager ) THEN
                      CALL update_bounds(out_num, is-hi, ie-hi, js-hj, je-hj, ks, ke)
                      CALL check_out_of_bounds(out_num, diag_field_id, err_msg=err_msg_local)
                      IF ( err_msg_local /= '' ) THEN
                         IF ( fms_error_handler('diag_manager_mod::send_data_3d', err_msg_local, err_msg) ) THEN
                            IF ( dev_post ) CALL device_release(field_out, oor_mask)
                            DEALLOCATE(field_out)
                            DEALLOCATE(oor_mask)
                            RETURN
                         END IF
                      END IF
                   END IF
                   IF( numthreads>1 .AND. phys_window ) then
                      IF ( reduced_k_range ) THEN
                         DO k= ksr, ker
                            k1= k - ksr + 1
                            DO j=js, je
                               DO i=is, ie
                                  IF ( mask(i-is+1+hi, j-js+1+hj, k) ) THEN
                                     IF ( pow_value /= 1 ) THEN
                                        output_fields(out_num)%buffer(i-hi,j-hj,k1,sample) =&
                                             & output_fields(out_num)%buffer(i-hi,j-hj,k1,sample) +&
                                             & (field_out(i-is+1+hi, j-js+1+hj, k) * weight1)**(pow_value)
                                     ELSE
                                        output_fields(out_num)%buffer(i-hi,j-hj,k1,sample) =&
                                             & output_fields(out_num)%buffer(i-hi,j-hj,k1,sample) +&
                                             & field_out(i-is+1+hi, j-js+1+hj, k) * weight1
                                     END IF
                                     output_fields(out_num)%counter(i-hi,j-hj,k1,sample) =&
                                          & output_fields(out_num)%counter(i-hi,j-hj,k1,sample) + weight1
                                  END IF
                               END DO
                            END DO
                         END DO
                      ELSE
                         DO k=ks, ke
                            DO j=js, je
                               DO i=is, ie
                                  IF ( mask(i-is+1+hi, j-js+1+hj, k) ) THEN
                                     IF ( pow_value /= 1 ) THEN
                                        output_fields(out_num)%buffer(i-hi,j-hj,k,sample) =&
                                             & output_fields(out_num)%buffer(i-hi,j-hj,k,sample) +&
                                             & (field_out(i-is+1+hi,j-js+1+hj,k)*weight1)**(pow_value)
                                     ELSE
                                        output_fields(out_num)%buffer(i-hi,j-hj,k,sample) =&
                                             & output_fields(out_num)%buffer(i-hi,j-hj,k,sample) +&
                                             & field_out(i-is+1+hi,j-js+1+hj,k)*weight1
                                     END IF
                                     output_fields(out_num)%counter(i-hi,j-hj,k,sample) =&
                                          &output_fields(out_num)%counter(i-hi,j-hj,k,sample) + weight1
                                  END IF
                               END DO
                            END DO
                         END DO
                      END IF
                   ELSE
! Device posts (one host thread) need no critical, in which nvfortran 26.9 compiles a target loop sequentially
                      IF ( dev_post ) THEN
                         IF ( reduced_k_range ) THEN
                            ASSOCIATE (buf => output_fields(out_num)%buffer, cnt => output_fields(out_num)%counter)
                            !$omp target teams loop collapse(3)
                            DO k = ksr, ker
                               DO j = js, je
                                  DO i = is, ie
                                     IF ( mask(i-is+1+hi, j-js+1+hj, k) ) THEN
                                        IF ( pow_value /= 1 ) THEN
                                           buf(i-hi,j-hj,k-ksr+1,sample) =&
                                                & buf(i-hi,j-hj,k-ksr+1,sample) +&
                                                & (field_out(i-is+1+hi, j-js+1+hj, k) * weight1)**(pow_value)
                                        ELSE
                                           buf(i-hi,j-hj,k-ksr+1,sample) =&
                                                & buf(i-hi,j-hj,k-ksr+1,sample) +&
                                                & field_out(i-is+1+hi, j-js+1+hj, k) * weight1
                                        END IF
                                        cnt(i-hi,j-hj,k-ksr+1,sample) = cnt(i-hi,j-hj,k-ksr+1,sample) + weight1
                                     END IF
                                  END DO
                               END DO
                            END DO
                            END ASSOCIATE
                         ELSE
                            ASSOCIATE (buf => output_fields(out_num)%buffer, cnt => output_fields(out_num)%counter)
                            !$omp target teams loop collapse(3)
                            DO k=ks, ke
                               DO j=js, je
                                  DO i=is, ie
                                     IF ( mask(i-is+1+hi, j-js+1+hj, k) ) THEN
                                        IF ( pow_value /= 1 ) THEN
                                           buf(i-hi,j-hj,k,sample) =&
                                                & buf(i-hi,j-hj,k,sample) +&
                                                & (field_out(i-is+1+hi,j-js+1+hj,k)*weight1)**(pow_value)
                                        ELSE
                                           buf(i-hi,j-hj,k,sample) =&
                                                & buf(i-hi,j-hj,k,sample) +&
                                                & field_out(i-is+1+hi,j-js+1+hj,k)*weight1
                                        END IF
                                        cnt(i-hi,j-hj,k,sample) = cnt(i-hi,j-hj,k,sample) + weight1
                                     END IF
                                  END DO
                               END DO
                            END DO
                            END ASSOCIATE
                         END IF
                      ELSE
!$OMP CRITICAL
                         IF ( reduced_k_range ) THEN
                            ASSOCIATE (buf => output_fields(out_num)%buffer, cnt => output_fields(out_num)%counter)
                            DO k = ksr, ker
                               DO j = js, je
                                  DO i = is, ie
                                     IF ( mask(i-is+1+hi, j-js+1+hj, k) ) THEN
                                        IF ( pow_value /= 1 ) THEN
                                           buf(i-hi,j-hj,k-ksr+1,sample) =&
                                                & buf(i-hi,j-hj,k-ksr+1,sample) +&
                                                & (field_out(i-is+1+hi, j-js+1+hj, k) * weight1)**(pow_value)
                                        ELSE
                                           buf(i-hi,j-hj,k-ksr+1,sample) =&
                                                & buf(i-hi,j-hj,k-ksr+1,sample) +&
                                                & field_out(i-is+1+hi, j-js+1+hj, k) * weight1
                                        END IF
                                        cnt(i-hi,j-hj,k-ksr+1,sample) = cnt(i-hi,j-hj,k-ksr+1,sample) + weight1
                                     END IF
                                  END DO
                               END DO
                            END DO
                            END ASSOCIATE
                         ELSE
                            ASSOCIATE (buf => output_fields(out_num)%buffer, cnt => output_fields(out_num)%counter)
                            DO k=ks, ke
                               DO j=js, je
                                  DO i=is, ie
                                     IF ( mask(i-is+1+hi, j-js+1+hj, k) ) THEN
                                        IF ( pow_value /= 1 ) THEN
                                           buf(i-hi,j-hj,k,sample) =&
                                                & buf(i-hi,j-hj,k,sample) +&
                                                & (field_out(i-is+1+hi,j-js+1+hj,k)*weight1)**(pow_value)
                                        ELSE
                                           buf(i-hi,j-hj,k,sample) =&
                                                & buf(i-hi,j-hj,k,sample) +&
                                                & field_out(i-is+1+hi,j-js+1+hj,k)*weight1
                                        END IF
                                        cnt(i-hi,j-hj,k,sample) = cnt(i-hi,j-hj,k,sample) + weight1
                                     END IF
                                  END DO
                               END DO
                            END DO
                            END ASSOCIATE
                         END IF
!$OMP END CRITICAL
                      END IF
                   END IF
                ELSE
                   WRITE (error_string,'(a,"/",a)')&
                        & TRIM(input_fields(diag_field_id)%module_name), &
                        & TRIM(output_fields(out_num)%output_name)
                   IF(fms_error_handler('diag_manager_mod::send_data_3d', 'module/output_field '//TRIM(error_string)//&
                        & ', variable mask but no missing value defined', err_msg)) THEN
                      IF ( dev_post ) CALL device_release(field_out, oor_mask)
                      DEALLOCATE(field_out)
                      DEALLOCATE(oor_mask)
                      RETURN
                   END IF
                END IF
             ELSE  ! no mask present
                WRITE (error_string,'(a,"/",a)')&
                     & TRIM(input_fields(diag_field_id)%module_name), &
                     & TRIM(output_fields(out_num)%output_name)
                IF(fms_error_handler('diag_manager_mod::send_data_3d','module/output_field '//TRIM(error_string)//&
                     & ', variable mask but no mask given', err_msg)) THEN
                   IF ( dev_post ) CALL device_release(field_out, oor_mask)
                   DEALLOCATE(field_out)
                   DEALLOCATE(oor_mask)
                   RETURN
                END IF
             END IF
          ELSE ! mask_variant=false
             IF ( PRESENT(mask) ) THEN
                IF ( missvalue_present ) THEN
                   IF ( need_compute ) THEN
                      IF (numthreads>1 .AND. phys_window) then
                         DO k = l_start(3), l_end(3)
                            k1 = k-l_start(3)+1
                            DO j = js, je
                               DO i = is, ie
                                  IF ( l_start(1)+hi <= i .AND. i <= l_end(1)+hi .AND. l_start(2)+hj <= j .AND. &
                                     & j <= l_end(2)+hj ) THEN
                                     i1 = i-l_start(1)-hi+1
                                     j1=  j-l_start(2)-hj+1
                                     IF ( mask(i-is+1+hi, j-js+1+hj, k) ) THEN
                                        IF ( pow_value /= 1 ) THEN
                                           output_fields(out_num)%buffer(i1,j1,k1,sample) =&
                                                & output_fields(out_num)%buffer(i1,j1,k1,sample) +&
                                                & (field_out(i-is+1+hi,j-js+1+hj,k) * weight1)**(pow_value)
                                        ELSE
                                           output_fields(out_num)%buffer(i1,j1,k1,sample) =&
                                                & output_fields(out_num)%buffer(i1,j1,k1,sample) +&
                                                & field_out(i-is+1+hi,j-js+1+hj,k) * weight1
                                        END IF
                                     ELSE
                                        output_fields(out_num)%buffer(i1,j1,k1,sample) = missvalue
                                     END IF
                                  END IF
                               END DO
                            END DO
                         END DO
                      ELSE
! Device posts (one host thread) need no critical, in which nvfortran 26.9 compiles a target loop sequentially
                         IF ( dev_post ) THEN
                            ASSOCIATE (buf => output_fields(out_num)%buffer)
                            !$omp target teams loop collapse(3)
                            DO k = ksr, ker
                               DO j = js, je
                                  DO i = is, ie
                                     IF ( i_lo <= i .AND. i <= i_hi .AND. j_lo <= j .AND. j <= j_hi ) THEN
                                        IF ( mask(i-is+1+hi, j-js+1+hj, k) ) THEN
                                           IF ( pow_value /= 1 ) THEN
                                              buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) =&
                                                   & buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) +&
                                                   & (field_out(i-is+1+hi,j-js+1+hj,k) * weight1)**(pow_value)
                                           ELSE
                                              buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) =&
                                                   & buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) +&
                                                   & field_out(i-is+1+hi,j-js+1+hj,k) * weight1
                                           END IF
                                        ELSE
                                           buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) = missvalue
                                        END IF
                                     END IF
                                  END DO
                               END DO
                            END DO
                            END ASSOCIATE
                         ELSE
!$OMP CRITICAL
                            ASSOCIATE (buf => output_fields(out_num)%buffer)
                            DO k = ksr, ker
                               DO j = js, je
                                  DO i = is, ie
                                     IF ( i_lo <= i .AND. i <= i_hi .AND. j_lo <= j .AND. j <= j_hi ) THEN
                                        IF ( mask(i-is+1+hi, j-js+1+hj, k) ) THEN
                                           IF ( pow_value /= 1 ) THEN
                                              buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) =&
                                                   & buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) +&
                                                   & (field_out(i-is+1+hi,j-js+1+hj,k) * weight1)**(pow_value)
                                           ELSE
                                              buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) =&
                                                   & buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) +&
                                                   & field_out(i-is+1+hi,j-js+1+hj,k) * weight1
                                           END IF
                                        ELSE
                                           buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) = missvalue
                                        END IF
                                     END IF
                                  END DO
                               END DO
                            END DO
                            END ASSOCIATE
!$OMP END CRITICAL
                         END IF
                      ENDIF
!$OMP CRITICAL
                      ! The number of points of the region in this post, as the loops over them would count
                      output_fields(out_num)%num_elements(sample) = output_fields(out_num)%num_elements(sample) + &
                           & MAX(0, MIN(ie, i_hi) - MAX(is, i_lo) + 1) * MAX(0, MIN(je, j_hi) - MAX(js, j_lo) + 1) &
                           & * (l_end(3) - l_start(3) + 1)
!$OMP END CRITICAL
                   ELSE IF ( reduced_k_range ) THEN
                      IF (numthreads>1 .AND. phys_window) then
                         DO k=ksr, ker
                            k1 = k - ksr + 1
                            DO j=js, je
                               DO i=is, ie
                                  IF ( mask(i-is+1+hi,j-js+1+hj,k) ) THEN
                                     IF ( pow_value /= 1 ) THEN
                                        output_fields(out_num)%buffer(i-hi,j-hj,k1,sample) =&
                                             & output_fields(out_num)%buffer(i-hi,j-hj,k1,sample) +&
                                             & (field_out(i-is+1+hi,j-js+1+hj,k) * weight1)**(pow_value)
                                     ELSE
                                        output_fields(out_num)%buffer(i-hi,j-hj,k1,sample) =&
                                             & output_fields(out_num)%buffer(i-hi,j-hj,k1,sample) +&
                                             & field_out(i-is+1+hi,j-js+1+hj,k) * weight1
                                     END IF
                                  ELSE
                                     output_fields(out_num)%buffer(i-hi,j-hj,k1,sample)= missvalue
                                  END IF
                               END DO
                            END DO
                         END DO
                      ELSE
! Device posts (one host thread) need no critical, in which nvfortran 26.9 compiles a target loop sequentially
                         IF ( dev_post ) THEN
                            ASSOCIATE (buf => output_fields(out_num)%buffer)
                            !$omp target teams loop collapse(3)
                            DO k = ksr, ker
                               DO j = js, je
                                  DO i = is, ie
                                     IF ( mask(i-is+1+hi,j-js+1+hj,k) ) THEN
                                        IF ( pow_value /= 1 ) THEN
                                           buf(i-hi,j-hj,k-ksr+1,sample) =&
                                                & buf(i-hi,j-hj,k-ksr+1,sample) +&
                                                & (field_out(i-is+1+hi,j-js+1+hj,k) * weight1)**(pow_value)
                                        ELSE
                                           buf(i-hi,j-hj,k-ksr+1,sample) =&
                                                & buf(i-hi,j-hj,k-ksr+1,sample) +&
                                                & field_out(i-is+1+hi,j-js+1+hj,k) * weight1
                                        END IF
                                     ELSE
                                        buf(i-hi,j-hj,k-ksr+1,sample)= missvalue
                                     END IF
                                  END DO
                               END DO
                            END DO
                            END ASSOCIATE
                         ELSE
!$OMP CRITICAL
                            ASSOCIATE (buf => output_fields(out_num)%buffer)
                            DO k = ksr, ker
                               DO j = js, je
                                  DO i = is, ie
                                     IF ( mask(i-is+1+hi,j-js+1+hj,k) ) THEN
                                        IF ( pow_value /= 1 ) THEN
                                           buf(i-hi,j-hj,k-ksr+1,sample) =&
                                                & buf(i-hi,j-hj,k-ksr+1,sample) +&
                                                & (field_out(i-is+1+hi,j-js+1+hj,k) * weight1)**(pow_value)
                                        ELSE
                                           buf(i-hi,j-hj,k-ksr+1,sample) =&
                                                & buf(i-hi,j-hj,k-ksr+1,sample) +&
                                                & field_out(i-is+1+hi,j-js+1+hj,k) * weight1
                                        END IF
                                     ELSE
                                        buf(i-hi,j-hj,k-ksr+1,sample)= missvalue
                                     END IF
                                  END DO
                               END DO
                            END DO
                            END ASSOCIATE
!$OMP END CRITICAL
                         END IF
                      END IF
                   ELSE
                      IF ( debug_diag_manager ) THEN
                         CALL update_bounds(out_num, is-hi, ie-hi, js-hj, je-hj, ks, ke)
                         CALL check_out_of_bounds(out_num, diag_field_id, err_msg=err_msg_local)
                         IF ( err_msg_local /= '' ) THEN
                            IF ( fms_error_handler('diag_manager_mod::send_data_3d', err_msg_local, err_msg) ) THEN
                               IF ( dev_post ) CALL device_release(field_out, oor_mask)
                               DEALLOCATE(field_out)
                               DEALLOCATE(oor_mask)
                               RETURN
                            END IF
                         END IF
                      END IF
                      IF (numthreads>1 .AND. phys_window) then
                         DO k=ks, ke
                            DO j=js, je
                               DO i=is, ie
                                  IF ( mask(i-is+1+hi,j-js+1+hj,k) ) THEN
                                     IF ( pow_value /= 1 ) THEN
                                        output_fields(out_num)%buffer(i-hi,j-hj,k,sample) =&
                                             & output_fields(out_num)%buffer(i-hi,j-hj,k,sample) +&
                                             & (field_out(i-is+1+hi,j-js+1+hj,k) * weight1)**(pow_value)
                                     ELSE
                                        output_fields(out_num)%buffer(i-hi,j-hj,k,sample) =&
                                             & output_fields(out_num)%buffer(i-hi,j-hj,k,sample) +&
                                             & field_out(i-is+1+hi,j-js+1+hj,k) * weight1
                                     END IF
                                  ELSE
                                     output_fields(out_num)%buffer(i-hi,j-hj,k,sample)= missvalue
                                  END IF
                               END DO
                            END DO
                         END DO
                      ELSE
! Device posts (one host thread) need no critical, in which nvfortran 26.9 compiles a target loop sequentially
                         IF ( dev_post ) THEN
                            ASSOCIATE (buf => output_fields(out_num)%buffer)
                            !$omp target teams loop collapse(3)
                            DO k=ks, ke
                               DO j=js, je
                                  DO i=is, ie
                                     IF ( mask(i-is+1+hi,j-js+1+hj,k) ) THEN
                                        IF ( pow_value /= 1 ) THEN
                                           buf(i-hi,j-hj,k,sample) =&
                                                & buf(i-hi,j-hj,k,sample) +&
                                                & (field_out(i-is+1+hi,j-js+1+hj,k) * weight1)**(pow_value)
                                        ELSE
                                           buf(i-hi,j-hj,k,sample) =&
                                                & buf(i-hi,j-hj,k,sample) +&
                                                & field_out(i-is+1+hi,j-js+1+hj,k) * weight1
                                        END IF
                                     ELSE
                                        buf(i-hi,j-hj,k,sample)= missvalue
                                     END IF
                                  END DO
                               END DO
                            END DO
                            END ASSOCIATE
                         ELSE
!$OMP CRITICAL
                            ASSOCIATE (buf => output_fields(out_num)%buffer)
                            DO k=ks, ke
                               DO j=js, je
                                  DO i=is, ie
                                     IF ( mask(i-is+1+hi,j-js+1+hj,k) ) THEN
                                        IF ( pow_value /= 1 ) THEN
                                           buf(i-hi,j-hj,k,sample) =&
                                                & buf(i-hi,j-hj,k,sample) +&
                                                & (field_out(i-is+1+hi,j-js+1+hj,k) * weight1)**(pow_value)
                                        ELSE
                                           buf(i-hi,j-hj,k,sample) =&
                                                & buf(i-hi,j-hj,k,sample) +&
                                                & field_out(i-is+1+hi,j-js+1+hj,k) * weight1
                                        END IF
                                     ELSE
                                        buf(i-hi,j-hj,k,sample)= missvalue
                                     END IF
                                  END DO
                               END DO
                            END DO
                            END ASSOCIATE
!$OMP END CRITICAL
                         END IF
                      END IF
                   END IF
! Device posts (one host thread) need no critical, in which nvfortran 26.9 compiles a target loop sequentially
                   IF ( dev_post ) THEN
                      IF ( need_compute .AND. .NOT.phys_window ) THEN
                         ! Count this post if any value of the region counts (as ANY() would), in a loop that can run on
                         ! the device, where the mask of a post from the device lives
                         any_found = .FALSE.
                         !$omp target teams loop collapse(3) reduction(.or.:any_found) &
                         !$omp& map(tofrom: any_found)
                         DO k = l_start(3), l_end(3)
                            DO j = l_start(2)+hj, l_end(2)+hj
                               DO i = l_start(1)+hi, l_end(1)+hi
                                  IF ( mask(i,j,k) ) any_found = .TRUE.
                               END DO
                            END DO
                         END DO
                         IF ( any_found ) output_fields(out_num)%count_0d(sample) =&
                              & output_fields(out_num)%count_0d(sample) + weight1
                      ELSE
                         ! Count this post if any value counts (as ANY() would), in a loop that can run on the device
                         any_found = .FALSE.
                         !$omp target teams loop collapse(3) reduction(.or.:any_found) map(tofrom: any_found)
                         DO k=ks, ke
                            DO j=f3, f4
                               DO i=f1, f2
                                  IF ( mask(i,j,k) ) any_found = .TRUE.
                               END DO
                            END DO
                         END DO
                         IF ( any_found ) output_fields(out_num)%count_0d(sample) =&
                              & output_fields(out_num)%count_0d(sample)+weight1
                      END IF
                   ELSE
!$OMP CRITICAL
                      IF ( need_compute .AND. .NOT.phys_window ) THEN
                         ! Count this post if any value of the region counts (as ANY() would), in a loop that can run on
                         ! the device, where the mask of a post from the device lives
                         any_found = .FALSE.
                         DO k = l_start(3), l_end(3)
                            DO j = l_start(2)+hj, l_end(2)+hj
                               DO i = l_start(1)+hi, l_end(1)+hi
                                  IF ( mask(i,j,k) ) any_found = .TRUE.
                               END DO
                            END DO
                         END DO
                         IF ( any_found ) output_fields(out_num)%count_0d(sample) =&
                              & output_fields(out_num)%count_0d(sample) + weight1
                      ELSE
                         ! Count this post if any value counts (as ANY() would), in a loop that can run on the device
                         any_found = .FALSE.
                         DO k=ks, ke
                            DO j=f3, f4
                               DO i=f1, f2
                                  IF ( mask(i,j,k) ) any_found = .TRUE.
                               END DO
                            END DO
                         END DO
                         IF ( any_found ) output_fields(out_num)%count_0d(sample) =&
                              & output_fields(out_num)%count_0d(sample)+weight1
                      END IF
!$OMP END CRITICAL
                   END IF

                ELSE ! missing value NOT present
                   ! The root PE warns once. The mask is only looked at if a warning could be issued, so that a post
                   ! from the device needs the reduction only then.
                   IF ( mpp_pe() .EQ. mpp_root_pe() ) THEN
                      IF ( .NOT.input_fields(diag_field_id)%issued_mask_ignore_warning ) THEN
                         mask_all = .TRUE.
                         !$omp target teams loop collapse(3) reduction(.and.:mask_all) &
                         !$omp& map(tofrom: mask_all) if(dev_post)
                         DO k=ks, ke
                            DO j=f3, f4
                               DO i=f1, f2
                                  IF ( .NOT.mask(i,j,k) ) mask_all = .FALSE.
                               END DO
                            END DO
                         END DO
                         IF ( .NOT.mask_all ) THEN
                            ! <ERROR STATUS="WARNING">
                            !   Mask will be ignored since missing values were not specified for field <field_name>
                            !   in module <module_name>
                            ! </ERROR>
                            CALL error_mesg('diag_manager_mod::send_data_3d',&
                                 & 'Mask will be ignored since missing values were not specified for field '//&
                                 & trim(input_fields(diag_field_id)%field_name)//' in module '//&
                                 & trim(input_fields(diag_field_id)%module_name), WARNING)
                            input_fields(diag_field_id)%issued_mask_ignore_warning = .TRUE.
                         END IF
                      END IF
                   END IF
                   IF ( need_compute ) THEN
                      IF (numthreads>1 .AND. phys_window) then
                         DO j = js, je
                            DO i = is, ie
                               IF ( l_start(1)+hi <= i .AND. i <= l_end(1)+hi .AND. l_start(2)+hj <= j .AND. &
                                  & j <= l_end(2)+hj ) THEN
                                  i1 = i-l_start(1)-hi+1
                                  j1 =  j-l_start(2)-hj+1
                                  IF ( pow_value /= 1 ) THEN
                                     output_fields(out_num)%buffer(i1,j1,:,sample)= &
                                          & output_fields(out_num)%buffer(i1,j1,:,sample)+ &
                                          & (field_out(i-is+1+hi,j-js+1+hj,l_start(3):l_end(3))*weight1)**(pow_value)
                                  ELSE
                                     output_fields(out_num)%buffer(i1,j1,:,sample)= &
                                          & output_fields(out_num)%buffer(i1,j1,:,sample)+ &
                                          & field_out(i-is+1+hi,j-js+1+hj,l_start(3):l_end(3))*weight1
                                  END IF
                               END IF
                            END DO
                         END DO
                      ELSE
! Device posts (one host thread) need no critical, in which nvfortran 26.9 compiles a target loop sequentially
                         IF ( dev_post ) THEN
                            ASSOCIATE (buf => output_fields(out_num)%buffer)
                            !$omp target teams loop collapse(3)
                            DO k = ksr, ker
                               DO j = js, je
                                  DO i = is, ie
                                     IF ( i_lo <= i .AND. i <= i_hi .AND. j_lo <= j .AND. j <= j_hi ) THEN
                                        IF ( pow_value /= 1 ) THEN
                                           buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) = &
                                                & buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) + &
                                                & (field_out(i-is+1+hi,j-js+1+hj,k)*weight1)**(pow_value)
                                        ELSE
                                           buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) = &
                                                & buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) + &
                                                & field_out(i-is+1+hi,j-js+1+hj,k)*weight1
                                        END IF
                                     END IF
                                  END DO
                               END DO
                            END DO
                            END ASSOCIATE
                         ELSE
!$OMP CRITICAL
                            ASSOCIATE (buf => output_fields(out_num)%buffer)
                            DO k = ksr, ker
                               DO j = js, je
                                  DO i = is, ie
                                     IF ( i_lo <= i .AND. i <= i_hi .AND. j_lo <= j .AND. j <= j_hi ) THEN
                                        IF ( pow_value /= 1 ) THEN
                                           buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) = &
                                                & buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) + &
                                                & (field_out(i-is+1+hi,j-js+1+hj,k)*weight1)**(pow_value)
                                        ELSE
                                           buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) = &
                                                & buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) + &
                                                & field_out(i-is+1+hi,j-js+1+hj,k)*weight1
                                        END IF
                                     END IF
                                  END DO
                               END DO
                            END DO
                            END ASSOCIATE
!$OMP END CRITICAL
                         END IF
                      END IF
!$OMP CRITICAL
                      DO j = js, je
                         DO i = is, ie
                            IF ( l_start(1)+hi <= i .AND. i <= l_end(1)+hi .AND. l_start(2)+hj <= j .AND. &
                               & j <= l_end(2)+hj ) THEN
                               output_fields(out_num)%num_elements(sample)=&
                                    & output_fields(out_num)%num_elements(sample)+l_end(3)-l_start(3)+1

                            END IF
                         END DO
                      END DO
!$OMP END CRITICAL
                   ELSE IF ( reduced_k_range ) THEN
                      IF (numthreads>1 .AND. phys_window) then
                         ksr= l_start(3)
                         ker= l_end(3)
                         IF ( pow_value /= 1 ) THEN
                            output_fields(out_num)%buffer(is-hi:ie-hi,js-hj:je-hj,:,sample) =&
                                 & output_fields(out_num)%buffer(is-hi:ie-hi,js-hj:je-hj,:,sample) +&
                                 & (field_out(f1:f2,f3:f4,ksr:ker)*weight1)**(pow_value)
                         ELSE
                            output_fields(out_num)%buffer(is-hi:ie-hi,js-hj:je-hj,:,sample) =&
                                 & output_fields(out_num)%buffer(is-hi:ie-hi,js-hj:je-hj,:,sample) +&
                                 & field_out(f1:f2,f3:f4,ksr:ker)*weight1
                         END IF
                      ELSE
! Device posts (one host thread) need no critical, in which nvfortran 26.9 compiles a target loop sequentially
                         IF ( dev_post ) THEN
                            ksr= l_start(3)
                            ker= l_end(3)
                            ASSOCIATE (buf => output_fields(out_num)%buffer)
                            !$omp target teams loop collapse(3)
                            DO k = ksr, ker
                               DO j = js, je
                                  DO i = is, ie
                                     IF ( pow_value /= 1 ) THEN
                                        buf(i-hi,j-hj,k-ksr+1,sample) = buf(i-hi,j-hj,k-ksr+1,sample) + &
                                             & (field_out(i-is+1+hi,j-js+1+hj,k)*weight1)**(pow_value)
                                     ELSE
                                        buf(i-hi,j-hj,k-ksr+1,sample) = buf(i-hi,j-hj,k-ksr+1,sample) + &
                                             & field_out(i-is+1+hi,j-js+1+hj,k)*weight1
                                     END IF
                                  END DO
                               END DO
                            END DO
                            END ASSOCIATE
                         ELSE
!$OMP CRITICAL
                            ksr= l_start(3)
                            ker= l_end(3)
                            ASSOCIATE (buf => output_fields(out_num)%buffer)
                            DO k = ksr, ker
                               DO j = js, je
                                  DO i = is, ie
                                     IF ( pow_value /= 1 ) THEN
                                        buf(i-hi,j-hj,k-ksr+1,sample) = buf(i-hi,j-hj,k-ksr+1,sample) + &
                                             & (field_out(i-is+1+hi,j-js+1+hj,k)*weight1)**(pow_value)
                                     ELSE
                                        buf(i-hi,j-hj,k-ksr+1,sample) = buf(i-hi,j-hj,k-ksr+1,sample) + &
                                             & field_out(i-is+1+hi,j-js+1+hj,k)*weight1
                                     END IF
                                  END DO
                               END DO
                            END DO
                            END ASSOCIATE
!$OMP END CRITICAL
                         END IF
                      END IF
                   ELSE
                      IF ( debug_diag_manager ) THEN
                         CALL update_bounds(out_num, is-hi, ie-hi, js-hj, je-hj, ks, ke)
                         CALL check_out_of_bounds(out_num, diag_field_id, err_msg=err_msg_local)
                         IF ( err_msg_local /= '') THEN
                            IF ( fms_error_handler('diag_manager_mod::send_data_3d', err_msg_local, err_msg) ) THEN
                               IF ( dev_post ) CALL device_release(field_out, oor_mask)
                               DEALLOCATE(field_out)
                               DEALLOCATE(oor_mask)
                               RETURN
                            END IF
                         END IF
                      END IF
                      IF (numthreads>1 .AND. phys_window) then
                         IF ( pow_value /= 1 ) THEN
                            output_fields(out_num)%buffer(is-hi:ie-hi,js-hj:je-hj,ks:ke,sample) =&
                                 & output_fields(out_num)%buffer(is-hi:ie-hi,js-hj:je-hj,ks:ke,sample) +&
                                 & (field_out(f1:f2,f3:f4,ks:ke)*weight1)**(pow_value)
                         ELSE
                            output_fields(out_num)%buffer(is-hi:ie-hi,js-hj:je-hj,ks:ke,sample) =&
                                 & output_fields(out_num)%buffer(is-hi:ie-hi,js-hj:je-hj,ks:ke,sample) +&
                                 & field_out(f1:f2,f3:f4,ks:ke)*weight1
                         END IF
                      ELSE
! Device posts (one host thread) need no critical, in which nvfortran 26.9 compiles a target loop sequentially
                         IF ( dev_post ) THEN
                            ASSOCIATE (buf => output_fields(out_num)%buffer)
                            !$omp target teams loop collapse(3)
                            DO k=ks, ke
                               DO j=js, je
                                  DO i=is, ie
                                     IF ( pow_value /= 1 ) THEN
                                        buf(i-hi,j-hj,k,sample) = buf(i-hi,j-hj,k,sample) +&
                                             & (field_out(i-is+1+hi,j-js+1+hj,k)*weight1)**(pow_value)
                                     ELSE
                                        buf(i-hi,j-hj,k,sample) = buf(i-hi,j-hj,k,sample) +&
                                             & field_out(i-is+1+hi,j-js+1+hj,k)*weight1
                                     END IF
                                  END DO
                               END DO
                            END DO
                            END ASSOCIATE
                         ELSE
!$OMP CRITICAL
                            ASSOCIATE (buf => output_fields(out_num)%buffer)
                            DO k=ks, ke
                               DO j=js, je
                                  DO i=is, ie
                                     IF ( pow_value /= 1 ) THEN
                                        buf(i-hi,j-hj,k,sample) = buf(i-hi,j-hj,k,sample) +&
                                             & (field_out(i-is+1+hi,j-js+1+hj,k)*weight1)**(pow_value)
                                     ELSE
                                        buf(i-hi,j-hj,k,sample) = buf(i-hi,j-hj,k,sample) +&
                                             & field_out(i-is+1+hi,j-js+1+hj,k)*weight1
                                     END IF
                                  END DO
                               END DO
                            END DO
                            END ASSOCIATE
!$OMP END CRITICAL
                         END IF
                      END IF
                   END IF
!$OMP CRITICAL
                   IF ( .NOT.phys_window ) output_fields(out_num)%count_0d(sample) =&
                        & output_fields(out_num)%count_0d(sample) + weight1
!$OMP END CRITICAL
                END IF
             ELSE ! mask NOT present
                IF ( missvalue_present ) THEN
                   IF ( need_compute ) THEN
                      if( numthreads>1 .AND. phys_window ) then
                         DO k = l_start(3), l_end(3)
                            k1 = k - l_start(3) + 1
                            DO j = js, je
                               DO i = is, ie
                                  IF ( l_start(1)+hi <= i .AND. i <= l_end(1)+hi .AND. l_start(2)+hj <= j .AND. &
                                     & j <= l_end(2)+hj) THEN
                                     i1 = i-l_start(1)-hi+1
                                     j1=  j-l_start(2)-hj+1
                                     IF ( field_out(i-is+1+hi,j-js+1+hj,k) /= missvalue ) THEN
                                        IF ( pow_value /= 1 ) THEN
                                           output_fields(out_num)%buffer(i1,j1,k1,sample) =&
                                                & output_fields(out_num)%buffer(i1,j1,k1,sample) +&
                                                & (field_out(i-is+1+hi,j-js+1+hj,k) * weight1)**(pow_value)
                                        ELSE
                                           output_fields(out_num)%buffer(i1,j1,k1,sample) =&
                                                & output_fields(out_num)%buffer(i1,j1,k1,sample) +&
                                                & field_out(i-is+1+hi,j-js+1+hj,k) * weight1
                                        END IF
                                     ELSE
                                        output_fields(out_num)%buffer(i1,j1,k1,sample) = missvalue
                                     END IF
                                  END IF
                               END DO
                            END DO
                         END DO
                      ELSE
! Device posts (one host thread) need no critical, in which nvfortran 26.9 compiles a target loop sequentially
                         IF ( dev_post ) THEN
                            ASSOCIATE (buf => output_fields(out_num)%buffer)
                            !$omp target teams loop collapse(3)
                            DO k = ksr, ker
                               DO j = js, je
                                  DO i = is, ie
                                     IF ( i_lo <= i .AND. i <= i_hi .AND. j_lo <= j .AND. j <= j_hi ) THEN
                                        IF ( field_out(i-is+1+hi,j-js+1+hj,k) /= missvalue ) THEN
                                           IF ( pow_value /= 1 ) THEN
                                              buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) =&
                                                   & buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) +&
                                                   & (field_out(i-is+1+hi,j-js+1+hj,k) * weight1)**(pow_value)
                                           ELSE
                                              buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) =&
                                                   & buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) +&
                                                   & field_out(i-is+1+hi,j-js+1+hj,k) * weight1
                                           END IF
                                        ELSE
                                           buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) = missvalue
                                        END IF
                                     END IF
                                  END DO
                               END DO
                            END DO
                            END ASSOCIATE
                         ELSE
!$OMP CRITICAL
                            ASSOCIATE (buf => output_fields(out_num)%buffer)
                            DO k = ksr, ker
                               DO j = js, je
                                  DO i = is, ie
                                     IF ( i_lo <= i .AND. i <= i_hi .AND. j_lo <= j .AND. j <= j_hi ) THEN
                                        IF ( field_out(i-is+1+hi,j-js+1+hj,k) /= missvalue ) THEN
                                           IF ( pow_value /= 1 ) THEN
                                              buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) =&
                                                   & buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) +&
                                                   & (field_out(i-is+1+hi,j-js+1+hj,k) * weight1)**(pow_value)
                                           ELSE
                                              buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) =&
                                                   & buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) +&
                                                   & field_out(i-is+1+hi,j-js+1+hj,k) * weight1
                                           END IF
                                        ELSE
                                           buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) = missvalue
                                        END IF
                                     END IF
                                  END DO
                               END DO
                            END DO
                            END ASSOCIATE
!$OMP END CRITICAL
                         END IF
                      END IF
! Device posts (one host thread) need no critical, in which nvfortran 26.9 compiles a target loop sequentially
                      IF ( dev_post ) THEN
                         ! The number of points of the region in this post, as the loops over them would count
                         output_fields(out_num)%num_elements(sample) = output_fields(out_num)%num_elements(sample) + &
                              & MAX(0, MIN(ie, i_hi) - MAX(is, i_lo) + 1) * MAX(0, MIN(je, j_hi) - MAX(js, j_lo) + 1) &
                              & * (l_end(3) - l_start(3) + 1)
                         IF ( .NOT.phys_window ) THEN
                            ! Count this post if any value counts (as the early exit did), in a loop that can run on the
                            ! device
                            any_found = .FALSE.
                            !$omp target teams loop collapse(3) reduction(.or.:any_found) &
                            !$omp& map(tofrom: any_found)
                            DO k = ksr, ker
                               DO j = l_start(2)+hj, l_end(2)+hj
                                  DO i = l_start(1)+hi, l_end(1)+hi
                                     IF ( field_out(i,j,k) /= missvalue ) any_found = .TRUE.
                                  END DO
                               END DO
                            END DO
                            IF ( any_found ) output_fields(out_num)%count_0d(sample) = &
                                 & output_fields(out_num)%count_0d(sample) + weight1
                         END IF
                      ELSE
!$OMP CRITICAL
                         ! The number of points of the region in this post, as the loops over them would count
                         output_fields(out_num)%num_elements(sample) = output_fields(out_num)%num_elements(sample) + &
                              & MAX(0, MIN(ie, i_hi) - MAX(is, i_lo) + 1) * MAX(0, MIN(je, j_hi) - MAX(js, j_lo) + 1) &
                              & * (l_end(3) - l_start(3) + 1)
                         IF ( .NOT.phys_window ) THEN
                            ! Count this post if any value counts (as the early exit did), in a loop that can run on the
                            ! device
                            any_found = .FALSE.
                            DO k = ksr, ker
                               DO j = l_start(2)+hj, l_end(2)+hj
                                  DO i = l_start(1)+hi, l_end(1)+hi
                                     IF ( field_out(i,j,k) /= missvalue ) any_found = .TRUE.
                                  END DO
                               END DO
                            END DO
                            IF ( any_found ) output_fields(out_num)%count_0d(sample) = &
                                 & output_fields(out_num)%count_0d(sample) + weight1
                         END IF
!$OMP END CRITICAL
                      END IF
                   ELSE IF ( reduced_k_range ) THEN
                      if( numthreads>1 .AND. phys_window ) then
                         ksr= l_start(3)
                         ker= l_end(3)
                         DO k = ksr, ker
                            k1 = k - ksr + 1
                            DO j=js, je
                               DO i=is, ie
                                  IF ( field_out(i-is+1+hi,j-js+1+hj,k) /= missvalue ) THEN
                                     IF ( pow_value /= 1 ) THEN
                                        output_fields(out_num)%buffer(i-hi,j-hj,k1,sample) =&
                                             & output_fields(out_num)%buffer(i-hi,j-hj,k1,sample) +&
                                             & (field_out(i-is+1+hi,j-js+1+hj,k) * weight1)**(pow_value)
                                     ELSE
                                        output_fields(out_num)%buffer(i-hi,j-hj,k1,sample) =&
                                             & output_fields(out_num)%buffer(i-hi,j-hj,k1,sample) +&
                                             & field_out(i-is+1+hi,j-js+1+hj,k) * weight1
                                     END IF
                                  ELSE
                                     output_fields(out_num)%buffer(i-hi,j-hj,k1,sample) = missvalue
                                  END IF
                               END DO
                            END DO
                         END DO
                      else
! Device posts (one host thread) need no critical, in which nvfortran 26.9 compiles a target loop sequentially
                         IF ( dev_post ) THEN
                            ksr= l_start(3)
                            ker= l_end(3)
                            ASSOCIATE (buf => output_fields(out_num)%buffer)
                            !$omp target teams loop collapse(3)
                            DO k = ksr, ker
                               DO j = js, je
                                  DO i = is, ie
                                     IF ( field_out(i-is+1+hi,j-js+1+hj,k) /= missvalue ) THEN
                                        IF ( pow_value /= 1 ) THEN
                                           buf(i-hi,j-hj,k-ksr+1,sample) =&
                                                & buf(i-hi,j-hj,k-ksr+1,sample) +&
                                                & (field_out(i-is+1+hi,j-js+1+hj,k) * weight1)**(pow_value)
                                        ELSE
                                           buf(i-hi,j-hj,k-ksr+1,sample) =&
                                                & buf(i-hi,j-hj,k-ksr+1,sample) +&
                                                & field_out(i-is+1+hi,j-js+1+hj,k) * weight1
                                        END IF
                                     ELSE
                                        buf(i-hi,j-hj,k-ksr+1,sample) = missvalue
                                     END IF
                                  END DO
                               END DO
                            END DO
                            END ASSOCIATE
                         ELSE
!$OMP CRITICAL
                            ksr= l_start(3)
                            ker= l_end(3)
                            ASSOCIATE (buf => output_fields(out_num)%buffer)
                            DO k = ksr, ker
                               DO j = js, je
                                  DO i = is, ie
                                     IF ( field_out(i-is+1+hi,j-js+1+hj,k) /= missvalue ) THEN
                                        IF ( pow_value /= 1 ) THEN
                                           buf(i-hi,j-hj,k-ksr+1,sample) =&
                                                & buf(i-hi,j-hj,k-ksr+1,sample) +&
                                                & (field_out(i-is+1+hi,j-js+1+hj,k) * weight1)**(pow_value)
                                        ELSE
                                           buf(i-hi,j-hj,k-ksr+1,sample) =&
                                                & buf(i-hi,j-hj,k-ksr+1,sample) +&
                                                & field_out(i-is+1+hi,j-js+1+hj,k) * weight1
                                        END IF
                                     ELSE
                                        buf(i-hi,j-hj,k-ksr+1,sample) = missvalue
                                     END IF
                                  END DO
                               END DO
                            END DO
                            END ASSOCIATE
!$OMP END CRITICAL
                         END IF
                      END IF
! Device posts (one host thread) need no critical, in which nvfortran 26.9 compiles a target loop sequentially
                      IF ( dev_post ) THEN
                         ! Count this post if any value counts (as the early exit did), in a loop that can run on the
                         ! device
                         any_found = .FALSE.
                         !$omp target teams loop collapse(3) reduction(.or.:any_found) map(tofrom: any_found)
                         DO k = ksr, ker
                            DO j = f3, f4
                               DO i = f1, f2
                                  IF ( field_out(i,j,k) /= missvalue ) any_found = .TRUE.
                               END DO
                            END DO
                         END DO
                         IF ( any_found ) output_fields(out_num)%count_0d(sample) = &
                              & output_fields(out_num)%count_0d(sample) + weight1
                      ELSE
!$OMP CRITICAL
                         ! Count this post if any value counts (as the early exit did), in a loop that can run on the
                         ! device
                         any_found = .FALSE.
                         DO k = ksr, ker
                            DO j = f3, f4
                               DO i = f1, f2
                                  IF ( field_out(i,j,k) /= missvalue ) any_found = .TRUE.
                               END DO
                            END DO
                         END DO
                         IF ( any_found ) output_fields(out_num)%count_0d(sample) = &
                              & output_fields(out_num)%count_0d(sample) + weight1
!$OMP END CRITICAL
                      END IF
                   ELSE
                      IF ( debug_diag_manager ) THEN
                         CALL update_bounds(out_num, is-hi, ie-hi, js-hj, je-hj, ks, ke)
                         CALL check_out_of_bounds(out_num, diag_field_id, err_msg=err_msg_local)
                         IF ( err_msg_local /= '' ) THEN
                            IF ( fms_error_handler('diag_manager_mod::send_data_3d', err_msg_local, err_msg) ) THEN
                               IF ( dev_post ) CALL device_release(field_out, oor_mask)
                               DEALLOCATE(field_out)
                               DEALLOCATE(oor_mask)
                               RETURN
                            END IF
                         END IF
                      END IF
                      IF( numthreads > 1 .AND. phys_window ) then
                         DO k=ks, ke
                            DO j=js, je
                               DO i=is, ie
                                  IF ( field_out(i-is+1+hi,j-js+1+hj,k) /= missvalue )  THEN
                                     IF ( pow_value /= 1 ) THEN
                                        output_fields(out_num)%buffer(i-hi,j-hj,k,sample) =&
                                             & output_fields(out_num)%buffer(i-hi,j-hj,k,sample) +&
                                             & (field_out(i-is+1+hi,j-js+1+hj,k) * weight1)**(pow_value)
                                     ELSE
                                        output_fields(out_num)%buffer(i-hi,j-hj,k,sample) =&
                                             & output_fields(out_num)%buffer(i-hi,j-hj,k,sample) +&
                                             & field_out(i-is+1+hi,j-js+1+hj,k) * weight1
                                     END IF
                                  ELSE
                                     output_fields(out_num)%buffer(i-hi,j-hj,k,sample) = missvalue
                                  END IF
                               END DO
                            END DO
                         END DO
                      ELSE
! Device posts (one host thread) need no critical, in which nvfortran 26.9 compiles a target loop sequentially
                         IF ( dev_post ) THEN
                            ASSOCIATE (buf => output_fields(out_num)%buffer)
                            !$omp target teams loop collapse(3)
                            DO k=ks, ke
                               DO j=js, je
                                  DO i=is, ie
                                     IF ( field_out(i-is+1+hi,j-js+1+hj,k) /= missvalue )  THEN
                                        IF ( pow_value /= 1 ) THEN
                                           buf(i-hi,j-hj,k,sample) =&
                                                & buf(i-hi,j-hj,k,sample) +&
                                                & (field_out(i-is+1+hi,j-js+1+hj,k) * weight1)**(pow_value)
                                        ELSE
                                           buf(i-hi,j-hj,k,sample) =&
                                                & buf(i-hi,j-hj,k,sample) +&
                                                & field_out(i-is+1+hi,j-js+1+hj,k) * weight1
                                        END IF
                                     ELSE
                                        buf(i-hi,j-hj,k,sample) = missvalue
                                     END IF
                                  END DO
                               END DO
                            END DO
                            END ASSOCIATE
                         ELSE
!$OMP CRITICAL
                            ASSOCIATE (buf => output_fields(out_num)%buffer)
                            DO k=ks, ke
                               DO j=js, je
                                  DO i=is, ie
                                     IF ( field_out(i-is+1+hi,j-js+1+hj,k) /= missvalue )  THEN
                                        IF ( pow_value /= 1 ) THEN
                                           buf(i-hi,j-hj,k,sample) =&
                                                & buf(i-hi,j-hj,k,sample) +&
                                                & (field_out(i-is+1+hi,j-js+1+hj,k) * weight1)**(pow_value)
                                        ELSE
                                           buf(i-hi,j-hj,k,sample) =&
                                                & buf(i-hi,j-hj,k,sample) +&
                                                & field_out(i-is+1+hi,j-js+1+hj,k) * weight1
                                        END IF
                                     ELSE
                                        buf(i-hi,j-hj,k,sample) = missvalue
                                     END IF
                                  END DO
                               END DO
                            END DO
                            END ASSOCIATE
!$OMP END CRITICAL
                         END IF
                      END IF
! Device posts (one host thread) need no critical, in which nvfortran 26.9 compiles a target loop sequentially
                      IF ( dev_post ) THEN
                         ! Count this post if any value counts (as ANY() would), in a loop that can run on the device
                         any_found = .FALSE.
                         !$omp target teams loop collapse(3) reduction(.or.:any_found) map(tofrom: any_found)
                         DO k=ks, ke
                            DO j=f3, f4
                               DO i=f1, f2
                                  IF ( field_out(i,j,k) /= missvalue ) any_found = .TRUE.
                               END DO
                            END DO
                         END DO
                         IF ( any_found ) output_fields(out_num)%count_0d(sample) =&
                              & output_fields(out_num)%count_0d(sample)+weight1
                      ELSE
!$OMP CRITICAL
                         ! Count this post if any value counts (as ANY() would), in a loop that can run on the device
                         any_found = .FALSE.
                         DO k=ks, ke
                            DO j=f3, f4
                               DO i=f1, f2
                                  IF ( field_out(i,j,k) /= missvalue ) any_found = .TRUE.
                               END DO
                            END DO
                         END DO
                         IF ( any_found ) output_fields(out_num)%count_0d(sample) =&
                              & output_fields(out_num)%count_0d(sample)+weight1
!$OMP END CRITICAL
                      END IF
                   END IF
                ELSE ! no missing value defined, No mask
                   IF ( need_compute ) THEN
                      IF( numthreads > 1 .AND. phys_window ) then
                         DO j = js, je
                            DO i = is, ie
                               IF ( l_start(1)+hi <= i .AND. i <= l_end(1)+hi .AND. l_start(2)+hj <= j .AND. &
                                  & j <= l_end(2)+hj ) THEN
                                  i1 = i-l_start(1)-hi+1
                                  j1=  j-l_start(2)-hj+1
                                  IF ( pow_value /= 1 ) THEN
                                     output_fields(out_num)%buffer(i1,j1,:,sample)= &
                                          & output_fields(out_num)%buffer(i1,j1,:,sample) +&
                                          & (field_out(i-is+1+hi,j-js+1+hj,l_start(3):l_end(3))*weight1)**(pow_value)
                                  ELSE
                                     output_fields(out_num)%buffer(i1,j1,:,sample)= &
                                          & output_fields(out_num)%buffer(i1,j1,:,sample) +&
                                          & field_out(i-is+1+hi,j-js+1+hj,l_start(3):l_end(3))*weight1
                                  END IF
                               END IF
                            END DO
                         END DO
                      ELSE
! Device posts (one host thread) need no critical, in which nvfortran 26.9 compiles a target loop sequentially
                         IF ( dev_post ) THEN
                            ASSOCIATE (buf => output_fields(out_num)%buffer)
                            !$omp target teams loop collapse(3)
                            DO k = ksr, ker
                               DO j = js, je
                                  DO i = is, ie
                                     IF ( i_lo <= i .AND. i <= i_hi .AND. j_lo <= j .AND. j <= j_hi ) THEN
                                        IF ( pow_value /= 1 ) THEN
                                           buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) = &
                                                & buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) + &
                                                & (field_out(i-is+1+hi,j-js+1+hj,k)*weight1)**(pow_value)
                                        ELSE
                                           buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) = &
                                                & buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) + &
                                                & field_out(i-is+1+hi,j-js+1+hj,k)*weight1
                                        END IF
                                     END IF
                                  END DO
                               END DO
                            END DO
                            END ASSOCIATE
                         ELSE
!$OMP CRITICAL
                            ASSOCIATE (buf => output_fields(out_num)%buffer)
                            DO k = ksr, ker
                               DO j = js, je
                                  DO i = is, ie
                                     IF ( i_lo <= i .AND. i <= i_hi .AND. j_lo <= j .AND. j <= j_hi ) THEN
                                        IF ( pow_value /= 1 ) THEN
                                           buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) = &
                                                & buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) + &
                                                & (field_out(i-is+1+hi,j-js+1+hj,k)*weight1)**(pow_value)
                                        ELSE
                                           buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) = &
                                                & buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) + &
                                                & field_out(i-is+1+hi,j-js+1+hj,k)*weight1
                                        END IF
                                     END IF
                                  END DO
                               END DO
                            END DO
                            END ASSOCIATE
!$OMP END CRITICAL
                         END IF
                      END IF

!$OMP CRITICAL
                      ! The number of points of the region in this post, as the loops over them would count
                      output_fields(out_num)%num_elements(sample) = output_fields(out_num)%num_elements(sample) + &
                           & MAX(0, MIN(ie, i_hi) - MAX(is, i_lo) + 1) * MAX(0, MIN(je, j_hi) - MAX(js, j_lo) + 1) &
                           & * (l_end(3) - l_start(3) + 1)
!$OMP END CRITICAL
                      ! Accumulate time average
                   ELSE IF ( reduced_k_range ) THEN
                      ksr= l_start(3)
                      ker= l_end(3)
                      IF( numthreads > 1 .AND. phys_window ) then
                         IF ( pow_value /= 1 ) THEN
                            output_fields(out_num)%buffer(is-hi:ie-hi,js-hj:je-hj,:,sample) =&
                                 & output_fields(out_num)%buffer(is-hi:ie-hi,js-hj:je-hj,:,sample) + &
                                 & (field_out(f1:f2,f3:f4,ksr:ker)*weight1)**(pow_value)
                         ELSE
                            output_fields(out_num)%buffer(is-hi:ie-hi,js-hj:je-hj,:,sample) =&
                                 & output_fields(out_num)%buffer(is-hi:ie-hi,js-hj:je-hj,:,sample) + &
                                 & field_out(f1:f2,f3:f4,ksr:ker)*weight1
                         END IF
                      ELSE
! Device posts (one host thread) need no critical, in which nvfortran 26.9 compiles a target loop sequentially
                         IF ( dev_post ) THEN
                            ASSOCIATE (buf => output_fields(out_num)%buffer)
                            !$omp target teams loop collapse(3)
                            DO k = ksr, ker
                               DO j = js, je
                                  DO i = is, ie
                                     IF ( pow_value /= 1 ) THEN
                                        buf(i-hi,j-hj,k-ksr+1,sample) = buf(i-hi,j-hj,k-ksr+1,sample) + &
                                             & (field_out(i-is+1+hi,j-js+1+hj,k)*weight1)**(pow_value)
                                     ELSE
                                        buf(i-hi,j-hj,k-ksr+1,sample) = buf(i-hi,j-hj,k-ksr+1,sample) + &
                                             & field_out(i-is+1+hi,j-js+1+hj,k)*weight1
                                     END IF
                                  END DO
                               END DO
                            END DO
                            END ASSOCIATE
                         ELSE
!$OMP CRITICAL
                            ASSOCIATE (buf => output_fields(out_num)%buffer)
                            DO k = ksr, ker
                               DO j = js, je
                                  DO i = is, ie
                                     IF ( pow_value /= 1 ) THEN
                                        buf(i-hi,j-hj,k-ksr+1,sample) = buf(i-hi,j-hj,k-ksr+1,sample) + &
                                             & (field_out(i-is+1+hi,j-js+1+hj,k)*weight1)**(pow_value)
                                     ELSE
                                        buf(i-hi,j-hj,k-ksr+1,sample) = buf(i-hi,j-hj,k-ksr+1,sample) + &
                                             & field_out(i-is+1+hi,j-js+1+hj,k)*weight1
                                     END IF
                                  END DO
                               END DO
                            END DO
                            END ASSOCIATE
!$OMP END CRITICAL
                         END IF
                      END IF
                   ELSE
                      IF ( debug_diag_manager ) THEN
                         CALL update_bounds(out_num, is-hi, ie-hi, js-hj, je-hj, ks, ke)
                         CALL check_out_of_bounds(out_num, diag_field_id, err_msg=err_msg_local)
                         IF ( err_msg_local /= '' ) THEN
                            IF ( fms_error_handler('diag_manager_mod::send_data_3d', err_msg_local, err_msg) ) THEN
                               IF ( dev_post ) CALL device_release(field_out, oor_mask)
                               DEALLOCATE(field_out)
                               DEALLOCATE(oor_mask)
                               RETURN
                            END IF
                         END IF
                      END IF
                      IF( numthreads > 1 .AND. phys_window ) then
                         IF ( pow_value /= 1 ) THEN
                            output_fields(out_num)%buffer(is-hi:ie-hi,js-hj:je-hj,ks:ke,sample) =&
                                 & output_fields(out_num)%buffer(is-hi:ie-hi,js-hj:je-hj,ks:ke,sample) +&
                                 & (field_out(f1:f2,f3:f4,ks:ke)*weight1)**(pow_value)
                         ELSE
                            output_fields(out_num)%buffer(is-hi:ie-hi,js-hj:je-hj,ks:ke,sample) =&
                                 & output_fields(out_num)%buffer(is-hi:ie-hi,js-hj:je-hj,ks:ke,sample) +&
                                 & field_out(f1:f2,f3:f4,ks:ke)*weight1
                         END IF
                      ELSE
! Device posts (one host thread) need no critical, in which nvfortran 26.9 compiles a target loop sequentially
                         IF ( dev_post ) THEN
                            ASSOCIATE (buf => output_fields(out_num)%buffer)
                            !$omp target teams loop collapse(3)
                            DO k=ks, ke
                               DO j=js, je
                                  DO i=is, ie
                                     IF ( pow_value /= 1 ) THEN
                                        buf(i-hi,j-hj,k,sample) = buf(i-hi,j-hj,k,sample) +&
                                             & (field_out(i-is+1+hi,j-js+1+hj,k)*weight1)**(pow_value)
                                     ELSE
                                        buf(i-hi,j-hj,k,sample) = buf(i-hi,j-hj,k,sample) +&
                                             & field_out(i-is+1+hi,j-js+1+hj,k)*weight1
                                     END IF
                                  END DO
                               END DO
                            END DO
                            END ASSOCIATE
                         ELSE
!$OMP CRITICAL
                            ASSOCIATE (buf => output_fields(out_num)%buffer)
                            DO k=ks, ke
                               DO j=js, je
                                  DO i=is, ie
                                     IF ( pow_value /= 1 ) THEN
                                        buf(i-hi,j-hj,k,sample) = buf(i-hi,j-hj,k,sample) +&
                                             & (field_out(i-is+1+hi,j-js+1+hj,k)*weight1)**(pow_value)
                                     ELSE
                                        buf(i-hi,j-hj,k,sample) = buf(i-hi,j-hj,k,sample) +&
                                             & field_out(i-is+1+hi,j-js+1+hj,k)*weight1
                                     END IF
                                  END DO
                               END DO
                            END DO
                            END ASSOCIATE
!$OMP END CRITICAL
                         END IF
                      END IF
                   END IF
!$OMP CRITICAL
                   IF ( .NOT.phys_window ) output_fields(out_num)%count_0d(sample) =&
                        & output_fields(out_num)%count_0d(sample) + weight1
!$OMP END CRITICAL
                END IF
             END IF ! if mask present
          END IF  !if mask_variant
!$OMP CRITICAL
          IF ( .NOT.need_compute .AND. .NOT.reduced_k_range )&
               & output_fields(out_num)%num_elements(sample) =&
               & output_fields(out_num)%num_elements(sample) + (ie-is+1)*(je-js+1)*(ke-ks+1)
          IF ( reduced_k_range ) &
               & output_fields(out_num)%num_elements(sample) = output_fields(out_num)%num_elements(sample) +&
               & (ie-is+1)*(je-js+1)*(ker-ksr+1)
!$OMP END CRITICAL
             ! Add processing for Max and Min
       ELSE IF ( time_max ) THEN
          IF ( PRESENT(mask) ) THEN
             IF ( need_compute ) THEN
                ASSOCIATE (buf => output_fields(out_num)%buffer)
                !$omp target teams loop collapse(3) if(dev_post)
                DO k = ksr, ker
                   DO j = js, je
                      DO i = is, ie
                         IF ( i_lo <= i .AND. i <= i_hi .AND. j_lo <= j .AND. j <= j_hi ) THEN
                            IF ( mask(i-is+1+hi,j-js+1+hj,k) .AND. field_out(i-is+1+hi,j-js+1+hj,k)>&
                               & buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) ) THEN
                               buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) = field_out(i-is+1+hi,j-js+1+hj,k)
                            END IF
                         END IF
                      END DO
                   END DO
                END DO
                END ASSOCIATE
                ! Maximum time value with masking
             ELSE IF ( reduced_k_range ) THEN
                ksr = l_start(3)
                ker = l_end(3)
                ASSOCIATE (buf => output_fields(out_num)%buffer)
                !$omp target teams loop collapse(3) if(dev_post)
                DO k = ksr, ker
                   DO j = js, je
                      DO i = is, ie
                         IF ( mask(i-is+1+hi,j-js+1+hj,k) .AND. &
                              & field_out(i-is+1+hi,j-js+1+hj,k) > buf(i-hi,j-hj,k-ksr+1,sample) ) &
                              & buf(i-hi,j-hj,k-ksr+1,sample) = field_out(i-is+1+hi,j-js+1+hj,k)
                      END DO
                   END DO
                END DO
                END ASSOCIATE
             ELSE
                IF ( debug_diag_manager ) THEN
                   CALL update_bounds(out_num, is-hi, ie-hi, js-hj, je-hj, ks, ke)
                   CALL check_out_of_bounds(out_num, diag_field_id, err_msg=err_msg_local)
                   IF ( err_msg_local /= '' ) THEN
                      IF ( fms_error_handler('diag_manager_mod::send_data_3d', err_msg_local, err_msg) ) THEN
                         IF ( dev_post ) CALL device_release(field_out, oor_mask)
                         DEALLOCATE(field_out)
                         DEALLOCATE(oor_mask)
                         RETURN
                      END IF
                   END IF
                END IF
                ASSOCIATE (buf => output_fields(out_num)%buffer)
                !$omp target teams loop collapse(3) if(dev_post)
                DO k = ks, ke
                   DO j = js, je
                      DO i = is, ie
                         IF ( mask(i-is+1+hi,j-js+1+hj,k) .AND. field_out(i-is+1+hi,j-js+1+hj,k) >&
                            & buf(i-hi,j-hj,k,sample) ) &
                            & buf(i-hi,j-hj,k,sample) = field_out(i-is+1+hi,j-js+1+hj,k)
                      END DO
                   END DO
                END DO
                END ASSOCIATE
             END IF
          ELSE
             IF ( need_compute ) THEN
                ASSOCIATE (buf => output_fields(out_num)%buffer)
                !$omp target teams loop collapse(3) if(dev_post)
                DO k = ksr, ker
                   DO j = js, je
                      DO i = is, ie
                         IF ( i_lo <= i .AND. i <= i_hi .AND. j_lo <= j .AND. j <= j_hi ) THEN
                            IF ( field_out(i-is+1+hi,j-js+1+hj,k)>buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) ) THEN
                               buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) = field_out(i-is+1+hi,j-js+1+hj,k)
                            END IF
                         END IF
                      END DO
                   END DO
                END DO
                END ASSOCIATE
                ! Maximum time value
             ELSE IF ( reduced_k_range ) THEN
                ksr = l_start(3)
                ker = l_end(3)
                ASSOCIATE (buf => output_fields(out_num)%buffer)
                !$omp target teams loop collapse(3) if(dev_post)
                DO k = ksr, ker
                   DO j = js, je
                      DO i = is, ie
                         IF ( field_out(i-is+1+hi,j-js+1+hj,k) > buf(i-hi,j-hj,k-ksr+1,sample) ) &
                              & buf(i-hi,j-hj,k-ksr+1,sample) = field_out(i-is+1+hi,j-js+1+hj,k)
                      END DO
                   END DO
                END DO
                END ASSOCIATE
             ELSE
                IF ( debug_diag_manager ) THEN
                   CALL update_bounds(out_num, is-hi, ie-hi, js-hj, je-hj, ks, ke)
                   CALL check_out_of_bounds(out_num, diag_field_id, err_msg=err_msg_local)
                   IF ( err_msg_local /= '' ) THEN
                      IF ( fms_error_handler('diag_manager_mod::send_data_3d', err_msg_local, err_msg) ) THEN
                         IF ( dev_post ) CALL device_release(field_out, oor_mask)
                         DEALLOCATE(field_out)
                         DEALLOCATE(oor_mask)
                         RETURN
                      END IF
                   END IF
                END IF
                ASSOCIATE (buf => output_fields(out_num)%buffer)
                !$omp target teams loop collapse(3) if(dev_post)
                DO k = ks, ke
                   DO j = js, je
                      DO i = is, ie
                         IF ( field_out(i-is+1+hi,j-js+1+hj,k) >&
                            & buf(i-hi,j-hj,k,sample) ) &
                            & buf(i-hi,j-hj,k,sample) = field_out(i-is+1+hi,j-js+1+hj,k)
                      END DO
                   END DO
                END DO
                END ASSOCIATE
             END IF
          END IF
          output_fields(out_num)%count_0d(sample) = 1
       ELSE IF ( time_min ) THEN
          IF ( PRESENT(mask) ) THEN
             IF ( need_compute ) THEN
                ASSOCIATE (buf => output_fields(out_num)%buffer)
                !$omp target teams loop collapse(3) if(dev_post)
                DO k = ksr, ker
                   DO j = js, je
                      DO i = is, ie
                         IF ( i_lo <= i .AND. i <= i_hi .AND. j_lo <= j .AND. j <= j_hi ) THEN
                            IF ( mask(i-is+1+hi,j-js+1+hj,k) .AND. field_out(i-is+1+hi,j-js+1+hj,k) <&
                               & buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) ) THEN
                               buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) = field_out(i-is+1+hi,j-js+1+hj,k)
                            END IF
                         END IF
                      END DO
                   END DO
                END DO
                END ASSOCIATE
                ! Minimum time value with masking
             ELSE IF ( reduced_k_range ) THEN
                ksr= l_start(3)
                ker= l_end(3)
                ASSOCIATE (buf => output_fields(out_num)%buffer)
                !$omp target teams loop collapse(3) if(dev_post)
                DO k = ksr, ker
                   DO j = js, je
                      DO i = is, ie
                         IF ( mask(i-is+1+hi,j-js+1+hj,k) .AND. &
                              & field_out(i-is+1+hi,j-js+1+hj,k) < buf(i-hi,j-hj,k-ksr+1,sample) ) &
                              & buf(i-hi,j-hj,k-ksr+1,sample) = field_out(i-is+1+hi,j-js+1+hj,k)
                      END DO
                   END DO
                END DO
                END ASSOCIATE
             ELSE
                IF ( debug_diag_manager ) THEN
                   CALL update_bounds(out_num, is-hi, ie-hi, js-hj, je-hj, ks, ke)
                   CALL check_out_of_bounds(out_num, diag_field_id, err_msg=err_msg_local)
                   IF ( err_msg_local /= '' ) THEN
                      IF ( fms_error_handler('diag_manager_mod::send_data_3d', err_msg_local, err_msg) ) THEN
                         IF ( dev_post ) CALL device_release(field_out, oor_mask)
                         DEALLOCATE(field_out)
                         DEALLOCATE(oor_mask)
                         RETURN
                      END IF
                   END IF
                END IF
                ASSOCIATE (buf => output_fields(out_num)%buffer)
                !$omp target teams loop collapse(3) if(dev_post)
                DO k = ks, ke
                   DO j = js, je
                      DO i = is, ie
                         IF ( mask(i-is+1+hi,j-js+1+hj,k) .AND. field_out(i-is+1+hi,j-js+1+hj,k) <&
                            & buf(i-hi,j-hj,k,sample) ) &
                            & buf(i-hi,j-hj,k,sample) = field_out(i-is+1+hi,j-js+1+hj,k)
                      END DO
                   END DO
                END DO
                END ASSOCIATE
             END IF
          ELSE
             IF ( need_compute ) THEN
                ASSOCIATE (buf => output_fields(out_num)%buffer)
                !$omp target teams loop collapse(3) if(dev_post)
                DO k = ksr, ker
                   DO j = js, je
                      DO i = is, ie
                         IF ( i_lo <= i .AND. i <= i_hi .AND. j_lo <= j .AND. j <= j_hi ) THEN
                            IF ( field_out(i-is+1+hi,j-js+1+hj,k) <&
                               & buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) ) THEN
                               buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) = field_out(i-is+1+hi,j-js+1+hj,k)
                            END IF
                         END IF
                      END DO
                   END DO
                END DO
                END ASSOCIATE
                ! Minimum time value
             ELSE IF ( reduced_k_range ) THEN
                ksr= l_start(3)
                ker= l_end(3)
                ASSOCIATE (buf => output_fields(out_num)%buffer)
                !$omp target teams loop collapse(3) if(dev_post)
                DO k = ksr, ker
                   DO j = js, je
                      DO i = is, ie
                         IF ( field_out(i-is+1+hi,j-js+1+hj,k) < buf(i-hi,j-hj,k-ksr+1,sample) ) &
                              & buf(i-hi,j-hj,k-ksr+1,sample) = field_out(i-is+1+hi,j-js+1+hj,k)
                      END DO
                   END DO
                END DO
                END ASSOCIATE
             ELSE
                IF ( debug_diag_manager ) THEN
                   CALL update_bounds(out_num, is-hi, ie-hi, js-hj, je-hj, ks, ke)
                   CALL check_out_of_bounds(out_num, diag_field_id, err_msg=err_msg_local)
                   IF ( err_msg_local /= '' ) THEN
                      IF ( fms_error_handler('diag_manager_mod::send_data_3d', err_msg_local, err_msg) ) THEN
                         IF ( dev_post ) CALL device_release(field_out, oor_mask)
                         DEALLOCATE(field_out)
                         DEALLOCATE(oor_mask)
                         RETURN
                      END IF
                   END IF
                END IF
                ASSOCIATE (buf => output_fields(out_num)%buffer)
                !$omp target teams loop collapse(3) if(dev_post)
                DO k = ks, ke
                   DO j = js, je
                      DO i = is, ie
                         IF ( field_out(i-is+1+hi,j-js+1+hj,k) <&
                            & buf(i-hi,j-hj,k,sample) ) &
                            & buf(i-hi,j-hj,k,sample) = field_out(i-is+1+hi,j-js+1+hj,k)
                      END DO
                   END DO
                END DO
                END ASSOCIATE
             END IF
          END IF
          output_fields(out_num)%count_0d(sample) = 1
       ELSE IF ( time_sum ) THEN
          IF ( PRESENT(mask) ) THEN
             IF ( need_compute ) THEN
                ASSOCIATE (buf => output_fields(out_num)%buffer)
                !$omp target teams loop collapse(3) if(dev_post)
                DO k = ksr, ker
                   DO j = js, je
                      DO i = is, ie
                         IF ( i_lo <= i .AND. i <= i_hi .AND. j_lo <= j .AND. j <= j_hi ) THEN
                            IF ( mask(i-is+1+hi,j-js+1+hj,k) ) THEN
                               buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) = &
                                    buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) + &
                                    field_out(i-is+1+hi,j-js+1+hj,k)
                            END IF
                         END IF
                      END DO
                   END DO
                END DO
                END ASSOCIATE
                ! Minimum time value with masking
             ELSE IF ( reduced_k_range ) THEN
                ksr= l_start(3)
                ker= l_end(3)
                ASSOCIATE (buf => output_fields(out_num)%buffer)
                !$omp target teams loop collapse(3) if(dev_post)
                DO k = ksr, ker
                   DO j = js, je
                      DO i = is, ie
                         buf(i-hi,j-hj,k-ksr+1,sample) = &
                              & buf(i-hi,j-hj,k-ksr+1,sample) + field_out(i-is+1+hi,j-js+1+hj,k)
                      END DO
                   END DO
                END DO
                END ASSOCIATE
             ELSE
                IF ( debug_diag_manager ) THEN
                   CALL update_bounds(out_num, is-hi, ie-hi, js-hj, je-hj, ks, ke)
                   CALL check_out_of_bounds(out_num, diag_field_id, err_msg=err_msg_local)
                   IF ( err_msg_local /= '' ) THEN
                      IF ( fms_error_handler('diag_manager_mod::send_data_3d', err_msg_local, err_msg) ) THEN
                         IF ( dev_post ) CALL device_release(field_out, oor_mask)
                         DEALLOCATE(field_out)
                         DEALLOCATE(oor_mask)
                         RETURN
                      END IF
                   END IF
                END IF
                ASSOCIATE (buf => output_fields(out_num)%buffer)
                !$omp target teams loop collapse(3) if(dev_post)
                DO k=ks, ke
                   DO j=js, je
                      DO i=is, ie
                         IF ( mask(i-is+1+hi,j-js+1+hj,k) ) &
                              & buf(i-hi,j-hj,k,sample) = buf(i-hi,j-hj,k,sample) + field_out(i-is+1+hi,j-js+1+hj,k)
                      END DO
                   END DO
                END DO
                END ASSOCIATE
             END IF
          ELSE
             IF ( need_compute ) THEN
                ASSOCIATE (buf => output_fields(out_num)%buffer)
                !$omp target teams loop collapse(3) if(dev_post)
                DO k = ksr, ker
                   DO j = js, je
                      DO i = is, ie
                         IF ( i_lo <= i .AND. i <= i_hi .AND. j_lo <= j .AND. j <= j_hi ) THEN
                            buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) = &
                               &    buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) + &
                               &    field_out(i-is+1+hi,j-js+1+hj,k)
                         END IF
                      END DO
                   END DO
                END DO
                END ASSOCIATE
             ELSE IF ( reduced_k_range ) THEN
                ksr= l_start(3)
                ker= l_end(3)
                ASSOCIATE (buf => output_fields(out_num)%buffer)
                !$omp target teams loop collapse(3) if(dev_post)
                DO k = ksr, ker
                   DO j = js, je
                      DO i = is, ie
                         buf(i-hi,j-hj,k-ksr+1,sample) = &
                              & buf(i-hi,j-hj,k-ksr+1,sample) + field_out(i-is+1+hi,j-js+1+hj,k)
                      END DO
                   END DO
                END DO
                END ASSOCIATE
             ELSE
                IF ( debug_diag_manager ) THEN
                   CALL update_bounds(out_num, is-hi, ie-hi, js-hj, je-hj, ks, ke)
                   CALL check_out_of_bounds(out_num, diag_field_id, err_msg=err_msg_local)
                   IF ( err_msg_local /= '' ) THEN
                      IF ( fms_error_handler('diag_manager_mod::send_data_3d', err_msg_local, err_msg) ) THEN
                         IF ( dev_post ) CALL device_release(field_out, oor_mask)
                         DEALLOCATE(field_out)
                         DEALLOCATE(oor_mask)
                         RETURN
                      END IF
                   END IF
                END IF
                ASSOCIATE (buf => output_fields(out_num)%buffer)
                !$omp target teams loop collapse(3) if(dev_post)
                DO k=ks, ke
                   DO j=js, je
                      DO i=is, ie
                         buf(i-hi,j-hj,k,sample) = buf(i-hi,j-hj,k,sample) + field_out(i-is+1+hi,j-js+1+hj,k)
                      END DO
                   END DO
                END DO
                END ASSOCIATE
             END IF
          END IF
          output_fields(out_num)%count_0d(sample) = 1
       ELSE  ! ( not average, not min, not max, not sum )
          output_fields(out_num)%count_0d(sample) = 1
          IF ( need_compute ) THEN
             ksr = l_start(3)
             ker = l_end(3)
             ASSOCIATE (buf => output_fields(out_num)%buffer)
             !$omp target teams loop collapse(3) if(dev_post)
             DO k = ksr, ker
                DO j = js, je
                   DO i = is, ie
                      IF ( i_lo <= i .AND. i <= i_hi .AND. j_lo <= j .AND. j <= j_hi ) THEN
                         buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) = field_out(i-is+1+hi,j-js+1+hj,k)
                      END IF
                   END DO
                END DO
             END DO
             END ASSOCIATE
             ! instantaneous output
          ELSE IF ( reduced_k_range ) THEN
             ksr = l_start(3)
             ker = l_end(3)
             ASSOCIATE (buf => output_fields(out_num)%buffer)
             !$omp target teams loop collapse(3) if(dev_post)
             DO k = ksr, ker
                DO j = js, je
                   DO i = is, ie
                      buf(i-hi,j-hj,k-ksr+1,sample) = field_out(i-is+1+hi,j-js+1+hj,k)
                   END DO
                END DO
             END DO
             END ASSOCIATE
          ELSE
             IF ( debug_diag_manager ) THEN
                CALL update_bounds(out_num, is-hi, ie-hi, js-hj, je-hj, ks, ke)
                CALL check_out_of_bounds(out_num, diag_field_id, err_msg=err_msg_local)
                IF ( err_msg_local /= '' ) THEN
                   IF ( fms_error_handler('diag_manager_mod::send_data_3d', err_msg_local, err_msg) ) THEN
                      IF ( dev_post ) CALL device_release(field_out, oor_mask)
                      DEALLOCATE(field_out)
                      DEALLOCATE(oor_mask)
                      RETURN
                   END IF
                END IF
             END IF
             ASSOCIATE (buf => output_fields(out_num)%buffer)
             !$omp target teams loop collapse(3) if(dev_post)
             DO k=ks, ke
                DO j=js, je
                   DO i=is, ie
                      buf(i-hi,j-hj,k,sample) = field_out(i-is+1+hi,j-js+1+hj,k)
                   END DO
                END DO
             END DO
             END ASSOCIATE
          END IF

          IF ( PRESENT(mask) .AND. missvalue_present ) THEN
             IF ( need_compute ) THEN
                ASSOCIATE (buf => output_fields(out_num)%buffer)
                !$omp target teams loop collapse(3) if(dev_post)
                DO k = ksr, ker
                   DO j = js, je
                      DO i = is, ie
                         IF ( i_lo <= i .AND. i <= i_hi .AND. j_lo <= j .AND. j <= j_hi ) THEN
                            IF ( .NOT.mask(i-is+1+hi,j-js+1+hj,k) )&
                                 & buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) = missvalue
                         END IF
                      END DO
                   END DO
                END DO
                END ASSOCIATE
             ELSE IF ( reduced_k_range ) THEN
                ksr= l_start(3)
                ker= l_end(3)
                ASSOCIATE (buf => output_fields(out_num)%buffer)
                !$omp target teams loop collapse(3) if(dev_post)
                DO k = ksr, ker
                   DO j = js, je
                      DO i = is, ie
                         IF ( .NOT.mask(i-is+1+hi,j-js+1+hj,k) ) &
                              & buf(i-hi,j-hj,k-ksr+1,sample)= missvalue
                      END DO
                   END DO
                END DO
                END ASSOCIATE
             ELSE
                ASSOCIATE (buf => output_fields(out_num)%buffer)
                !$omp target teams loop collapse(3) if(dev_post)
                DO k=ks, ke
                   DO j=js, je
                      DO i=is, ie
                         IF ( .NOT.mask(i-is+1+hi,j-js+1+hj,k) )&
                              & buf(i-hi,j-hj,k,sample)= missvalue
                      END DO
                   END DO
                END DO
                END ASSOCIATE
             END IF
          END IF
       END IF !average

       IF ( output_fields(out_num)%static .AND. .NOT.need_compute .AND. debug_diag_manager ) THEN
          CALL check_bounds_are_exact_static(out_num, diag_field_id, err_msg=err_msg_local)
          IF ( err_msg_local /= '' ) THEN
             IF ( fms_error_handler('diag_manager_mod::send_data_3d', err_msg_local, err_msg)) THEN
                IF ( dev_post ) CALL device_release(field_out, oor_mask)
                DEALLOCATE(field_out)
                DEALLOCATE(oor_mask)
                RETURN
             END IF
          END IF
       END IF

      END IF !! END OF IS_USE_REFACTORED SEND

       ! If rmask and missing value present, then insert missing value
       IF ( PRESENT(rmask) .AND. missvalue_present ) THEN
          IF ( need_compute ) THEN
             SELECT TYPE (rmask)
             TYPE IS (real(kind=r4_kind))
                ASSOCIATE (buf => output_fields(out_num)%buffer)
                !$omp target teams loop collapse(3) if(dev_post)
                DO k = ksr, ker
                   DO j = js, je
                      DO i = is, ie
                         IF ( i_lo <= i .AND. i <= i_hi .AND. j_lo <= j .AND. j <= j_hi ) THEN
                            IF ( rmask_ptr_r4(i-is+1+hi,j-js+1+hj,k) < 0.5_r4_kind ) &
                                 & buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) = missvalue
                         END IF
                      END DO
                   END DO
                END DO
                END ASSOCIATE
             TYPE IS (real(kind=r8_kind))
                ASSOCIATE (buf => output_fields(out_num)%buffer)
                !$omp target teams loop collapse(3) if(dev_post)
                DO k = ksr, ker
                   DO j = js, je
                      DO i = is, ie
                         IF ( i_lo <= i .AND. i <= i_hi .AND. j_lo <= j .AND. j <= j_hi ) THEN
                            IF ( rmask_ptr_r8(i-is+1+hi,j-js+1+hj,k) < 0.5_r8_kind ) &
                                 & buf(i-i_lo+1,j-j_lo+1,k-ksr+1,sample) = missvalue
                         END IF
                      END DO
                   END DO
                END DO
                END ASSOCIATE
             CLASS DEFAULT
                CALL error_mesg ('diag_manager_mod::send_data_3d',&
                     & 'The rmask is not one of the supported types of real(kind=4) or real(kind=8)', FATAL)
             END SELECT
          ELSE IF ( reduced_k_range ) THEN
             ksr= l_start(3)
             ker= l_end(3)
             SELECT TYPE (rmask)
             TYPE IS (real(kind=r4_kind))
                ASSOCIATE (buf => output_fields(out_num)%buffer)
                !$omp target teams loop collapse(3) if(dev_post)
                DO k = ksr, ker
                   DO j = js, je
                      DO i = is, ie
                         IF ( rmask_ptr_r4(i-is+1+hi,j-js+1+hj,k) < 0.5_r4_kind ) &
                              & buf(i-hi,j-hj,k-ksr+1,sample)= missvalue
                      END DO
                   END DO
                END DO
                END ASSOCIATE
             TYPE IS (real(kind=r8_kind))
                ASSOCIATE (buf => output_fields(out_num)%buffer)
                !$omp target teams loop collapse(3) if(dev_post)
                DO k = ksr, ker
                   DO j = js, je
                      DO i = is, ie
                         IF ( rmask_ptr_r8(i-is+1+hi,j-js+1+hj,k) < 0.5_r8_kind ) &
                              & buf(i-hi,j-hj,k-ksr+1,sample)= missvalue
                      END DO
                   END DO
                END DO
                END ASSOCIATE
             CLASS DEFAULT
                CALL error_mesg ('diag_manager_mod::send_data_3d',&
                     & 'The rmask is not one of the supported types of real(kind=4) or real(kind=8)', FATAL)
             END SELECT
          ELSE
             ASSOCIATE (buf => output_fields(out_num)%buffer)
             SELECT TYPE (rmask)
             TYPE IS (real(kind=r4_kind))
                !$omp target teams loop collapse(3) if(dev_post)
                DO k=ks, ke
                   DO j=js, je
                      DO i=is, ie
                         IF ( rmask_ptr_r4(i-is+1+hi,j-js+1+hj,k) < 0.5_r4_kind ) &
                              & buf(i-hi,j-hj,k,sample)= missvalue
                      END DO
                   END DO
                END DO
             TYPE IS (real(kind=r8_kind))
                !$omp target teams loop collapse(3) if(dev_post)
                DO k=ks, ke
                   DO j=js, je
                      DO i=is, ie
                         IF ( rmask_ptr_r8(i-is+1+hi,j-js+1+hj,k) < 0.5_r8_kind ) &
                              & buf(i-hi,j-hj,k,sample)= missvalue
                      END DO
                   END DO
                END DO
             CLASS DEFAULT
                CALL error_mesg ('diag_manager_mod::send_data_3d',&
                     & 'The rmask is not one of the supported types of real(kind=4) or real(kind=8)', FATAL)
             END SELECT
             END ASSOCIATE
          END IF
       END IF

    END DO num_out_fields

    IF ( dev_post ) CALL device_release(field_out, oor_mask)
    DEALLOCATE(field_out)
    DEALLOCATE(oor_mask)
  endIF modern_if
  END FUNCTION diag_send_data

  !> @brief Why an output field cannot be updated from a send_data post from the OpenMP device, or '' if it can.
  !! Posts from the device cover time averages (also rms, pow and diurnal), sums, maxima and minima and
  !! instantaneous values over the full field, a region or a reduced k range, with an rmask or a logical mask (with
  !! or without a missing value, also one that changes with time) and with a valid range, from one thread.
  FUNCTION device_post_unsupported(numthreads, active_omp_level) RESULT(reason)
    INTEGER, INTENT(in) :: numthreads       !< Number of OpenMP threads of the caller
    INTEGER, INTENT(in) :: active_omp_level !< OpenMP nesting level of the caller
    CHARACTER(len=128) :: reason            !< Why the field cannot be updated, or ''

    reason = ''
    IF ( use_refactored_send ) reason = 'use_refactored_send is not supported'
    IF ( debug_diag_manager ) reason = 'debug_diag_manager is not supported'
    IF ( numthreads /= 1 .OR. active_omp_level > 1 ) reason = 'posts from OpenMP threads are not supported'
  END FUNCTION device_post_unsupported

  !> Create an OpenMP device copy of a temporary of send_data, without copying its values. It wraps the
  !! directive only because nvfortran struggles with inline ones in routines with CLASS(*) data.
  SUBROUTINE device_alloc_real_3d(a)
    REAL, DIMENSION(:,:,:) :: a !< The temporary
    !$omp target enter data map(alloc: a)
  END SUBROUTINE device_alloc_real_3d

  !> Release the OpenMP device copies of the data and out-of-range mask temporaries of diag_send_data. It wraps
  !! the directive only because nvfortran struggles with inline ones in routines with CLASS(*) data.
  SUBROUTINE device_release(field_out, oor_mask)
    REAL, DIMENSION(:,:,:) :: field_out !< The copy of the field
    LOGICAL, DIMENSION(:,:,:) :: oor_mask !< The out-of-range mask
    !$omp target exit data map(release: field_out, oor_mask)
  END SUBROUTINE device_release

  !> Delete the OpenMP device copy of a temporary of send_data. It wraps the directive
  !! only because nvfortran struggles with inline ones in routines with CLASS(*) data.
  SUBROUTINE device_delete_real_3d(a)
    REAL, DIMENSION(:,:,:) :: a !< The temporary
    !$omp target exit data map(delete: a)
  END SUBROUTINE device_delete_real_3d

  !> Create an OpenMP device copy of a temporary of send_data, without copying its values. It wraps the
  !! directive only because nvfortran struggles with inline ones in routines with CLASS(*) data.
  SUBROUTINE device_alloc_r4_3d(a)
    REAL(kind=r4_kind), DIMENSION(:,:,:) :: a !< The temporary
    !$omp target enter data map(alloc: a)
  END SUBROUTINE device_alloc_r4_3d

  !> Delete the OpenMP device copy of a temporary of send_data. It wraps the directive
  !! only because nvfortran struggles with inline ones in routines with CLASS(*) data.
  SUBROUTINE device_delete_r4_3d(a)
    REAL(kind=r4_kind), DIMENSION(:,:,:) :: a !< The temporary
    !$omp target exit data map(delete: a)
  END SUBROUTINE device_delete_r4_3d

  !> Create an OpenMP device copy of a temporary of send_data, without copying its values. It wraps the
  !! directive only because nvfortran struggles with inline ones in routines with CLASS(*) data.
  SUBROUTINE device_alloc_r8_3d(a)
    REAL(kind=r8_kind), DIMENSION(:,:,:) :: a !< The temporary
    !$omp target enter data map(alloc: a)
  END SUBROUTINE device_alloc_r8_3d

  !> Delete the OpenMP device copy of a temporary of send_data. It wraps the directive
  !! only because nvfortran struggles with inline ones in routines with CLASS(*) data.
  SUBROUTINE device_delete_r8_3d(a)
    REAL(kind=r8_kind), DIMENSION(:,:,:) :: a !< The temporary
    !$omp target exit data map(delete: a)
  END SUBROUTINE device_delete_r8_3d

  !> Create an OpenMP device copy of a temporary of send_data, without copying its values. It wraps the
  !! directive only because nvfortran struggles with inline ones in routines with CLASS(*) data.
  SUBROUTINE device_alloc_logical_3d(a)
    LOGICAL, DIMENSION(:,:,:) :: a !< The temporary
    !$omp target enter data map(alloc: a)
  END SUBROUTINE device_alloc_logical_3d

  !> Delete the OpenMP device copy of a temporary of send_data. It wraps the directive
  !! only because nvfortran struggles with inline ones in routines with CLASS(*) data.
  SUBROUTINE device_delete_logical_3d(a)
    LOGICAL, DIMENSION(:,:,:) :: a !< The temporary
    !$omp target exit data map(delete: a)
  END SUBROUTINE device_delete_logical_3d


  !> Copy an argument of send_data to the OpenMP device unless it is there. It wraps the directive only because
  !! nvfortran struggles with inline ones in routines with CLASS(*) data.
  SUBROUTINE device_map_r4_2d(a)
    REAL(kind=r4_kind), DIMENSION(:,:) :: a !< The argument
    !$omp target enter data map(to: a)
  END SUBROUTINE device_map_r4_2d

  !> Drop the device copy of an argument of send_data if device_map made it. It wraps the directive only because
  !! nvfortran struggles with inline ones in routines with CLASS(*) data.
  SUBROUTINE device_unmap_r4_2d(a)
    REAL(kind=r4_kind), DIMENSION(:,:) :: a !< The argument
    !$omp target exit data map(release: a)
  END SUBROUTINE device_unmap_r4_2d

  !> Copy an argument of send_data to the OpenMP device unless it is there. It wraps the directive only because
  !! nvfortran struggles with inline ones in routines with CLASS(*) data.
  SUBROUTINE device_map_r4_3d(a)
    REAL(kind=r4_kind), DIMENSION(:,:,:) :: a !< The argument
    !$omp target enter data map(to: a)
  END SUBROUTINE device_map_r4_3d

  !> Drop the device copy of an argument of send_data if device_map made it. It wraps the directive only because
  !! nvfortran struggles with inline ones in routines with CLASS(*) data.
  SUBROUTINE device_unmap_r4_3d(a)
    REAL(kind=r4_kind), DIMENSION(:,:,:) :: a !< The argument
    !$omp target exit data map(release: a)
  END SUBROUTINE device_unmap_r4_3d

  !> Copy an argument of send_data to the OpenMP device unless it is there. It wraps the directive only because
  !! nvfortran struggles with inline ones in routines with CLASS(*) data.
  SUBROUTINE device_map_r8_2d(a)
    REAL(kind=r8_kind), DIMENSION(:,:) :: a !< The argument
    !$omp target enter data map(to: a)
  END SUBROUTINE device_map_r8_2d

  !> Drop the device copy of an argument of send_data if device_map made it. It wraps the directive only because
  !! nvfortran struggles with inline ones in routines with CLASS(*) data.
  SUBROUTINE device_unmap_r8_2d(a)
    REAL(kind=r8_kind), DIMENSION(:,:) :: a !< The argument
    !$omp target exit data map(release: a)
  END SUBROUTINE device_unmap_r8_2d

  !> Copy an argument of send_data to the OpenMP device unless it is there. It wraps the directive only because
  !! nvfortran struggles with inline ones in routines with CLASS(*) data.
  SUBROUTINE device_map_r8_3d(a)
    REAL(kind=r8_kind), DIMENSION(:,:,:) :: a !< The argument
    !$omp target enter data map(to: a)
  END SUBROUTINE device_map_r8_3d

  !> Drop the device copy of an argument of send_data if device_map made it. It wraps the directive only because
  !! nvfortran struggles with inline ones in routines with CLASS(*) data.
  SUBROUTINE device_unmap_r8_3d(a)
    REAL(kind=r8_kind), DIMENSION(:,:,:) :: a !< The argument
    !$omp target exit data map(release: a)
  END SUBROUTINE device_unmap_r8_3d

  !> Copy an argument of send_data to the OpenMP device unless it is there. It wraps the directive only because
  !! nvfortran struggles with inline ones in routines with CLASS(*) data.
  SUBROUTINE device_map_logical_2d(a)
    LOGICAL, DIMENSION(:,:) :: a !< The argument
    !$omp target enter data map(to: a)
  END SUBROUTINE device_map_logical_2d

  !> Drop the device copy of an argument of send_data if device_map made it. It wraps the directive only because
  !! nvfortran struggles with inline ones in routines with CLASS(*) data.
  SUBROUTINE device_unmap_logical_2d(a)
    LOGICAL, DIMENSION(:,:) :: a !< The argument
    !$omp target exit data map(release: a)
  END SUBROUTINE device_unmap_logical_2d

  !> Copy an argument of send_data to the OpenMP device unless it is there. It wraps the directive only because
  !! nvfortran struggles with inline ones in routines with CLASS(*) data.
  SUBROUTINE device_map_logical_3d(a)
    LOGICAL, DIMENSION(:,:,:) :: a !< The argument
    !$omp target enter data map(to: a)
  END SUBROUTINE device_map_logical_3d

  !> Drop the device copy of an argument of send_data if device_map made it. It wraps the directive only because
  !! nvfortran struggles with inline ones in routines with CLASS(*) data.
  SUBROUTINE device_unmap_logical_3d(a)
    LOGICAL, DIMENSION(:,:,:) :: a !< The argument
    !$omp target exit data map(release: a)
  END SUBROUTINE device_unmap_logical_3d

  !> Create an OpenMP device copy of a temporary of send_data, without copying its values. It wraps the
  !! directive only because nvfortran struggles with inline ones in routines with CLASS(*) data.
  SUBROUTINE device_alloc_r4_4d(a)
    REAL(kind=r4_kind), DIMENSION(:,:,:,:) :: a !< The temporary
    !$omp target enter data map(alloc: a)
  END SUBROUTINE device_alloc_r4_4d

  !> Delete the OpenMP device copy of a temporary of send_data. It wraps the directive
  !! only because nvfortran struggles with inline ones in routines with CLASS(*) data.
  SUBROUTINE device_delete_r4_4d(a)
    REAL(kind=r4_kind), DIMENSION(:,:,:,:) :: a !< The temporary
    !$omp target exit data map(delete: a)
  END SUBROUTINE device_delete_r4_4d

  !> Create an OpenMP device copy of a temporary of send_data, without copying its values. It wraps the
  !! directive only because nvfortran struggles with inline ones in routines with CLASS(*) data.
  SUBROUTINE device_alloc_r8_4d(a)
    REAL(kind=r8_kind), DIMENSION(:,:,:,:) :: a !< The temporary
    !$omp target enter data map(alloc: a)
  END SUBROUTINE device_alloc_r8_4d

  !> Delete the OpenMP device copy of a temporary of send_data. It wraps the directive
  !! only because nvfortran struggles with inline ones in routines with CLASS(*) data.
  SUBROUTINE device_delete_r8_4d(a)
    REAL(kind=r8_kind), DIMENSION(:,:,:,:) :: a !< The temporary
    !$omp target exit data map(delete: a)
  END SUBROUTINE device_delete_r8_4d

  !> Create an OpenMP device copy of a temporary of send_data, without copying its values. It wraps the
  !! directive only because nvfortran struggles with inline ones in routines with CLASS(*) data.
  SUBROUTINE device_alloc_logical_4d(a)
    LOGICAL, DIMENSION(:,:,:,:) :: a !< The temporary
    !$omp target enter data map(alloc: a)
  END SUBROUTINE device_alloc_logical_4d

  !> Delete the OpenMP device copy of a temporary of send_data. It wraps the directive
  !! only because nvfortran struggles with inline ones in routines with CLASS(*) data.
  SUBROUTINE device_delete_logical_4d(a)
    LOGICAL, DIMENSION(:,:,:,:) :: a !< The temporary
    !$omp target exit data map(delete: a)
  END SUBROUTINE device_delete_logical_4d

  !> Delete the OpenMP device copy of a real(kind=r4_kind) or real(kind=r8_kind) temporary of send_data.
  SUBROUTINE device_delete_class_4d(a)
    CLASS(*), DIMENSION(:,:,:,:) :: a !< The temporary
    SELECT TYPE (a)
    TYPE IS (real(kind=r4_kind))
       CALL device_delete_r4_4d(a)
    TYPE IS (real(kind=r8_kind))
       CALL device_delete_r8_4d(a)
    END SELECT
  END SUBROUTINE device_delete_class_4d

  !> @brief Updates the output buffer for a field based on the data for current time step
  !! @return true if send is successful
  LOGICAL FUNCTION send_data_4d(diag_field_id, field, time, is_in, js_in, ks_in, &
    & mask, rmask, ie_in, je_in, ke_in, weight, err_msg)
    INTEGER,          INTENT(in)            :: diag_field_id  !< The field id returned from the register call
    CLASS(*),         INTENT(in)            :: field(:,:,:,:) !< The field data for the current time step
    CLASS(*),         INTENT(in),  OPTIONAL :: weight         !< The weight to multiply the data by when averaging
    TYPE (time_type), INTENT(in),  OPTIONAL :: time           !< The current model time
    INTEGER,          INTENT(in),  OPTIONAL :: is_in          !< Starting i index of the data
    INTEGER,          INTENT(in),  OPTIONAL :: js_in          !< Starting j index of the data
    INTEGER,          INTENT(in),  OPTIONAL :: ks_in          !< Starting k index of the data
    INTEGER,          INTENT(in),  OPTIONAL :: ie_in          !< Ending i index of the data
    INTEGER,          INTENT(in),  OPTIONAL :: je_in          !< Ending j index of the data
    INTEGER,          INTENT(in),  OPTIONAL :: ke_in          !< Ending k index of the data
    LOGICAL,          INTENT(in),  OPTIONAL :: mask(:,:,:,:)  !< Logical mask indicating the points to not average
    CLASS(*),         INTENT(in),  OPTIONAL :: rmask(:,:,:,:) !< Real mask indicating the points to not averafe
    CHARACTER(len=*), INTENT(out), OPTIONAL :: err_msg        !< If some errors occurs, send_data will return the
                                                              !! error message instead of crashing

    class(*), allocatable :: rmask_local(:,:,:,:) !< Real version of the mask variable
    logical,  allocatable :: mask_local(:,:,:,:)  !< Local version of the mask variable

    ! If diag_field_id is < 0 it means that this field is not registered, simply return
    IF ( diag_field_id <= 0 ) THEN
      send_data_4d = .FALSE.
      RETURN
    ENDIF

    if (.not. use_modern_diag) &
      call mpp_error(FATAL, "Send_data_4d is only supported when diag_manager_nml::use_modern_diag=.true.")

    !< The error checking is done in accept_data
    if (present(mask)) mask_local = mask
    if (present(rmask)) then
      !< The copy is typed because nvfortran does not copy a polymorphic array correctly with an assignment
      select type (rmask)
      type is (real(kind=r8_kind))
        allocate(real(kind=r8_kind) :: rmask_local(size(rmask,1), size(rmask,2), size(rmask,3), size(rmask,4)))
        select type (rmask_copy => rmask_local)
        type is (real(kind=r8_kind))
          rmask_copy = rmask
        end select
      type is (real(kind=r4_kind))
        allocate(real(kind=r4_kind) :: rmask_local(size(rmask,1), size(rmask,2), size(rmask,3), size(rmask,4)))
        select type (rmask_copy => rmask_local)
        type is (real(kind=r4_kind))
          rmask_copy = rmask
        end select
      class default
        rmask_local = rmask
      end select
    endif

    call fms_diag_object%fms_diag_accept_data(diag_field_id, field, mask_local, rmask_local, &
                                                          time, is_in, js_in, ks_in, ie_in, je_in, ke_in, weight, &
                                                          err_msg)
    send_data_4d = .true.

    if (present(err_msg)) then
      if (err_msg .ne. "") then
        call mpp_error(NOTE, trim(err_msg))
        send_data_4d = .false.
        return
      endif
    endif

    if (allocated(rmask_local)) deallocate(rmask_local)
    if (allocated(mask_local))  deallocate(mask_local)
  end function send_data_4d

  !> @return true if send is successful
  LOGICAL FUNCTION send_tile_averaged_data1d ( id, field, area, time, mask )
    INTEGER, INTENT(in) :: id  !< id od the diagnostic field
    REAL, INTENT(in) :: field(:,:) !< field to average and send
    REAL, INTENT(in) :: area (:,:) !< area of tiles (== averaging weights), arbitrary units
    TYPE(time_type), INTENT(in)  :: time !< current time
    LOGICAL, INTENT(in),OPTIONAL :: mask (:,:) !< land mask

    REAL, DIMENSION(SIZE(field,1)) :: out(SIZE(field,1))

    ! If id is < 0 it means that this field is not registered, simply return
    IF ( id <= 0 ) THEN
       send_tile_averaged_data1d = .FALSE.
       RETURN
    END IF

    CALL average_tiles1d (id, field, area, mask, out)
    send_tile_averaged_data1d = send_data(id, out, time=time, mask=ANY(mask,DIM=2))
  END FUNCTION send_tile_averaged_data1d

  !> @brief Calculates average for a field with the given area and land mask
  SUBROUTINE average_tiles1d(diag_field_id, x, area, mask, out)
    INTEGER, INTENT(in) :: diag_field_id
    REAL, DIMENSION(:,:), INTENT(in) :: x !< (ug_index, tile) field to average
    REAL, DIMENSION(:,:), INTENT(in) :: area !< (ug_index, tile) fractional area
    LOGICAL, DIMENSION(:,:), INTENT(in) :: mask !< (ug_index, tile) land mask
    REAL, DIMENSION(:), INTENT(out) :: out !< (ug_index) result of averaging

    INTEGER  :: it !< iterator over tile number
    REAL, DIMENSION(SIZE(x,1)) :: s !< area accumulator
    REAL :: local_missing_value

    ! # FATAL if diag_field_id is less than 0, indicates field was not in diag_table.
    ! The calling functions should not have passed in an invalid diag_field_id
    IF ( diag_field_id <= 0 ) THEN
       ! <ERROR STATUS="FATAL">
       !   diag_field_id less than 0.  Contact developers.
       ! </ERROR>
       CALL error_mesg('diag_manager_mod::average_tiles1d',&
            & "diag_field_id less than 0.  Contact developers.", FATAL)
    END IF

    ! Initialize local_missing_value
    IF ( input_fields(diag_field_id)%missing_value_present ) THEN
       local_missing_value = input_fields(diag_field_id)%missing_value
    ELSE
       local_missing_value = 0.0
    END IF

    ! Initialize s and out to zero.
    s(:) = 0.0
    out(:) = 0.0

    DO it = 1, SIZE(area,dim=2)
       WHERE ( mask(:,it) )
          out(:) = out(:) + x(:,it)*area(:,it)
          s(:) = s(:) + area(:,it)
       END WHERE
    END DO

    WHERE ( s(:) > 0 )
       out(:) = out(:)/s(:)
    ELSEWHERE
       out(:) = local_missing_value
    END WHERE
  END SUBROUTINE average_tiles1d

  !> @return true if send is successful
  LOGICAL FUNCTION send_tile_averaged_data2d ( id, field, area, time, mask )
    INTEGER, INTENT(in) :: id  !< id od the diagnostic field
    REAL, INTENT(in) :: field(:,:,:) !< field to average and send
    REAL, INTENT(in) :: area (:,:,:) !< area of tiles (== averaging weights), arbitrary units
    TYPE(time_type), INTENT(in)  :: time !< current time
    LOGICAL, INTENT(in),OPTIONAL :: mask (:,:,:) !< land mask

    REAL, DIMENSION(SIZE(field,1),SIZE(field,2)) :: out(SIZE(field,1), SIZE(field,2))

    ! If id is < 0 it means that this field is not registered, simply return
    IF ( id <= 0 ) THEN
       send_tile_averaged_data2d = .FALSE.
       RETURN
    END IF

    CALL average_tiles(id, field, area, mask, out)
    send_tile_averaged_data2d = send_data(id, out, time, mask=ANY(mask,DIM=3))
  END FUNCTION send_tile_averaged_data2d

  !> @return true if send is successful
  LOGICAL FUNCTION send_tile_averaged_data3d( id, field, area, time, mask )
    INTEGER, INTENT(in) :: id !< id of the diagnostic field
    REAL, DIMENSION(:,:,:,:), INTENT(in) :: field !< (lon, lat, tile, lev) field to average and send
    REAL, DIMENSION(:,:,:), INTENT(in) :: area (:,:,:) !< (lon, lat, tile) tile areas ( == averaging
                                                       !! weights), arbitrary units
    TYPE(time_type), INTENT(in)  :: time !< current time
    LOGICAL, DIMENSION(:,:,:), INTENT(in), OPTIONAL :: mask !< (lon, lat, tile) land mask

    REAL, DIMENSION(SIZE(field,1),SIZE(field,2),SIZE(field,4)) :: out
    LOGICAL, DIMENSION(SIZE(field,1),SIZE(field,2),SIZE(field,4)) :: mask3
    INTEGER :: it

    ! If id is < 0 it means that this field is not registered, simply return
    IF ( id <= 0 ) THEN
       send_tile_averaged_data3d = .FALSE.
       RETURN
    END IF

    DO it=1, SIZE(field,4)
       CALL average_tiles(id, field(:,:,:,it), area, mask, out(:,:,it) )
    END DO

    mask3(:,:,1) = ANY(mask,DIM=3)
    DO it = 2, SIZE(field,4)
       mask3(:,:,it) = mask3(:,:,1)
    END DO

    send_tile_averaged_data3d = send_data( id, out, time, mask=mask3 )
  END FUNCTION send_tile_averaged_data3d

  !> @brief Calculates tile average of a field
  SUBROUTINE average_tiles(diag_field_id, x, area, mask, out)
    INTEGER, INTENT(in) :: diag_field_id
    REAL, DIMENSION(:,:,:), INTENT(in) :: x !< (lon, lat, tile) field to average
    REAL, DIMENSION(:,:,:), INTENT(in) :: area !< (lon, lat, tile) fractional area
    LOGICAL, DIMENSION(:,:,:), INTENT(in) :: mask !< (lon, lat, tile) land mask
    REAL, DIMENSION(:,:), INTENT(out) :: out !< (lon, lat) result of averaging

    INTEGER  :: it !< iterator over tile number
    REAL, DIMENSION(SIZE(x,1),SIZE(x,2)) :: s !< area accumulator
    REAL :: local_missing_value

    ! # FATAL if diag_field_id is less than 0, indicates field was not in diag_table.
    ! The calling functions should not have passed in an invalid diag_field_id
    IF ( diag_field_id <= 0 ) THEN
       ! <ERROR STATUS="FATAL">
       !   diag_field_id less than 0.  Contact developers.
       ! </ERROR>
       CALL error_mesg('diag_manager_mod::average_tiles',&
            & "diag_field_id less than 0.  Contact developers.", FATAL)
    END IF

    ! Initialize local_missing_value
    IF ( input_fields(diag_field_id)%missing_value_present ) THEN
       local_missing_value = input_fields(diag_field_id)%missing_value
    ELSE
       local_missing_value = 0.0
    END IF

    ! Initialize s and out to zero.
    s(:,:) = 0.0
    out(:,:) = 0.0

    DO it = 1, SIZE(area,3)
       WHERE ( mask(:,:,it) )
          out(:,:) = out(:,:) + x(:,:,it)*area(:,:,it)
          s(:,:) = s(:,:) + area(:,:,it)
       END WHERE
    END DO

    WHERE ( s(:,:) > 0 )
       out(:,:) = out(:,:)/s(:,:)
    ELSEWHERE
       out(:,:) = local_missing_value
    END WHERE
  END SUBROUTINE average_tiles

  !> @return Integer writing_field
  INTEGER FUNCTION writing_field(out_num, at_diag_end, error_string, time)
    INTEGER, INTENT(in) :: out_num
    LOGICAL, INTENT(in) :: at_diag_end
    CHARACTER(len=*), INTENT(out) :: error_string
    TYPE(time_type), INTENT(in) :: time

    TYPE(time_type) :: middle_time
    TYPE(time_type) :: filename_time
    LOGICAL :: time_max, time_min, reduced_k_range, missvalue_present
    LOGICAL :: average, time_rms, need_compute, phys_window
    INTEGER :: in_num, file_num, freq, units
    INTEGER :: b1,b2,b3,b4 !< size of buffer along x,y,z,and diurnal axes
    INTEGER :: i, j, k, l, m
    REAL    :: missvalue, num
    REAL    :: fill_value !< The value the buffer is reset to after an output
    LOGICAL :: dev !< True if the buffer of the field is on the device
    LOGICAL :: any_found !< True if the buffer holds a value other than the missing value
    writing_field = 0

    need_compute = output_fields(out_num)%need_compute

    in_num = output_fields(out_num)%input_field
    IF ( input_fields(in_num)%static ) RETURN
    ! The buffer of a field posted from the device is averaged and reset there. The counts are on the host.
    dev = output_fields(out_num)%buffer_on_device

    missvalue = input_fields(in_num)%missing_value
    missvalue_present = input_fields(in_num)%missing_value_present
    reduced_k_range = output_fields(out_num)%reduced_k_range
    phys_window = output_fields(out_num)%phys_window
    ! Is this output field being time averaged?
    average = output_fields(out_num)%time_average
    ! Are we taking the rms of the field?
    ! If so, then average is also .TRUE.
    time_rms = output_fields(out_num)%time_rms
    ! Looking for max and min value of this field over the sampling interval?
    time_max = output_fields(out_num)%time_max
    time_min = output_fields(out_num)%time_min
    file_num = output_fields(out_num)%output_file
    freq = files(file_num)%output_freq
    units = files(file_num)%output_units

    ! If average get size: Average intervals are last_output, next_output
    IF ( average ) THEN
       b1=SIZE(output_fields(out_num)%buffer,1)
       b2=SIZE(output_fields(out_num)%buffer,2)
       b3=SIZE(output_fields(out_num)%buffer,3)
       b4=SIZE(output_fields(out_num)%buffer,4)
       IF ( input_fields(in_num)%mask_variant ) THEN
          ASSOCIATE (buf => output_fields(out_num)%buffer, cnt => output_fields(out_num)%counter)
          !$omp target teams loop collapse(4) if(dev)
          DO m=1, b4
             DO k=1, b3
                DO j=1, b2
                   DO i=1, b1
                      IF ( cnt(i,j,k,m) > 0. )THEN
                         buf(i,j,k,m) = buf(i,j,k,m)/cnt(i,j,k,m)
                         IF ( time_rms ) buf(i,j,k,m) = SQRT(buf(i,j,k,m))
                      ELSE
                         buf(i,j,k,m) =  missvalue
                      END IF
                   END DO
                END DO
             END DO
          END DO
          END ASSOCIATE
       ELSE  !not mask variant
          ASSOCIATE (buf => output_fields(out_num)%buffer)
          DO m = 1, b4
             IF ( phys_window ) THEN
                IF ( need_compute .OR. reduced_k_range ) THEN
                   num = REAL(output_fields(out_num)%num_elements(m)/output_fields(out_num)%region_elements)
                ELSE
                   num = REAL(output_fields(out_num)%num_elements(m)/output_fields(out_num)%total_elements)
                END IF
             ELSE
                num = output_fields(out_num)%count_0d(m)
             END IF
             IF ( num > 0. ) THEN
                IF ( missvalue_present ) THEN
                   !$omp target teams loop collapse(3) if(dev)
                   DO k=1, b3
                      DO j=1, b2
                         DO i=1, b1
                            IF ( buf(i,j,k,m) /= missvalue ) THEN
                               buf(i,j,k,m) = buf(i,j,k,m)/num
                               IF ( time_rms ) buf(i,j,k,m) = SQRT(buf(i,j,k,m))
                            END IF
                         END DO
                      END DO
                   END DO
                ELSE
                   !$omp target teams loop collapse(3) if(dev)
                   DO k=1, b3
                      DO j=1, b2
                         DO i=1, b1
                            buf(i,j,k,m) = buf(i,j,k,m)/num
                            IF ( time_rms ) buf(i,j,k,m) = SQRT(buf(i,j,k,m))
                         END DO
                      END DO
                   END DO
                END IF
             ELSE IF ( .NOT. at_diag_end ) THEN
                IF ( missvalue_present ) THEN
                   any_found = .FALSE.
                   !$omp target teams loop collapse(4) reduction(.or.:any_found) map(tofrom: any_found) if(dev)
                   DO l=1, b4
                      DO k=1, b3
                         DO j=1, b2
                            DO i=1, b1
                               IF ( buf(i,j,k,l) /= missvalue ) any_found = .TRUE.
                            END DO
                         END DO
                      END DO
                   END DO
                   IF ( any_found ) THEN
                      WRITE (error_string,'(a,"/",a)')&
                           & TRIM(input_fields(in_num)%module_name), &
                           & TRIM(output_fields(out_num)%output_name)
                      writing_field = -1
                      RETURN
                   END IF
                END IF
             END IF
          END DO
          END ASSOCIATE
       END IF ! mask_variant
    ELSE IF ( time_min .OR. time_max ) THEN
       IF ( missvalue_present ) THEN
          b1 = SIZE(output_fields(out_num)%buffer,1)
          b2 = SIZE(output_fields(out_num)%buffer,2)
          b3 = SIZE(output_fields(out_num)%buffer,3)
          b4 = SIZE(output_fields(out_num)%buffer,4)
          ASSOCIATE (buf => output_fields(out_num)%buffer)
          !$omp target teams loop collapse(4) if(dev)
          DO m = 1, b4
             DO k = 1, b3
                DO j = 1, b2
                   DO i = 1, b1
                      IF ( ABS(buf(i,j,k,m)) == MIN_VALUE ) buf(i,j,k,m) = missvalue
                   END DO
                END DO
             END DO
          END DO
          END ASSOCIATE
       END IF ! if missvalue is NOT present buffer retains max_value or min_value
    END IF !average

    ! The output below uses the host copy of the buffer.
    IF ( dev ) THEN
       ASSOCIATE (b => output_fields(out_num)%buffer)
          !$omp target update from(b)
       END ASSOCIATE
       output_fields(out_num)%buffer_host_current = .TRUE.
    END IF

    ! Output field
    IF ( at_diag_end .AND. freq == END_OF_RUN ) output_fields(out_num)%next_output = time
! if (time .eq. output_fields(out_num)%next_output) then
    IF ( (output_fields(out_num)%time_ops) .AND. (.NOT. mix_snapshot_average_fields) ) THEN
       middle_time = (output_fields(out_num)%last_output+output_fields(out_num)%next_output)/2
       if (trim(files(file_num)%filename_time_bounds) == "begin") then
           filename_time = output_fields(out_num)%last_output
       elseif (trim(files(file_num)%filename_time_bounds) == "middle") then
           filename_time = middle_time
       elseif (trim(files(file_num)%filename_time_bounds) == "end") then
           filename_time = output_fields(out_num)%next_output
       endif

       CALL diag_data_out(file_num, out_num, output_fields(out_num)%buffer, middle_time, &
                 & filename_time=filename_time)
    ELSE
       CALL diag_data_out(file_num, out_num, &
                 & output_fields(out_num)%buffer, output_fields(out_num)%next_output)
    END IF
!output_fields(out_num)%last_output = output_fields(out_num)%next_output
! endif
    IF ( at_diag_end ) RETURN

    ! Take care of cleaning up the time counters and the storeage size
    output_fields(out_num)%last_output = output_fields(out_num)%next_output
    IF ( freq == END_OF_RUN ) THEN
       output_fields(out_num)%next_output = time
    ELSE
       IF ( freq == EVERY_TIME ) THEN
          output_fields(out_num)%next_output = time
       ELSE
          output_fields(out_num)%next_output = output_fields(out_num)%next_next_output
          output_fields(out_num)%next_next_output = &
               & diag_time_inc(output_fields(out_num)%next_next_output, freq, units)
       END IF
       output_fields(out_num)%count_0d(:) = 0.0
       output_fields(out_num)%num_elements(:) = 0
       IF ( time_max ) THEN
          fill_value = MAX_VALUE
       ELSE IF ( time_min ) THEN
          fill_value = MIN_VALUE
       ELSE
          fill_value = EMPTY
       END IF
       b1 = SIZE(output_fields(out_num)%buffer,1)
       b2 = SIZE(output_fields(out_num)%buffer,2)
       b3 = SIZE(output_fields(out_num)%buffer,3)
       b4 = SIZE(output_fields(out_num)%buffer,4)
       ASSOCIATE (buf => output_fields(out_num)%buffer)
       !$omp target teams loop collapse(4) if(dev)
       DO m = 1, b4
          DO k = 1, b3
             DO j = 1, b2
                DO i = 1, b1
                   buf(i,j,k,m) = fill_value
                END DO
             END DO
          END DO
       END DO
       END ASSOCIATE
       IF ( dev ) output_fields(out_num)%buffer_host_current = .FALSE.
       IF ( input_fields(in_num)%mask_variant .AND. average ) THEN
          b1 = SIZE(output_fields(out_num)%counter,1)
          b2 = SIZE(output_fields(out_num)%counter,2)
          b3 = SIZE(output_fields(out_num)%counter,3)
          b4 = SIZE(output_fields(out_num)%counter,4)
          ASSOCIATE (cnt => output_fields(out_num)%counter)
          !$omp target teams loop collapse(4) if(dev)
          DO m = 1, b4
             DO k = 1, b3
                DO j = 1, b2
                   DO i = 1, b1
                      cnt(i,j,k,m) = 0.0
                   END DO
                END DO
             END DO
          END DO
          END ASSOCIATE
       END IF
    END IF
  END FUNCTION writing_field

  SUBROUTINE diag_manager_set_time_end(Time_end_in)
    TYPE (time_type), INTENT(in) :: Time_end_in

    Time_end = Time_end_in
    if (use_modern_diag) then
      call fms_diag_object%set_time_end(time_end_in)
    endif

  END SUBROUTINE diag_manager_set_time_end

  !-----------------------------------------------------------------------
  !> @brief The subroutine 'diag_send_complete_instant' allows the user to
  !! save diagnostic data on variable intervals (user defined in code logic)
  !! to the same file.  The argument (time_type) will be written to the
  !! time axis correspondingly.
  !!
  !> The user is responsible for any averaging of accumulated data
  !! as this routine is not designed for instantaneous values.  This routine
  !! works only for send_data calls within OpenMP regions as they are buffered
  !! until the complete signal is given.
  SUBROUTINE diag_send_complete_instant(time)
    TYPE (time_type), INTENT(in) :: time
    !--- local variables
    integer :: file, j, freq, in_num, file_num, out_num

    DO file = 1, num_files
      freq = files(file)%output_freq
      IF (freq == 0) then
        DO j = 1, files(file)%num_fields
          out_num = files(file)%fields(j)
          in_num = output_fields(out_num)%input_field
          IF ( (input_fields(in_num)%numthreads == 1) .AND.&
               & (input_fields(in_num)%active_omp_level.LE.1) ) CYCLE
          file_num = output_fields(out_num)%output_file
          CALL diag_data_out(file_num, out_num, &
               & output_fields(out_num)%buffer, time)
        END DO
      END IF
    END DO
  END SUBROUTINE diag_send_complete_instant

  !-----------------------------------------------------------------------
  !> @brief Saves diagnostic data for the given time value.
  SUBROUTINE diag_send_complete(time_step, err_msg)
    TYPE (time_type), INTENT(in)           :: time_step
    character(len=*), INTENT(out), optional :: err_msg

    type(time_type)    :: next_time, time
    integer            :: file, j, out_num, in_num, freq, status
    logical            :: local_output, need_compute
    CHARACTER(len=128) :: error_string

    IF ( Time_end == Time_zero ) THEN
       ! <ERROR STATUS="FATAL">
       !   diag_manager_set_time_end must be called before diag_send_complete
       ! </ERROR>
       CALL error_mesg('diag_manager_mod::diag_send_complete',&
            & "diag_manager_set_time_end must be called before diag_send_complete", FATAL)
    END IF

    if (use_modern_diag) then
       call fms_diag_object%fms_diag_send_complete(time_step)
       return
    endif

    DO file = 1, num_files
       freq = files(file)%output_freq
       DO j = 1, files(file)%num_fields
          out_num = files(file)%fields(j) !this is position of output_field in array output_fields
          in_num = output_fields(out_num)%input_field

          IF ( (input_fields(in_num)%numthreads == 1) .AND. (input_fields(in_num)%active_omp_level.LE.1) ) CYCLE
          IF ( output_fields(out_num)%static .OR. freq == END_OF_RUN ) CYCLE
          time = input_fields(in_num)%time
          IF ( time >= time_end ) CYCLE

          ! is this field output on a local domain only?
          local_output = output_fields(out_num)%local_output
          ! if local_output, does the current PE take part in send_data?
          need_compute = output_fields(out_num)%need_compute
          ! skip all PEs not participating in outputting this field
          IF ( local_output .AND. (.NOT.need_compute) ) CYCLE
          next_time = time + time_step

          IF ( next_time > output_fields(out_num)%next_output ) THEN
             ! A non-static field that has skipped a time level is an error
             IF ( next_time > output_fields(out_num)%next_next_output .AND. freq > 0 ) THEN
                IF ( mpp_pe() .EQ. mpp_root_pe() ) THEN
                   WRITE (error_string,'(a,"/",a)')&
                        & TRIM(input_fields(in_num)%module_name), &
                        & TRIM(output_fields(out_num)%output_name)
                   IF ( fms_error_handler('diag_send_complete',&
                        & 'module/output_field '//TRIM(error_string)//&
                        & ' is skipped one time level in output data', err_msg)) RETURN
                END IF
             END IF

             status = writing_field(out_num, .FALSE., error_string, next_time)
             IF ( status == -1 ) THEN
                IF ( mpp_pe() .EQ. mpp_root_pe() ) THEN
                   IF(fms_error_handler('diag_manager_mod::diag_send_complete','module/output_field '//&
                        & TRIM(error_string)//', write EMPTY buffer', err_msg)) RETURN
                END IF
             END IF
          END IF  !time > output_fields(out_num)%next_output
       END DO
    END DO

  END SUBROUTINE diag_send_complete

  !> @brief Flushes diagnostic buffers where necessary. Close diagnostics files.
  !!   A warning will be issued here if a field in diag_table is not registered
  SUBROUTINE diag_manager_end(time)
    TYPE(time_type), INTENT(in) :: time

    INTEGER :: file
    INTEGER :: out_num

    IF ( do_diag_field_log ) THEN
       close (diag_log_unit)
    END IF
    DO file = 1, num_files
       CALL closing_file(file, time)
    END DO
    ! Release the device copies of the buffers of fields posted from the device.
    DO out_num = 1, num_output_fields
       IF ( output_fields(out_num)%buffer_on_device ) THEN
          ASSOCIATE (b => output_fields(out_num)%buffer)
             !$omp target exit data map(delete: b)
          END ASSOCIATE
          IF ( input_fields(output_fields(out_num)%input_field)%mask_variant .AND. &
               & output_fields(out_num)%time_average ) THEN
             ASSOCIATE (b => output_fields(out_num)%counter)
                !$omp target exit data map(delete: b)
             END ASSOCIATE
          END IF
          output_fields(out_num)%buffer_on_device = .FALSE.
          output_fields(out_num)%buffer_host_current = .TRUE.
       END IF
    END DO
    if (allocated(fileobjU)) deallocate(fileobjU)
    if (allocated(fileobj)) deallocate(fileobj)
    if (allocated(fileobjND)) deallocate(fileobjND)
    if (allocated(fnum_for_domain)) deallocate(fnum_for_domain)

    if (use_modern_diag) then
      call fms_diag_object%diag_end(time)
    endif
  END SUBROUTINE diag_manager_end

  !> @brief Replaces diag_manager_end; close just one file: files(file)
  SUBROUTINE closing_file(file, time)
    INTEGER, INTENT(in) :: file
    TYPE(time_type), INTENT(in) :: time

    INTEGER :: j, i, input_num, freq, status
    INTEGER :: stdout_unit
    LOGICAL :: reduced_k_range, need_compute, local_output
    CHARACTER(len=128) :: message

    stdout_unit = stdout()

    ! Output all registered, non_static output_fields
    DO j = 1, files(file)%num_fields
       i = files(file)%fields(j) !this is position of output_field in array output_fields

       ! is this field output on a local domain only?
       local_output = output_fields(i)%local_output
       ! if local_output, does the current PE take part in send_data?
       need_compute = output_fields(i)%need_compute

       reduced_k_range = output_fields(i)%reduced_k_range

       ! skip all PEs not participating in outputting this field
       IF ( local_output .AND. (.NOT. need_compute) ) CYCLE
       ! skip fields that were not registered or non-static
       input_num = output_fields(i)%input_field
       IF ( input_fields(input_num)%static ) CYCLE
       IF ( .NOT.input_fields(input_num)%register ) CYCLE
       freq = files(file)%output_freq
       IF ( freq /= END_OF_RUN .AND. files(file)%file_unit < 0 &
            & .AND. ALL(output_fields(i)%num_elements(:) == 0)&
            & .AND. ALL(output_fields(i)%count_0d(:) == 0) ) CYCLE
       ! Is it time to output for this field; CAREFUL ABOUT >= vs > HERE
       ! For end should be >= because no more data is coming
       IF ( time >= output_fields(i)%next_output .OR. freq == END_OF_RUN ) THEN
          IF ( time >= output_fields(i)%next_next_output .AND. freq > 0 ) THEN
             WRITE (message,'(a,"/",a)') TRIM(input_fields(input_num)%module_name), &
                  & TRIM(output_fields(i)%output_name)
             ! <ERROR STATUS="WARNING">
             !   <input_fields(input_num)%module_name>/<output_fields(i)%output_name> skip one time
             !   level, maybe send_data never called
             ! </ERROR>
             IF ( mpp_pe() .EQ. mpp_root_pe() ) &
                  & CALL error_mesg('diag_manager_mod::closing_file', 'module/output_field ' //&
                  & TRIM(message)//', skip one time level, maybe send_data never called', WARNING)
             status = writing_field(i, .TRUE.,message,time)
          ELSE
             status = writing_field(i, .TRUE., message, time)
          END IF
       ELSEIF ( .NOT.output_fields(i)%written_once ) THEN
          ! <ERROR STATUS="NOTE">
          !   <output_fields(i)%output_name) NOT available, check if output interval > runlength.
          !   NetCDF fill_values are written
          ! </ERROR>
          CALL error_mesg('Potential error in diag_manager_end ',&
               & TRIM(output_fields(i)%output_name)//' NOT available,'//&
               & ' check if output interval > runlength. Netcdf fill_values are written', NOTE)
          output_fields(i)%buffer = FILL_VALUE
          CALL diag_data_out(file, i, output_fields(i)%buffer, time, .TRUE.)
       END IF
    END DO
    ! Now it's time to output static fields
    CALL write_static(file)

    ! Write out the number of bytes of data saved to this file
    IF ( write_bytes_in_file ) THEN
       CALL mpp_sum (files(file)%bytes_written)
       IF ( mpp_pe() == mpp_root_pe() )&
            & WRITE (stdout_unit,'(a,i12,a,a)') 'Diag_Manager: ',files(file)%bytes_written, &
            & ' bytes of data written to file ',TRIM(files(file)%name)
    END IF
  END SUBROUTINE closing_file

  !> @brief Initialize Diagnostics Manager.
  !! @details Open and read diag_table. Select fields and files for diagnostic output.
  SUBROUTINE diag_manager_init(diag_model_subset, time_init, err_msg)
!$  USE omp_lib, ONLY: omp_get_default_device, omp_get_num_devices
    INTEGER, OPTIONAL, INTENT(IN) :: diag_model_subset
    INTEGER, DIMENSION(6), OPTIONAL, INTENT(IN) :: time_init !< Model time diag_manager initialized
    CHARACTER(len=*), INTENT(out), OPTIONAL :: err_msg

    CHARACTER(len=*), PARAMETER :: SEP = '|'

    INTEGER, PARAMETER :: FltKind = R4_KIND
    INTEGER, PARAMETER :: DblKind = R8_KIND
    INTEGER :: diag_subset_output
    INTEGER :: mystat
    INTEGER, ALLOCATABLE, DIMENSION(:) :: pelist
    INTEGER :: stdlog_unit, stdout_unit
    integer :: j
    CHARACTER(len=256) :: err_msg_local
!$  INTEGER :: default_device !< OpenMP default device number
!$  INTEGER :: num_devices    !< Number of OpenMP devices

    NAMELIST /diag_manager_nml/ append_pelist_name, mix_snapshot_average_fields, max_output_fields, &
         & max_input_fields, max_axes, do_diag_field_log, write_bytes_in_file, debug_diag_manager,&
         & max_num_axis_sets, max_files, use_cmor, issue_oor_warnings,&
         & oor_warnings_fatal, max_out_per_in_field, flush_nc_files, region_out_use_alt_value, max_field_attributes,&
         & max_file_attributes, max_axis_attributes, prepend_date, use_modern_diag, use_clock_average, &
         & field_log_separator, use_refactored_send, &
         & wildcard_filename_prefix, wildcard_filename_separator

    ! If the module was already initialized do nothing
    IF ( module_is_initialized ) RETURN

    ! Clear the err_msg variable if contains any residual information
    IF ( PRESENT(err_msg) ) err_msg = ''

    ! Initialize diag_util_mod and diag_data_mod
    ! These init routine only write out the version number to the log file
    call diag_util_init()
    call diag_data_init()

    ! Posts with on_device=.true. update the buffers on the device only if OpenMP target regions run on one, that
    ! is, if the default device is not the host. Without OpenMP, these lines are comments.
!$  default_device = omp_get_default_device()
!$  num_devices = omp_get_num_devices()
!$  device_posts = default_device >= 0 .AND. default_device < num_devices

    ! Determine pack_size from how many bytes a real value has (how compiled)
    pack_size = SIZE(TRANSFER(0.0_DblKind, (/0.0, 0.0, 0.0, 0.0/)))
    IF (pack_size .EQ. 1) then
      pack_size_str = "double"
    else if (pack_size .EQ. 2) then
      pack_size_str = "float"
    else
       IF ( fms_error_handler('diag_manager_mod::diag_manager_init', 'unknown pack_size.  Must be 1, or 2.', &
          &  err_msg) ) RETURN
    END IF

    ! Get min and max values for real(kind=R4_KIND)
    min_value = HUGE(0.0_FltKind)
    max_value = -min_value

    ! get stdlog and stdout unit number
    stdlog_unit = stdlog()
    stdout_unit = stdout()

    ! version number to logfile
    CALL write_version_number("DIAG_MANAGER_MOD", version)

    Time_zero = set_time(0,0)
    !--- initialize time_end to time_zero
    Time_end  = Time_zero
    diag_subset_output = DIAG_ALL
    IF ( PRESENT(diag_model_subset) ) THEN
       IF ( diag_model_subset >= DIAG_OTHER .AND. diag_model_subset <= DIAG_ALL ) THEN
          diag_subset_output = diag_model_subset
       ELSE
          IF ( fms_error_handler('diag_manager_mod::diag_manager_init', 'invalid value of diag_model_subset', &
             & err_msg) ) RETURN
       END IF
    END IF

    READ (input_nml_file, NML=diag_manager_nml, IOSTAT=mystat)
    ! Check the status of reading the diag_manager_nml

    IF ( check_nml_error(IOSTAT=mystat, NML_NAME='DIAG_MANAGER_NML') < 0 ) THEN
       IF ( mpp_pe() == mpp_root_pe() ) THEN
          CALL error_mesg('diag_manager_mod::diag_manager_init', &
               & 'DIAG_MANAGER_NML not found in input nml file.  Using defaults.', WARNING)
       END IF
    END IF

    IF (.not. use_modern_diag .and. use_clock_average) &
      call mpp_error(FATAL, "diag_manager_mod: You cannot set use_modern_diag=.false. and &
        & use_clock_average=.true. in diag_manager_nml")

    IF ( mpp_pe() == mpp_root_pe() ) THEN
       WRITE (stdlog_unit, diag_manager_nml)
    END IF

    ! Issue note about using the CMOR missing value.
    IF ( use_cmor ) THEN
       err_msg_local = ''
       WRITE (err_msg_local,'(ES8.1E2)') CMOR_MISSING_VALUE
       CALL error_mesg('diag_manager_mod::diag_manager_init', 'Using CMOR missing value ('//TRIM(err_msg_local)// &
            & ').', NOTE)
    END IF

    ! wildcard_filename_prefix/separator are inserted directly into output file names, so must not
    ! contain a directory separator
    IF ( INDEX(TRIM(wildcard_filename_prefix), '/') > 0 ) THEN
       CALL error_mesg('diag_manager_mod::diag_manager_init', 'DIAG_MANAGER_NML variable '//&
            & 'wildcard_filename_prefix ("'//TRIM(wildcard_filename_prefix)//'") cannot contain "/"', FATAL)
    END IF
    IF ( INDEX(TRIM(wildcard_filename_separator), '/') > 0 ) THEN
       CALL error_mesg('diag_manager_mod::diag_manager_init', 'DIAG_MANAGER_NML variable '//&
            & 'wildcard_filename_separator ("'//TRIM(wildcard_filename_separator)//'") cannot contain "/"', FATAL)
    END IF

    ! How to handle Out of Range Warnings.
    IF ( oor_warnings_fatal ) THEN
       oor_warning = FATAL
       CALL error_mesg('diag_manager_mod::diag_manager_init', 'Out &
            &of Range warnings are fatal.', NOTE)
    ELSEIF ( .NOT.issue_oor_warnings ) THEN
       CALL error_mesg('diag_manager_mod::diag_manager_init', 'Out &
            &of Range warnings will be ignored.', NOTE)
    END IF

    IF ( mix_snapshot_average_fields ) THEN
       IF ( .not. use_modern_diag ) THEN
          CALL error_mesg('diag_manager_mod::diag_manager_init', 'Setting diag_manager_nml variable '//&
               & 'mix_snapshot_average_fields = .TRUE. will cause ERRORS in the time coordinates '//&
               & 'of all time averaged fields.  Strongly recommend setting mix_snapshot_average_fields '//&
               & '= .FALSE.', NOTE)
       ELSE
          CALL error_mesg('diag_manager_mod::diag_manager_init', 'mix_snapshot_average_fields = .TRUE. is not '//&
               & 'supported if use_modern_diag = .TRUE. Please set mix_snapshot_average_fields '//&
               & 'to .FALSE. and put instantaneous and averaged fields in separate files!', FATAL)
       END IF
    END IF
    ALLOCATE(output_fields(max_output_fields))
    ALLOCATE(input_fields(max_input_fields))
    DO j = 1, max_input_fields
      ALLOCATE(input_fields(j)%output_fields(MAX_OUT_PER_IN_FIELD))
    END DO
!> Allocate files
    ALLOCATE(files(max_files))
    ALLOCATE(fileobjU(max_files))
    ALLOCATE(fileobj(max_files))
    ALLOCATE(fileobjND(max_files))
    ALLOCATE(fnum_for_domain(max_files))
    !> Initialize fnum_for_domain with "dn" which stands for done
    fnum_for_domain(:) = "dn"
    ALLOCATE(pelist(mpp_npes()))
    CALL mpp_get_current_pelist(pelist, pelist_name)

    ! set the diag_init_time if time_init present.  Otherwise, set it to base_time
    IF ( PRESENT(time_init) ) THEN
       diag_init_time = set_date(time_init(1), time_init(2), time_init(3), time_init(4),&
            & time_init(5), time_init(6))
    ELSE
       diag_init_time = get_base_time()
       IF ( prepend_date .EQV. .TRUE. ) THEN
          CALL error_mesg('diag_manager_mod::diag_manager_init',&
               & 'prepend_date only supported when diag_manager_init is called with time_init present.', NOTE)
          prepend_date = .FALSE.
       END IF
    END IF

    if (use_modern_diag) then
      CALL error_mesg('diag_manager_mod::diag_manager_init',&
               & 'You are using the yaml version of the diag table', NOTE)
      CALL fms_diag_object%init(diag_subset_output, time_init)
    endif
   if (.not. use_modern_diag) then
     CALL error_mesg('diag_manager_mod::diag_manager_init',&
               & 'You are using the legacy version of the diag table', NOTE)
     CALL parse_diag_table(DIAG_SUBSET=diag_subset_output, ISTAT=mystat, ERR_MSG=err_msg_local)
     IF ( mystat /= 0 ) THEN
       IF ( fms_error_handler('diag_manager_mod::diag_manager_init',&
            & 'Error parsing diag_table. '//TRIM(err_msg_local), err_msg) ) RETURN
     END IF
   endif
    !initialize files%bytes_written to zero
    files(:)%bytes_written = 0

    ! open diag field log file
    IF ( do_diag_field_log.AND.mpp_pe().EQ.mpp_root_pe() ) THEN
      open(newunit=diag_log_unit, file='diag_field_log.out.'//string(mpp_pe()), action='WRITE')
      WRITE (diag_log_unit,'(777a)') &
           & 'Module',         FIELD_LOG_SEPARATOR, 'Field',     FIELD_LOG_SEPARATOR, &
           & 'Long Name',      FIELD_LOG_SEPARATOR, 'Units',     FIELD_LOG_SEPARATOR, &
           & 'Number of Axis', FIELD_LOG_SEPARATOR, 'Time Axis', FIELD_LOG_SEPARATOR, &
           & 'Missing Value',  FIELD_LOG_SEPARATOR, 'Min Value', FIELD_LOG_SEPARATOR,  &
           & 'Max Value',      FIELD_LOG_SEPARATOR, 'AXES LIST'
    END IF

    module_is_initialized = .TRUE.
    ! create axis_id for scalars here
    if(.not. use_modern_diag) null_axis_id = diag_axis_init('scalar_axis', (/0./), 'none', 'N', 'none')
    RETURN
  END SUBROUTINE diag_manager_init

  !> @brief Return base date for diagnostics.
  !! @details Return date information for diagnostic reference time.
  SUBROUTINE get_base_date(year, month, day, hour, minute, second)
    INTEGER, INTENT(out) :: year, month, day, hour, minute, second

    ! <ERROR STATUS="FATAL">module has not been initialized</ERROR>
    IF (.NOT.module_is_initialized) CALL error_mesg ('diag_manager_mod::get_base_date', &
         & 'module has not been initialized', FATAL)
    year   = get_base_year()
    month  = get_base_month()
    day    = get_base_day()
    hour   = get_base_hour()
    minute = get_base_minute()
    second = get_base_second()
  END SUBROUTINE get_base_date

  !> @brief Determine whether data is needed for the current model time step.
  !! @return Logical need_data
  !! @details Determine whether data is needed for the current model time step.
  !!     Since diagnostic data are buffered, the "next" model time is passed
  !!     instead of the current model time. This call can be used to minimize
  !!     overhead for complicated diagnostics.
  LOGICAL FUNCTION need_data(diag_field_id, next_model_time)
    TYPE(time_type), INTENT(in) :: next_model_time !< next_model_time = current model time + model time_step
    INTEGER, INTENT(in) :: diag_field_id

    INTEGER :: i, out_num

    need_data = .FALSE.
    IF ( diag_field_id < 0 ) RETURN ! this field is unused
    DO i = 1, input_fields(diag_field_id)%num_output_fields
       ! Get index to an output field
       out_num = input_fields(diag_field_id)%output_fields(i)
       IF ( .NOT.output_fields(out_num)%static ) THEN
          IF ( next_model_time > output_fields(out_num)%next_output ) need_data=.TRUE.
          ! Is this output field being time averaged?
          ! assume average data based on every timestep
          ! needs to be changed when different forms of averaging are implemented
          IF ( output_fields(out_num)%time_average) need_data = .TRUE.
       END IF
    END DO
    RETURN
  END FUNCTION need_data

  !> @brief Finds or initializes a diurnal time axis and returns its' ID.
  !! @return Integer init_diurnal_axis
  !! @details Given number of time intervals in the day, finds or initializes a diurnal time axis
  !!     and returns its ID. It uses get_base_date, so should be in the file where it's accessible.
  !!     The units are 'days since BASE_DATE', all diurnal axes belong to the set 'diurnal'
  INTEGER FUNCTION init_diurnal_axis(n_samples)
    INTEGER, INTENT(in) :: n_samples !< number of intervals during the day

    REAL :: center_data  (n_samples)   !< central points of time intervals
    REAL :: edges (n_samples+1) !< boundaries of time intervals
    INTEGER :: edges_id !< id of the corresponding edges
    INTEGER :: i
    INTEGER :: year !< components of the base date
    INTEGER :: month !< components of the base date
    INTEGER :: day !< components of the base date
    INTEGER :: hour !< components of the base date
    INTEGER :: minute !< components of the base date
    INTEGER :: second !< components of the base date
    CHARACTER(32)  :: name  !< name of the axis
    CHARACTER(128) :: units !< units of time

    CALL get_base_date(year, month, day, hour, minute, second)
    WRITE (units,11) 'hours', year, month, day, hour, minute, second
11  FORMAT(a,' since ',i4.4,'-',i2.2,'-',i2.2,' ',i2.2,':',i2.2,':',i2.2)
    ! compute central points and units
    edges(1) = 0.0
    DO i = 1, n_samples
       center_data (i) = 24.0*(REAL(i)-0.5)/n_samples
       edges(i+1) = 24.0* REAL(i)/n_samples
    END DO

    ! define edges
    name = ''
    WRITE (name,'(a,i2.2)') 'time_of_day_edges_', n_samples
    edges_id = get_axis_num(name, 'diurnal')
    IF ( edges_id <= 0 ) THEN
       edges_id =  diag_axis_init(name,edges,units,'N','time of day edges', set_name='diurnal')
    END IF

    ! define axis itself
    name = ''
    WRITE (name,'(a,i2.2)') 'time_of_day_', n_samples
    init_diurnal_axis = get_axis_num(name, 'diurnal')
    IF ( init_diurnal_axis <= 0 ) THEN
       init_diurnal_axis = diag_axis_init(name, center_data, units, 'N', 'time of day', &
                           set_name='diurnal', edges=edges_id)
    END IF
  END FUNCTION init_diurnal_axis

  SUBROUTINE diag_field_attribute_init(diag_field_id, name, type, cval, ival, rval)
    INTEGER, INTENT(in) :: diag_field_id !< input field ID, obtained from diag_manager_mod::register_diag_field.
    CHARACTER(len=*), INTENT(in) :: name !< Name of the attribute
    INTEGER, INTENT(in) :: type !< NetCDF type (NF90_FLOAT, NF90_INT, NF90_CHAR)
    CHARACTER(len=*), INTENT(in), OPTIONAL :: cval !< Character string attribute value
    INTEGER, DIMENSION(:), INTENT(in), OPTIONAL :: ival !< Integer attribute value(s)
    REAL, DIMENSION(:), INTENT(in), OPTIONAL :: rval !< Real attribute value(s)

    INTEGER :: istat, length, i, j, this_attribute, out_field

    IF ( .NOT.first_send_data_call ) THEN
       ! Call error due to unable to add attribute after send_data called
       ! <ERROR STATUS="FATAL">
       !   Attempting to add attribute <name> to module/input_field <module_name>/<field_name>
       !   after first send_data call.  Too late.
       ! </ERROR>
       CALL error_mesg('diag_manager_mod::diag_field_add_attribute', 'Attempting to add attribute "'&
            &//TRIM(name)//'" to module/input_field "'//TRIM(input_fields(diag_field_id)%module_name)//'/'&
            &//TRIM(input_fields(diag_field_id)%field_name)//'" after first send_data call.  Too late.', FATAL)
    END IF

    ! Simply return if diag_field_id <= 0 --- not in diag_table
    IF ( diag_field_id .LE. 0 ) THEN
       RETURN
    ELSE
       DO j=1,input_fields(diag_field_id)%num_output_fields
          out_field = input_fields(diag_field_id)%output_fields(j)

          ! Allocate memory for the attributes
          CALL attribute_init(output_fields(out_field))

          ! Check if attribute already exists
          this_attribute = 0
          DO i=1, output_fields(out_field)%num_attributes
             IF ( TRIM(output_fields(out_field)%attributes(i)%name) .EQ. TRIM(name) ) THEN
                this_attribute = i
                EXIT
             END IF
          END DO

          IF ( this_attribute.NE.0 .AND. (type.EQ.NF90_INT .OR. type.EQ.NF90_FLOAT) ) THEN
             ! <ERROR STATUS="FATAL">
             !   Attribute <name> already defined for module/input_field <module_name>/<field_name>.
             !   Contact the developers
             ! </ERROR>
             CALL error_mesg('diag_manager_mod::diag_field_add_attribute',&
                  & 'Attribute "'//TRIM(name)//'" already defined for module/input_field "'&
                  &//TRIM(input_fields(diag_field_id)%module_name)//'/'&
                  &//TRIM(input_fields(diag_field_id)%field_name)//'".  Contact the developers.', FATAL)
          ELSE IF ( this_attribute.NE.0 .AND. type.EQ.NF90_CHAR .AND. debug_diag_manager ) THEN
             ! <ERROR STATUS="NOTE">
             !   Attribute <name> already defined for module/input_field <module_name>/<field_name>.
             !   Prepending.
             ! </ERROR>
             CALL error_mesg('diag_manager_mod::diag_field_add_attribute',&
                  & 'Attribute "'//TRIM(name)//'" already defined for module/input_field "'&
                  &//TRIM(input_fields(diag_field_id)%module_name)//'/'&
                  &//TRIM(input_fields(diag_field_id)%field_name)//'".  Prepending.', NOTE)
          ELSE IF ( this_attribute.EQ.0 ) THEN
             ! Defining a new attribute
             ! Increase the number of field attributes
             this_attribute = output_fields(out_field)%num_attributes + 1
             ! Checking to see if num_attributes == max_field_attributes, and return error message
             IF ( this_attribute .GT. max_field_attributes ) THEN
                ! <ERROR STATUS="FATAL">
                !   Number of attributes exceeds max_field_attributes for attribute <name>
                !   to module/input_field <module_name>/<field_name>.
                !   Increase diag_manager_nml:max_field_attributes.
                ! </ERROR>
                CALL error_mesg('diag_manager_mod::diag_field_add_attribute',&
                     & 'Number of attributes exceeds max_field_attributes for attribute "'&
                     &//TRIM(name)//'" to module/input_field "'//TRIM(input_fields(diag_field_id)%module_name)//'/'&
                     &//TRIM(input_fields(diag_field_id)%field_name)&
                     &//'".  Increase diag_manager_nml:max_field_attributes.', FATAL)
             ELSE
                output_fields(out_field)%num_attributes = this_attribute
                ! Set name and type
                output_fields(out_field)%attributes(this_attribute)%name = name
                output_fields(out_field)%attributes(this_attribute)%type = type
                ! Initialize catt to a blank string, as len_trim doesn't always work on an uninitialized string
                output_fields(out_field)%attributes(this_attribute)%catt = ''
             END IF
          END IF

          SELECT CASE (type)
          CASE (NF90_INT)
             IF ( .NOT.PRESENT(ival) ) THEN
                ! <ERROR STATUS="FATAL">
                !   Number type claims INTEGER, but ival not present for attribute <name> to
                !   module/input_field <module_name>/<field_name>.
                !   Contact the developers.
                ! </ERROR>
                CALL error_mesg('diag_manager_mod::diag_field_add_attribute',&
                     & 'Attribute type claims INTEGER, but ival not present for attribute "'&
                     &//TRIM(name)//'" to module/input_field "'//TRIM(input_fields(diag_field_id)%module_name)//'/'&
                     &//TRIM(input_fields(diag_field_id)%field_name)//'". Contact then developers.', FATAL)
             END IF
             length = SIZE(ival)
             ! Allocate iatt(:) to size of ival
             ALLOCATE(output_fields(out_field)%attributes(this_attribute)%iatt(length), STAT=istat)
             IF ( istat.NE.0 ) THEN
                ! <ERROR STATUS="FATAL">
                !   Unable to allocate iatt for attribute <name> to module/input_field <module_name>/<field_name>
                ! </ERROR>
                CALL error_mesg('diag_manager_mod::diag_field_add_attribute','Unable to allocate iatt for attribute "'&
                     &//TRIM(name)//'" to module/input_field "'//TRIM(input_fields(diag_field_id)%module_name)//'/'&
                     &//TRIM(input_fields(diag_field_id)%field_name)//'"', FATAL)
             END IF
             ! Set remaining fields
             output_fields(out_field)%attributes(this_attribute)%len = length
             output_fields(out_field)%attributes(this_attribute)%iatt = ival
          CASE (NF90_FLOAT)
             IF ( .NOT.PRESENT(rval) ) THEN
                ! <ERROR STATUS="FATAL">
                !   Attribute type claims READ, but rval not present for attribute <name> to
                !   module/input_field <module_name>/<field_name>.
                !   Contact the developers.
                ! </ERROR>
                CALL error_mesg('diag_manager_mod::diag_field_add_attribute',&
                     & 'Attribute type claims REAL, but rval not present for attribute "'&
                     &//TRIM(name)//'" to module/input_field "'//TRIM(input_fields(diag_field_id)%module_name)//'/'&
                     &//TRIM(input_fields(diag_field_id)%field_name)//'". Contact the developers.', FATAL)
             END IF
             length = SIZE(rval)
             ! Allocate iatt(:) to size of rval
             ALLOCATE(output_fields(out_field)%attributes(this_attribute)%fatt(length), STAT=istat)
             IF ( istat.NE.0 ) THEN
                ! <ERROR STATUS="FATAL">
                !   Unable to allocate fatt for attribute <name> to module/input_field <module_name>/<field_name>
                ! </ERROR>
                CALL error_mesg('diag_manager_mod::diag_field_add_attribute','Unable to allocate fatt for attribute "'&
                     &//TRIM(name)//'" to module/input_field "'//TRIM(input_fields(diag_field_id)%module_name)//'/'&
                     &//TRIM(input_fields(diag_field_id)%field_name)//'"', FATAL)
             END IF
             ! Set remaining fields
             output_fields(out_field)%attributes(this_attribute)%len = length
             output_fields(out_field)%attributes(this_attribute)%fatt = rval
          CASE (NF90_CHAR)
             IF ( .NOT.PRESENT(cval) ) THEN
                ! <ERROR STATUS="FATAL">
                !   Attribute type claims CHARACTER, but cval not present for attribute <name>
                !   to module/input_field <module_name>/<field_name>.
                !   Contact the developers.
                ! </ERROR>
                CALL error_mesg('diag_manager_mod::diag_field_add_attribute',&
                     & 'Attribute type claims CHARACTER, but cval not present for attribute "'&
                     &//TRIM(name)//'" to module/input_field "'//TRIM(input_fields(diag_field_id)%module_name)//'/'&
                     &//TRIM(input_fields(diag_field_id)%field_name)//'". Contact the developers.', FATAL)
             END IF
             CALL prepend_attribute(output_fields(out_field), TRIM(name), TRIM(cval))
          CASE default
             ! <ERROR STATUS="FATAL">
             !   Unknown attribute type for attribute <name> to module/input_field <module_name>/<field_name>.
             !   Contact the developers.
             ! </ERROR>
             CALL error_mesg('diag_manager_mod::diag_field_add_attribute', 'Unknown attribute type for attribute "'&
                  &//TRIM(name)//'" to module/input_field "'//TRIM(input_fields(diag_field_id)%module_name)//'/'&
                  &//TRIM(input_fields(diag_field_id)%field_name)//'". Contact the developers.', FATAL)
          END SELECT
       END DO
    END IF
  END SUBROUTINE diag_field_attribute_init

  !> @brief Add a scalr attribute to the diag field corresponding to a given id
  subroutine diag_field_add_attribute_0d(diag_field_id, att_name, att_value)
    INTEGER,          INTENT(in) :: diag_field_id !< ID number for field to add attribute to
    CHARACTER(len=*), INTENT(in) :: att_name      !< new attribute name
    class(*),         INTENT(in) :: att_value     !< new attribute value

    if (use_modern_diag) then
      select type(att_value)
      type is (real(kind=r4_kind))
         call fms_diag_object%fms_diag_field_add_attribute(diag_field_id, att_name, (/att_value /))
      type is (real(kind=r8_kind))
         call fms_diag_object%fms_diag_field_add_attribute(diag_field_id, att_name, (/att_value /))
      type is (integer(kind=i4_kind))
         call fms_diag_object%fms_diag_field_add_attribute(diag_field_id, att_name, (/att_value /))
      type is (character(len=*))
         call fms_diag_object%fms_diag_field_add_attribute(diag_field_id, att_name, (/att_value /))
      class default
         call mpp_error(FATAL, "Diag_field_add_attribute 0d:: unsupported type. The acceptable types "//&
                            "are float, double, integer, and string")
      end select
    else
      select type(att_value)
      type is (real(kind=r4_kind))
         CALL diag_field_attribute_init(diag_field_id, att_name, NF90_FLOAT, rval=real((/att_value/)))
      type is (real(kind=r8_kind))
         CALL diag_field_attribute_init(diag_field_id, att_name, NF90_FLOAT, rval=real((/att_value/)))
      type is (integer(kind=i4_kind))
         CALL diag_field_attribute_init(diag_field_id, att_name, NF90_INT, ival=(/att_value/))
      type is (character(len=*))
         CALL diag_field_attribute_init(diag_field_id, att_name, NF90_CHAR, cval=att_value)
      class default
         call mpp_error(FATAL, "Diag_field_add_attribute 0d:: unsupported type. The acceptable types "//&
                            "are float, double, integer, and string")
      end select
    endif

  end subroutine diag_field_add_attribute_0d

  !> @brief Add an 1D array attribute to the diag field corresponding to a given id
  subroutine diag_field_add_attribute_1d(diag_field_id, att_name, att_value)
    INTEGER,          INTENT(in) :: diag_field_id !< ID number for field to add attribute to
    CHARACTER(len=*), INTENT(in) :: att_name      !< new attribute name
    class(*),         INTENT(in) :: att_value(:)  !< new attribute value

    if (use_modern_diag) then
      call fms_diag_object%fms_diag_field_add_attribute(diag_field_id, att_name, att_value)
    else
      select type(att_value)
      type is (real(kind=r4_kind))
         CALL diag_field_attribute_init(diag_field_id, att_name, NF90_FLOAT, rval=real(att_value))
      type is (real(kind=r8_kind))
         CALL diag_field_attribute_init(diag_field_id, att_name, NF90_FLOAT, rval=real(att_value))
      type is (integer(kind=i4_kind))
         CALL diag_field_attribute_init(diag_field_id, att_name, NF90_INT, ival=att_value)
      class default
         call mpp_error(FATAL, "Diag_field_add_attribute 1d:: unsupported type. The acceptable types "//&
                               "are float, double, and integer")
      end select
    endif
  end subroutine diag_field_add_attribute_1d

  !> @brief Add the cell_measures attribute to a diag out field
  !!
  !> Add the cell_measures attribute to a give diag field.  This is useful if the
  !! area/volume fields for the diagnostic field are defined in another module after
  !! the diag_field.
  SUBROUTINE diag_field_add_cell_measures(diag_field_id, area, volume)
    INTEGER, INTENT(in) :: diag_field_id
    INTEGER, INTENT(in), OPTIONAL :: area !< diag ids of area
    INTEGER, INTENT(in), OPTIONAL :: volume !< diag ids of volume

    integer :: j, ind

    IF ( diag_field_id.GT.0 ) THEN
       IF ( .NOT.PRESENT(area) .AND. .NOT.present(volume) ) THEN
          CALL ERROR_MESG('diag_manager_mod::diag_field_add_cell_measures', &
               & 'either area or volume arguments must be present', FATAL )
       END IF

       if (use_modern_diag) then
         call fms_diag_object%fms_diag_field_add_cell_measures(diag_field_id, area, volume)
         return
       ENDIF

       DO j=1, input_fields(diag_field_id)%num_output_fields
          ind = input_fields(diag_field_id)%output_fields(j)
          CALL init_field_cell_measures(output_fields(ind), area=area, volume=volume)
       END DO
    END IF
  END SUBROUTINE diag_field_add_cell_measures

  !> @brief Copies a 3d buffer to a 4d buffer
  subroutine copy_3d_to_4d(data_in, data_out, field_name, on_device)
    class (*),        intent(in), target :: data_in(:,:,:) !< Data to copy
    character(len=*), intent(in) :: field_name     !< Name of the field copying (for error messages)
    class (*), allocatable, intent(out) :: data_out(:,:,:,:) !< 4D version of the data
    logical,          intent(in) :: on_device      !< If true, data_in is current on the OpenMP device, and the copy
                                                   !! is made there

    real(kind=r4_kind), pointer :: in_r4(:,:,:) !< data_in with lower bounds of 1, if r4
    real(kind=r8_kind), pointer :: in_r8(:,:,:) !< data_in with lower bounds of 1, if r8
    integer :: i, j, k, n1, n2, n3

    n1 = size(data_in,1)
    n2 = size(data_in,2)
    n3 = size(data_in,3)
    !TODO this should be extended to integers
    ! Bounds remapping gives the pointers lower bounds of 1, which nvfortran does not give polymorphic dummies.
    select type(data_in)
    type is (real(kind=r8_kind))
      allocate(real(kind=r8_kind) :: data_out(1:size(data_in,1), 1:size(data_in,2), 1:size(data_in,3), 1))
      select type (data_out)
      type is (real(kind=r8_kind))
        if (on_device) call device_alloc_r8_4d(data_out)
        in_r8(1:,1:,1:) => data_in
        !$omp target teams loop collapse(3) if(on_device)
        do k = 1, n3
          do j = 1, n2
            do i = 1, n1
              data_out(i,j,k,1) = in_r8(i,j,k)
            enddo
          enddo
        enddo
      class default
        call mpp_error(FATAL, "The copy of "//trim(field_name)//&
          " was not allocated to the correct type (r8_kind). This shouldn't have happened")
      end select
    type is (real(kind=r4_kind))
      allocate(real(kind=r4_kind) :: data_out(1:size(data_in,1), 1:size(data_in,2), 1:size(data_in,3), 1))
      select type (data_out)
      type is (real(kind=r4_kind))
        if (on_device) call device_alloc_r4_4d(data_out)
        in_r4(1:,1:,1:) => data_in
        !$omp target teams loop collapse(3) if(on_device)
        do k = 1, n3
          do j = 1, n2
            do i = 1, n1
              data_out(i,j,k,1) = in_r4(i,j,k)
            enddo
          enddo
        enddo
      class default
        call mpp_error(FATAL, "The copy of "//trim(field_name)//&
          " was not allocated to the correct type (r4_kind). This shouldn't have happened")
      end select
    class default
      call mpp_error(FATAL, "The data for "//trim(field_name)//&
        &" is not a valid type. Currently only r4 and r8 are supported")
    end select
  end subroutine copy_3d_to_4d

END MODULE diag_manager_mod
!> @}
! close documentation grouping
