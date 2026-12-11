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

program test_time_interp_with_interp

  use constants_mod, only: DEG_TO_RAD

  use fms_mod, only: fms_init, fms_end

  use horiz_interp_mod, only: horiz_interp_type, horiz_interp_new, horiz_interp_init

  use mpp_mod, only: input_nml_file, mpp_pe, mpp_root_pe, mpp_npes, mpp_error, FATAL
  use mpp_domains_mod, only: mpp_define_layout, mpp_define_domains, domain2d, mpp_get_compute_domain

  use time_interp_external2_mod, only: init_external_field, time_interp_external_init, time_interp_external

  use time_manager_mod, only: JULIAN, time_type, set_date, set_calendar_type, time_manager_init
  use platform_mod, only: r4_kind, r8_kind

  implicit none

  integer, parameter :: rkind = TEST_FMS_KIND_

  integer, parameter :: ntime = 3
  integer, parameter :: nlon_model = 90
  integer, parameter :: nlat_model = 46
  integer, parameter :: nlon_file = nlon_model / 2
  integer, parameter :: nlat_file = nlat_model / 2

  !time_interp data file (created by test_time_interp_external_create_input)
  character(len=128) :: filename='INPUT/aerosol2.climatology.nc'
  character(len=128) :: fieldname='so4_anthro'

  !grid
  real(TEST_FMS_KIND_), allocatable :: lon_model(:,:), lat_model(:,:)
  real(TEST_FMS_KIND_), allocatable :: lon_file(:,:), lat_file(:,:)

  !horiz_interp
  type(horiz_interp_type) :: interp

  !domain
  integer :: isc, iec, jsc, jec
  type(domain2d) :: domain_model
  integer :: layout(2), global_indices(4)

  !time
  type(time_type) :: time
  integer :: test_times(ntime-1) = (/1,3/)

  !time_interp_external
  integer :: field_id
  real(TEST_FMS_KIND_), allocatable :: data_out(:,:)
  real(TEST_FMS_KIND_), allocatable :: data_file(:,:)
  real(TEST_FMS_KIND_), allocatable :: answers(:,:)

  !counter
  integer :: i, j, ii, jj

  !initialize fms
  call fms_init()
  call time_interp_external_init()
  call time_manager_init()
  call horiz_interp_init()

  !set up domain_model
  global_indices = (/1, nlon_model, 1, nlat_model/)
  call mpp_define_layout(global_indices, mpp_npes(), layout)
  call mpp_define_domains(global_indices, layout, domain_model)
  call mpp_get_compute_domain(domain_model, isc, iec, jsc, jec)

  !allocate arrays
  allocate(lon_model(isc:iec+1, jsc:jec+1), lat_model(isc:iec+1, jsc:jec+1))
  allocate(lon_file(nlon_file+1, nlat_file+1), lat_file(nlon_file+1, nlat_file+1))
  allocate(data_out(isc:iec, jsc:jec))
  allocate(data_file(nlon_file, nlat_file))
  allocate(answers(isc:iec, jsc:jec))

  !set model coordintes
  do j=jsc, jec+1
    do i=isc, iec+1
      lon_model(i,j) = real(i-1, rkind) * DEG_TO_RAD
      lat_model(i,j) = real(j-1, rkind) * DEG_TO_RAD
    end do
  end do

  !set file coordinates
  do j=1, nlat_file+1
    do i=1, nlon_file+1
      lon_file(i,j) = real(2*(i-1), rkind)
      lat_file(i,j) = real(2*(j-1), rkind)
    end do
  end do

  data_out = 0.0_rkind

  !set file data
  do j=1, nlat_file
    do i=1, nlon_file
      data_file(i,j) = real(i*nlon_file + j, rkind)
    end do
  end do

  !answers
  do j=jsc, jec
    jj = (j+1)/2
    do i=isc, iec
      ii = (i+1)/2
      answers(i,j) = data_file(ii,jj)
    end do
  end do

  lon_file = lon_file * DEG_TO_RAD
  lat_file = lat_file * DEG_TO_RAD

  !set time
  call set_calendar_type(JULIAN)

  !get interp
  call horiz_interp_new(interp, lon_file, lat_file, lon_model, lat_model, &
    interp_method="conservative", is_latlon_in=.false., is_latlon_out=.false.)

  !initialize field
  field_id = init_external_field(filename, fieldname, domain=domain_model, override=.true.)

  do i=1, ntime-1
    time = set_date(1800, 1, test_times(i), 0, 0, 0)
    !time interpolate
    call time_interp_external(field_id, time, data_out, horz_interp=interp)
    ! check answers
    if(.not.all(i*1000 + answers == data_out)) then
      call mpp_error(FATAL, "time_interp error with conservative horizontal interpolation")
    end if
  end do

  deallocate(lon_model)
  deallocate(lon_file)
  deallocate(data_out)
  deallocate(data_file)
  deallocate(answers)

  call fms_end()

end program test_time_interp_with_interp
