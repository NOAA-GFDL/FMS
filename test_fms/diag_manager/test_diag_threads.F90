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

!> @brief Tests send_data of full fields from several host OpenMP threads, in the old diag_manager.
!!
!! Every thread of a parallel region posts the same whole field, so that the threads update the same output
!! buffer and its counts, which send_data has to serialize. The data are integers and the output is
!! a time mean, so that nthreads identical posts give exactly the same mean as one post.
!! test_diag_threads.sh runs it with one thread and with several and checks that the output files are
!! identical. The fields cover the three branches of the update of a time mean that are for fields that are
!! not windows: a logical mask with a missing value, no mask with a missing value, and no mask and no missing value.
!! Without OpenMP the region has one thread, and the test only checks that the posts work.
program test_diag_threads
  use fms_mod,          only: fms_init, fms_end, check_nml_error
  use mpp_mod,          only: input_nml_file, mpp_pe, mpp_root_pe
  use mpp_domains_mod,  only: domain2d, mpp_define_domains, mpp_get_compute_domain, mpp_get_data_domain
  use diag_manager_mod, only: diag_manager_init, diag_manager_end, diag_axis_init, register_diag_field, &
                              send_data, diag_manager_set_time_end, diag_send_complete
  use time_manager_mod, only: time_type, set_calendar_type, set_date, set_time, JULIAN, operator(+)
  use platform_mod,     only: r8_kind
!$ use omp_lib,         only: omp_get_num_threads

  implicit none

  integer, parameter :: nx = 40       !< Number of x points
  integer, parameter :: ny = 30       !< Number of y points
  integer, parameter :: nz = 3        !< Number of z points
  integer, parameter :: halo = 2      !< Halo size
  integer, parameter :: nsteps = 48   !< Number of time steps
  real(r8_kind), parameter :: missing = 1.0e20_r8_kind !< The missing value

  type(domain2d)  :: Domain           !< The domain of the data
  type(time_type) :: Time             !< The model time
  type(time_type) :: Time_step        !< The time step
  integer :: isc, iec, jsc, jec       !< Compute domain
  integer :: isd, ied, jsd, jed       !< Data domain
  integer :: id_x, id_y, id_z         !< Axis ids
  integer :: id_a3, id_b3, id_c2      !< Field ids
  real(r8_kind), allocatable :: a3(:,:,:)   !< Data with a logical mask and a missing value
  real(r8_kind), allocatable :: b3(:,:,:)   !< Data with a missing value and no mask
  real(r8_kind), allocatable :: c2(:,:)     !< Data with no missing value and no mask
  logical, allocatable :: amask(:,:,:)      !< The logical mask of a3
  real(r8_kind) :: x(nx), y(ny), z(nz) !< Axis data
  logical :: used             !< Return value of send_data
  integer :: nthreads = 1     !< Number of threads that post
  integer :: nobserved = 1    !< Number of threads that posted
  integer :: i, j, k, n, io, ierr

  namelist /test_diag_threads_nml/ nthreads

  call fms_init
  read (input_nml_file, test_diag_threads_nml, iostat=io)
  ierr = check_nml_error(io, 'test_diag_threads_nml')
  call set_calendar_type(JULIAN)
  call diag_manager_init

  call mpp_define_domains((/1, nx, 1, ny/), (/1, 1/), Domain, xhalo=halo, yhalo=halo, name='test')
  call mpp_get_compute_domain(Domain, isc, iec, jsc, jec)
  call mpp_get_data_domain(Domain, isd, ied, jsd, jed)

  do i = 1, nx ; x(i) = real(i, r8_kind) ; enddo
  do j = 1, ny ; y(j) = real(j, r8_kind) ; enddo
  do k = 1, nz ; z(k) = real(k, r8_kind) ; enddo
  id_x = diag_axis_init('x', x, 'degrees_E', 'X', 'x', Domain2=Domain)
  id_y = diag_axis_init('y', y, 'degrees_N', 'Y', 'y', Domain2=Domain)
  id_z = diag_axis_init('z', z, 'm', 'Z', 'z')

  Time = set_date(2, 1, 1, 0, 0, 0)
  Time_step = set_time(3600, 0)
  call diag_manager_set_time_end(set_date(2, 1, 3, 0, 0, 0))

  id_a3 = register_diag_field('test_mod', 'a3', (/id_x, id_y, id_z/), Time, 'a3', 'none', missing_value=missing)
  id_b3 = register_diag_field('test_mod', 'b3', (/id_x, id_y, id_z/), Time, 'b3', 'none', missing_value=missing)
  id_c2 = register_diag_field('test_mod', 'c2', (/id_x, id_y/), Time, 'c2', 'none')

  allocate(a3(isd:ied, jsd:jed, nz), b3(isd:ied, jsd:jed, nz), amask(isd:ied, jsd:jed, nz))
  allocate(c2(isd:ied, jsd:jed))

  ! Land in a block and in all halos
  amask(:,:,:) = .false.
  amask(isc:iec, jsc:jec, :) = .true.
  amask(isc+10:isc+14, jsc+5:jsc+9, :) = .false.

  do n = 1, nsteps
    Time = Time + Time_step

    do k = 1, nz ; do j = jsd, jed ; do i = isd, ied
      a3(i,j,k) = real(mod(7*i + 3*j + k + n, 23), r8_kind)
      b3(i,j,k) = real(mod(5*i + 11*j + 2*k + 3*n, 19), r8_kind) - 9.0_r8_kind
    enddo ; enddo ; enddo
    do j = jsd, jed ; do i = isd, ied
      c2(i,j) = real(mod(i*j + n, 17), r8_kind)
    enddo ; enddo

    !$omp parallel num_threads(nthreads) private(used)
    !$omp master
    !$ nobserved = omp_get_num_threads()
    !$omp end master
    used = send_data(id_a3, a3, Time, is_in=isc-isd+1, js_in=jsc-jsd+1, ks_in=1, ie_in=iec-isd+1, &
                     je_in=jec-jsd+1, ke_in=nz, mask=amask)
    used = send_data(id_b3, b3, Time, is_in=isc-isd+1, js_in=jsc-jsd+1, ks_in=1, ie_in=iec-isd+1, &
                     je_in=jec-jsd+1, ke_in=nz)
    used = send_data(id_c2, c2, Time, is_in=isc-isd+1, ie_in=iec-isd+1, js_in=jsc-jsd+1, je_in=jec-jsd+1)
    !$omp end parallel
    call diag_send_complete(Time_step)
  enddo

  if (mpp_pe() == mpp_root_pe()) print '(a,i0,a,i0)', 'threads requested: ', nthreads, ', in the region: ', nobserved
  call diag_manager_end(Time)
  call fms_end
end program test_diag_threads
