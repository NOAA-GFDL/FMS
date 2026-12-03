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
!> @author Jessica Liptak
!> @brief run mpp_domains tests on arrays of integers and real numbers
!! using different layouts and data precision
!> @note This test calls extensions of the routine test_halo_upate in test_mpp_domains.
program test_mpp_update_domains

  use test_mpp_update_domains_real, only : test_halo_update_r8, test_halo_update_r4
  use test_mpp_update_domains_real, only : test_subset_update_r8, test_subset_update_r4
  use test_mpp_update_domains_real, only : test_fold_overlap_widths
  use test_mpp_update_domains_real, only : test_fold_group_updates
  use test_mpp_update_domains_real, only : test_fold_group_directional_updates
  use test_mpp_update_domains_real, only : test_fold_group_dgrid_rejection
  use test_mpp_update_domains_real, only : test_lower_fold_faces
  use test_mpp_update_domains_real, only : test_negative_fold_origins
  use test_mpp_update_domains_real, only : test_lower_fold_vector_faces
  use test_mpp_update_domains_int , only : test_halo_update_i8, test_halo_update_i4
  use test_mpp_update_domains_int, only : test_subset_update_i8, test_subset_update_i4
  use mpp_mod, only : mpp_init, mpp_pe, mpp_npes, mpp_root_pe
  use mpp_mod, only : mpp_set_stack_size
  use mpp_mod, only : mpp_init_test_requests_allocated
  use mpp_domains_mod, only : MPP_DOMAIN_TIME, mpp_domains_set_stack_size
  use mpp_domains_mod, only : mpp_domains_init, mpp_domains_exit
  use platform_mod

  implicit none

  integer :: ierr
  integer :: stackmax=10000000
  character(len=16) :: fold
  !> Initialize mpp and mpp IO modules
  call mpp_init(test_level=mpp_init_test_requests_allocated)
  call mpp_domains_init(MPP_DOMAIN_TIME)
  call mpp_domains_set_stack_size(stackmax)
  if(command_argument_count() > 0) then
    call get_command_argument(1, fold)
    call test_fold_group_dgrid_rejection(trim(fold))
    call mpp_domains_exit()
    call MPI_FINALIZE(ierr)
    stop
  endif
  !> run the tests
  !> run the tests
  if (mpp_pe() == mpp_root_pe()) &
    print *, '--------------------> Calling real test_halo_update <-------------------'

  call test_halo_update_r4( 'Simple' ) !includes global field, global sum tests
  call test_halo_update_r4( 'Cyclic' )
  call test_halo_update_r4( 'Folded-north' ) !includes vector field test
  call test_halo_update_r4( 'Folded-south' )
  call test_halo_update_r4( 'Folded-west' )
  call test_halo_update_r4( 'Folded-east' )
  call test_halo_update_r4( 'Masked' ) !includes vector field test
  call test_halo_update_r4( 'Folded xy_halo' ) !
  call test_halo_update_r4( 'Simple symmetry' ) !includes global field, global sum tests
  call test_halo_update_r4( 'Cyclic symmetry' )
  call test_halo_update_r4( 'Folded-north symmetry' ) !includes vector field test
  call test_halo_update_r4( 'Folded-south symmetry' ) !includes vector field test
  call test_halo_update_r4( 'Folded-west symmetry' ) !includes vector field test
  call test_halo_update_r4( 'Folded-east symmetry' ) !includes vector field test

  call test_halo_update_r8( 'Simple' ) !includes global field, global sum tests
  call test_halo_update_r8( 'Cyclic' )
  call test_halo_update_r8( 'Folded-north' ) !includes vector field test
  call test_halo_update_r8( 'Folded-south' )
  call test_halo_update_r8( 'Folded-west' )
  call test_halo_update_r8( 'Folded-east' )
  call test_halo_update_r8( 'Masked' ) !includes vector field test
  call test_halo_update_r8( 'Folded xy_halo' ) !
  call test_halo_update_r8( 'Simple symmetry' ) !includes global field, global sum tests
  call test_halo_update_r8( 'Cyclic symmetry' )
  call test_halo_update_r8( 'Folded-north symmetry' ) !includes vector field test
  call test_halo_update_r8( 'Folded-south symmetry' ) !includes vector field test
  call test_halo_update_r8( 'Folded-west symmetry' ) !includes vector field test
  call test_halo_update_r8( 'Folded-east symmetry' ) !includes vector field test
  call test_fold_overlap_widths()
  call test_lower_fold_faces()
  call test_negative_fold_origins()
  call test_lower_fold_vector_faces()
  call test_fold_group_updates()
  call test_fold_group_directional_updates()
  if (mpp_pe() == mpp_root_pe()) &
    print *, '--------------------> Calling integer test_halo_update <-------------------'
  !> @note mpp_update_domains vector interfaces are not defined for integer data types
  call test_halo_update_i4( 'Simple' ) !includes global field, global sum tests
  call test_halo_update_i4( 'Cyclic' )
  call test_halo_update_i4( 'Simple symmetry' ) !includes global field, global sum tests
  call test_halo_update_i4( 'Cyclic symmetry' )
  call test_halo_update_i8( 'Simple' ) !includes global field, global sum tests
  call test_halo_update_i8( 'Cyclic' )
  call test_halo_update_i8( 'Simple symmetry' ) !includes global field, global sum tests
  call test_halo_update_i8( 'Cyclic symmetry' )
  ! pe subset test
  !> @todo resolve issue. This test triggers an error in mpp_clock_begin called by mpp_update_domains
  !! cannot change pelist context of a clock.
  if (mpp_npes() .GE. 16) then
    if (mpp_pe() == mpp_root_pe()) &
      print *, '--------------------> Calling test_subset_update <-------------------'
    call test_subset_update_r8
    call test_subset_update_r4
    call test_subset_update_i8
    call test_subset_update_i4
  endif
  call mpp_domains_exit()
  !> Finalize mpp
  call MPI_FINALIZE(ierr)
end program test_mpp_update_domains
