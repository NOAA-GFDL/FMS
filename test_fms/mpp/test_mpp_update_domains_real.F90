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
!> @file
!> @brief Test mpp_update_domains on arrays of real numbers using different layouts and data precision
!!
!> @author Jessica Liptak
!!
!> @note This test is an extension of the routine test_halo_upate in test_mpp_domains.

module test_mpp_update_domains_real

  use compare_data_checksums, only : compare_checksums
  use fill_halo
  use mpp_mod, only : FATAL, WARNING, MPP_DEBUG, NOTE, MPP_CLOCK_SYNC,MPP_CLOCK_DETAILED
  use mpp_mod, only : mpp_pe, mpp_npes, mpp_root_pe, mpp_error
  use mpp_mod, only : mpp_clock_id, mpp_clock_begin, mpp_clock_end, mpp_sync
  use mpp_mod, only : mpp_declare_pelist, mpp_set_current_pelist, mpp_set_stack_size
  use mpp_mod, only : mpp_broadcast, mpp_transmit, mpp_sum, mpp_max, mpp_chksum, ALL_PES
  use mpp_mod, only : mpp_gather, mpp_sync_self
  use mpp_domains_mod, only : GLOBAL_DATA_DOMAIN, BITWISE_EXACT_SUM, BGRID_NE, CGRID_NE, DGRID_NE, AGRID
  use mpp_domains_mod, only : FOLD_SOUTH_EDGE, FOLD_NORTH_EDGE, FOLD_WEST_EDGE, FOLD_EAST_EDGE
  use mpp_domains_mod, only : MPP_DOMAIN_TIME, CYCLIC_GLOBAL_DOMAIN, NUPDATE,EUPDATE,SUPDATE, XUPDATE, YUPDATE
  use mpp_domains_mod, only : EDGEUPDATE, SCALAR_PAIR
  use mpp_domains_mod, only : WUPDATE
  use mpp_domains_mod, only : domain1D, domain2D, DomainCommunicator2D, BITWISE_EFP_SUM
  use mpp_domains_mod, only : mpp_get_compute_domain, mpp_get_data_domain
  use mpp_domains_mod, only : mpp_global_field, mpp_global_sum, mpp_global_max, mpp_global_min
  use mpp_domains_mod, only : mpp_broadcast_domain
  use mpp_domains_mod, only : mpp_update_domains, mpp_check_field, mpp_redistribute, mpp_get_memory_domain
  use mpp_domains_mod, only : mpp_define_layout, mpp_define_domains, mpp_modify_domain
  use mpp_domains_mod, only : mpp_get_neighbor_pe, mpp_define_mosaic, mpp_nullify_domain_list
  use mpp_domains_mod, only : NORTH, NORTH_EAST, EAST, SOUTH_EAST, CORNER, CENTER
  use mpp_domains_mod, only : SOUTH, SOUTH_WEST, WEST, NORTH_WEST, mpp_define_mosaic_pelist
  use mpp_domains_mod, only : mpp_get_global_domain, ZERO, NINETY, MINUS_NINETY
  use mpp_domains_mod, only : mpp_deallocate_domain
  use mpp_domains_mod, only : mpp_group_update_type, mpp_create_group_update, mpp_clear_group_update
  use mpp_domains_mod, only : mpp_do_group_update, mpp_start_group_update, mpp_complete_group_update
  use mpp_domains_mod, only : mpp_start_update_domains, mpp_complete_update_domains
  use platform_mod

  implicit none
  private
  integer :: id
  integer :: nx=64, ny=64, nz=10, stackmax=10000000
  integer :: i, j, k, n
  integer :: layout(2)
  integer :: mpes = 0
  integer :: whalo = 2, ehalo = 2, shalo = 2, nhalo = 2
  integer :: x_cyclic_offset = 3   ! to be used in test_cyclic_offset
  integer :: y_cyclic_offset = -4  ! to be used in test_cyclic_offset
  character(len=32) :: warn_level = "fatal"
  integer :: wide_halo_x = 0, wide_halo_y = 0
  integer :: nx_cubic = 0, ny_cubic = 0
  integer :: ensemble_size = 1
  integer :: layout_cubic(2) = (/0,0/)
  integer :: layout_tripolar(2) = (/0,0/)
  integer :: layout_ensemble(2) = (/0,0/)
  public :: test_halo_update_r8, test_halo_update_r4, test_subset_update_r8, test_subset_update_r4
  public :: test_fold_overlap_widths
  public :: test_fold_group_updates
  public :: test_fold_group_directional_updates
  public :: test_fold_group_dgrid_rejection
  public :: test_lower_fold_faces
  public :: test_negative_fold_origins
  public :: test_lower_fold_vector_faces

  contains

  subroutine test_lower_fold_vector_faces()
    integer, parameter :: xlo=7, xhi=22, ylo=-5, yhi=6
    integer, parameter :: grids(2) = (/BGRID_NE,CGRID_NE/)
    real(kind=r8_kind), parameter :: unset=-9999, zero=0
    type(domain2D) :: domain
    type(mpp_group_update_type) :: group
    real(kind=r8_kind), allocatable :: fieldx(:,:), fieldy(:,:), initialx(:,:), initialy(:,:)
    real(kind=r8_kind) :: expected, actual
    integer :: fold, grid, mode, width, component, depth, update_id, xflags, yflags, test_layout(2)
    integer :: is, ie, js, je, isd, ied, jsd, jed, ci, ce, cj, cje, ii, jj, source_i, source_j
    integer :: line, first, last, tangent_lo, tangent_hi, tangent, mirror, source_t, source_n, sign
    logical :: normal_face, tangent_face

    call mpp_define_layout((/xlo,xhi,ylo,yhi/), mpp_npes(), test_layout)
    do fold=1,2
      xflags = CYCLIC_GLOBAL_DOMAIN; yflags = FOLD_SOUTH_EDGE
      if(fold == 2) then
        xflags = FOLD_WEST_EDGE; yflags = CYCLIC_GLOBAL_DOMAIN
      endif
      call mpp_define_domains((/xlo,xhi,ylo,yhi/), test_layout, domain, xhalo=2, yhalo=2, &
           xflags=xflags, yflags=yflags, symmetry=.false., name='nonzero lower vector faces')
      call mpp_get_compute_domain(domain, is, ie, js, je)
      call mpp_get_memory_domain(domain, isd, ied, jsd, jed)
      allocate(fieldx(isd:ied,jsd:jed), fieldy(isd:ied,jsd:jed))
      allocate(initialx(isd:ied,jsd:jed), initialy(isd:ied,jsd:jed))
      line = ylo-1; tangent_lo = xlo; tangent_hi = xhi
      first = is; last = ie
      if(fold == 2) then
        line = xlo-1; tangent_lo = ylo; tangent_hi = yhi
        first = js; last = je
      endif
      do grid=1,size(grids)
        do width=1,2
          do mode=1,4
            fieldx = unset; fieldy = unset
            do jj=js,je
              do ii=is,ie
                fieldx(ii,jj) = 1000*ii+jj
                fieldy(ii,jj) = 100000+1000*ii+jj
              enddo
            enddo
            ! Supply independent, nonzero NE faces; leave their redundant half inconsistent.
            if(fold == 1 .AND. js == ylo) then
              do ii=is,ie
                fieldy(ii,line) = 100000+1000*ii+line
                if(grids(grid) == BGRID_NE) fieldx(ii,line) = 1000*ii+line
              enddo
            else if(fold == 2 .AND. is == xlo) then
              do jj=js,je
                fieldx(line,jj) = 1000*line+jj
                if(grids(grid) == BGRID_NE) fieldy(line,jj) = 100000+1000*line+jj
              enddo
            endif
            initialx = fieldx; initialy = fieldy
            select case(mode)
            case(1)
              call mpp_update_domains(fieldx, fieldy, domain, gridtype=grids(grid), &
                   whalo=width, ehalo=width, shalo=width, nhalo=width)
            case(2)
              update_id = mpp_start_update_domains(fieldx, fieldy, domain, gridtype=grids(grid), &
                   whalo=width, ehalo=width, shalo=width, nhalo=width)
              call mpp_complete_update_domains(update_id, fieldx, fieldy, domain, gridtype=grids(grid), &
                   whalo=width, ehalo=width, shalo=width, nhalo=width)
            case(3,4)
              call mpp_create_group_update(group, fieldx, fieldy, domain, gridtype=grids(grid), &
                   whalo=width, ehalo=width, shalo=width, nhalo=width)
              if(mode == 3) then
                call mpp_do_group_update(group, domain, zero)
              else
                call mpp_start_group_update(group, domain, zero)
                call mpp_complete_group_update(group, domain, zero)
              endif
              call mpp_clear_group_update(group)
            end select
            if(grids(grid) == BGRID_NE) then
              call mpp_get_compute_domain(domain, ci, ce, cj, cje, position=CORNER)
              do jj=jsd,jed
                do ii=isd,ied
                  if(ii < ci-width .OR. ii > ce+width .OR. jj < cj-width .OR. jj > cje+width) then
                    if(fieldx(ii,jj) /= initialx(ii,jj) .OR. fieldy(ii,jj) /= initialy(ii,jj)) &
                      call mpp_error(FATAL, 'test_lower_fold_vector_faces: update changed an excluded halo')
                  endif
                enddo
              enddo
            endif
            do component=1,2
              normal_face = grids(grid) == BGRID_NE .OR. component == 3-fold
              tangent_face = grids(grid) == BGRID_NE .OR. .NOT. normal_face
              mirror = tangent_lo+tangent_hi
              if(tangent_face) mirror = mirror-1
              do depth=0,width-1
                do tangent=max(first,tangent_lo),min(last,tangent_hi-1)
                  ii = tangent; jj = line-depth
                  if(fold == 2) then
                    ii = line-depth; jj = tangent
                  endif
                  if(ii < is-width .OR. ii > ie+width .OR. jj < js-width .OR. jj > je+width) cycle
                  source_n = line+depth; source_t = mirror-tangent; sign = -1
                  if(.NOT. normal_face) source_n = source_n+1
                  if(depth == 0 .AND. normal_face) then
                    source_t = tangent; sign = 1
                    if(tangent > mirror-tangent) then
                      source_t = mirror-tangent; sign = -1
                    endif
                    if(grids(grid) == BGRID_NE .AND. tangent == mirror-tangent) sign = 0
                  endif
                  source_i = source_t; source_j = source_n
                  if(fold == 2) then
                    source_i = source_n; source_j = source_t
                  endif
                  expected = sign*(100000*(component-1)+1000*source_i+source_j)
                  actual = fieldx(ii,jj)
                  if(component == 2) actual = fieldy(ii,jj)
                  if(actual /= expected) then
                    write(*,*) 'lower vector fold, grid, width, mode, component, i, j, actual, expected:', &
                         fold, grid, width, mode, component, ii, jj, actual, expected
                    call mpp_error(FATAL, 'test_lower_fold_vector_faces: incorrect signed face or ghost')
                  endif
                enddo
              enddo
            enddo
          enddo
        enddo
      enddo
      deallocate(fieldx, fieldy, initialx, initialy)
      call mpp_deallocate_domain(domain)
    enddo
  end subroutine test_lower_fold_vector_faces

  subroutine test_negative_fold_origins()
    integer, parameter :: tangent_lo=-20, tangent_hi=-5
    integer, parameter :: edges(3) = (/FOLD_SOUTH_EDGE,FOLD_EAST_EDGE,FOLD_WEST_EDGE/)
    real(kind=r8_kind), parameter :: unset=-9999
    type(domain2D) :: domain
    real(kind=r8_kind), allocatable :: field(:,:)
    real(kind=r8_kind) :: expected
    integer :: bounds(4), test_layout(2), fold, shift, stagger, position, width, xflags, yflags
    integer :: is, ie, js, je, isd, ied, jsd, jed, ii, jj, line, first, last, tangent, source

    do fold=1,3
      bounds = (/tangent_lo,tangent_hi,1,12/)
      xflags = CYCLIC_GLOBAL_DOMAIN; yflags = edges(fold)
      if(fold > 1) then
        bounds = (/1,12,tangent_lo,tangent_hi/)
        xflags = edges(fold); yflags = CYCLIC_GLOBAL_DOMAIN
      endif
      call mpp_define_layout(bounds, mpp_npes(), test_layout)
      do shift=0,1
        call mpp_define_domains(bounds, test_layout, domain, xhalo=2, yhalo=2, &
             xflags=xflags, yflags=yflags, symmetry=shift == 1, name='negative fold origins')
        do stagger=0,1
          position = NORTH
          if(fold > 1) position = EAST
          if(stagger == 1) position = CORNER
          call mpp_get_compute_domain(domain, is, ie, js, je, position=position)
          call mpp_get_memory_domain(domain, isd, ied, jsd, jed, position=position)
          allocate(field(isd:ied,jsd:jed))
          line = shift
          if(fold == 2) line = 12+shift
          do width=1,2
            field = unset
            do jj=js,je
              do ii=is,ie
                field(ii,jj) = 1000*ii+jj
              enddo
            enddo
            if(fold == 1 .AND. js == 1 .AND. shift == 0) then
              do ii=is,ie
                field(ii,line) = 1000*ii+line
              enddo
            else if(fold == 3 .AND. is == 1 .AND. shift == 0) then
              do jj=js,je
                field(line,jj) = 1000*line+jj
              enddo
            endif
            call mpp_update_domains(field, domain, position=position, &
                 whalo=width, ehalo=width, shalo=width, nhalo=width)
            if(fold == 1) then
              if(line < js-width .OR. line > je+width) cycle
              first = max(is,tangent_lo); last = min(ie,tangent_hi-1)
            else
              if(line < is-width .OR. line > ie+width) cycle
              first = max(js,tangent_lo); last = min(je,tangent_hi-1)
            endif
            do tangent=first,last
              source = min(tangent,tangent_lo+tangent_hi-stagger+2*stagger*shift-tangent)
              ii = line; jj = tangent
              expected = 1000*line+source
              if(fold == 1) then
                ii = tangent; jj = line
                expected = 1000*source+line
              endif
              if(field(ii,jj) /= expected) then
                write(*,*) 'negative fold, shift, stagger, width, i, j, actual, expected:', &
                     fold, shift, stagger, width, ii, jj, field(ii,jj), expected
                call mpp_error(FATAL, 'test_negative_fold_origins: incorrect redundant face')
              endif
            enddo
          enddo
          deallocate(field)
        enddo
        call mpp_deallocate_domain(domain)
      enddo
    enddo
  end subroutine test_negative_fold_origins

  subroutine test_lower_fold_faces()
    integer, parameter :: xlo=7, xhi=22, ylo=-5, yhi=6
    real(kind=r8_kind), parameter :: unset=-9999
    type(domain2D) :: domain
    real(kind=r8_kind), allocatable :: field(:,:), initial(:,:)
    real(kind=r8_kind) :: expected
    integer :: fold, stagger, position, xflags, yflags, test_layout(2), width
    integer :: is, ie, js, je, isd, ied, jsd, jed, ii, jj, source_i, source_j, tangent

    call mpp_define_layout((/xlo,xhi,ylo,yhi/), mpp_npes(), test_layout)
    do fold = 1,2
      xflags = CYCLIC_GLOBAL_DOMAIN; yflags = FOLD_SOUTH_EDGE
      if(fold == 2) then
        xflags = FOLD_WEST_EDGE; yflags = CYCLIC_GLOBAL_DOMAIN
      endif
      call mpp_define_domains((/xlo,xhi,ylo,yhi/), test_layout, domain, &
           whalo=2, ehalo=2, shalo=2, nhalo=2, xflags=xflags, yflags=yflags, &
           symmetry=.false., name='lower fold NE faces')
      do stagger = 0,1
        position = NORTH
        if(fold == 2) position = EAST
        if(stagger == 1) position = CORNER
        call mpp_get_compute_domain(domain, is, ie, js, je, position=position)
        call mpp_get_memory_domain(domain, isd, ied, jsd, jed, position=position)
        allocate(field(isd:ied,jsd:jed), initial(isd:ied,jsd:jed))
        initial = unset
        do jj = js,je
          do ii = is,ie
            initial(ii,jj) = 1000*ii+jj
          enddo
        enddo
        ! NE faces on a lower fold lie in the first halo and are supplied by the caller.
        if(fold == 1 .AND. js == ylo) then
          do ii = isd,ied
            tangent = xlo-stagger+modulo(ii-xlo+stagger,xhi-xlo+1)
            tangent = min(tangent,xlo+xhi-stagger-tangent)
            initial(ii,ylo-1) = 1000*tangent+ylo-1
          enddo
        else if(fold == 2 .AND. is == xlo) then
          do jj = jsd,jed
            tangent = ylo-stagger+modulo(jj-ylo+stagger,yhi-ylo+1)
            tangent = min(tangent,ylo+yhi-stagger-tangent)
            initial(xlo-1,jj) = 1000*(xlo-1)+tangent
          enddo
        endif
        do width = 1,2
          field = initial
          call mpp_update_domains(field, domain, position=position, &
                                  whalo=width, ehalo=width, shalo=width, nhalo=width)
          do jj = jsd,jed
            do ii = isd,ied
              expected = initial(ii,jj)
              if(ii >= is-width .AND. ii <= ie+width .AND. jj >= js-width .AND. jj <= je+width) then
                source_i = ii; source_j = jj
                if(fold == 1) then
                  if(source_j < ylo) then
                    source_i = xlo+xhi-stagger-source_i
                    source_j = 2*(ylo-1)-source_j
                  endif
                  source_i = xlo+modulo(source_i-xlo,xhi-xlo+1)
                  if(source_j == ylo-1) then
                    tangent = xlo-stagger+modulo(source_i-xlo+stagger,xhi-xlo+1)
                    source_i = min(tangent,xlo+xhi-stagger-tangent)
                  endif
                else
                  if(source_i < xlo) then
                    source_i = 2*(xlo-1)-source_i
                    source_j = ylo+yhi-stagger-source_j
                  endif
                  source_j = ylo+modulo(source_j-ylo,yhi-ylo+1)
                  if(source_i == xlo-1) then
                    tangent = ylo-stagger+modulo(source_j-ylo+stagger,yhi-ylo+1)
                    source_j = min(tangent,ylo+yhi-stagger-tangent)
                  endif
                endif
                expected = unset
                if(source_i >= xlo-1 .AND. source_i <= xhi .AND. &
                   source_j >= ylo-1 .AND. source_j <= yhi) expected = 1000*source_i+source_j
              endif
              if(field(ii,jj) /= expected) then
                write(*,*) 'lower fold, stagger, width, i, j, actual, expected:', &
                            fold, stagger, width, ii, jj, field(ii,jj), expected
                call mpp_error(FATAL, 'test_lower_fold_faces: incorrect NE face halo')
              endif
            enddo
          enddo
        enddo
        deallocate(field, initial)
      enddo
      call mpp_deallocate_domain(domain)
    enddo
  end subroutine test_lower_fold_faces

  subroutine test_fold_group_updates()
    integer, parameter :: edges(4) = (/FOLD_NORTH_EDGE, FOLD_SOUTH_EDGE, FOLD_EAST_EDGE, FOLD_WEST_EDGE/)
    integer, parameter :: grids(2) = (/BGRID_NE,CGRID_NE/)
    real(kind=r8_kind), parameter :: zero=0
    type(domain2D) :: domain
    type(mpp_group_update_type) :: group
    real(kind=r8_kind), allocatable :: scalar(:,:,:), scalar_expected(:,:,:)
    real(kind=r8_kind), allocatable :: x(:,:,:), y(:,:,:), expected_x(:,:,:), expected_y(:,:,:)
    real(kind=r8_kind), allocatable :: permuted_x(:,:,:), permuted_y(:,:,:)
    real(kind=r8_kind), allocatable :: permuted_expected_x(:,:,:), permuted_expected_y(:,:,:)
    integer :: fold, symmetry_case, grid, indices, mode, xflags, yflags, test_layout(2), xpos, ypos, update_id
    integer :: bounds(4)
    integer :: is, ie, js, je, isx, iex, jsx, jex, isy, iey, jsy, jey, ii, jj, level

    call mpp_define_layout((/1,16,1,12/), mpp_npes(), test_layout)
    do symmetry_case = 0,1
      do fold = 1,4
        bounds = (/1,16,1,12/)
        if(fold > 1) bounds = (/7,22,-5,6/)
        xflags = CYCLIC_GLOBAL_DOMAIN; yflags = edges(fold)
        if(fold > 2) then
          xflags = edges(fold); yflags = CYCLIC_GLOBAL_DOMAIN
        endif
        call mpp_define_domains(bounds, test_layout, domain, &
             whalo=2, ehalo=2, shalo=2, nhalo=2, xflags=xflags, yflags=yflags, &
             symmetry=symmetry_case == 1, name='fold group updates')
        call mpp_get_memory_domain(domain, is, ie, js, je)
        allocate(scalar(is:ie,js:je,2), scalar_expected(is:ie,js:je,2))
        scalar = zero
        call mpp_get_compute_domain(domain, is, ie, js, je)
        do level = 1,2
          do jj = js,je
            do ii = is,ie
              scalar(ii,jj,level) = 1000*ii+10*jj+level
            enddo
          enddo
        enddo
        scalar_expected = scalar
        call mpp_update_domains(scalar_expected, domain)
        call mpp_create_group_update(group, scalar, domain)
        call mpp_do_group_update(group, domain, zero)
        call compare_checksums(scalar, scalar_expected, 'fold scalar-only group')
        call mpp_clear_group_update(group)

        do grid = 1,size(grids)
          xpos = CORNER; ypos = CORNER
          if(grids(grid) == CGRID_NE) then
            xpos = EAST; ypos = NORTH
          endif
          call mpp_get_memory_domain(domain, isx, iex, jsx, jex, position=xpos)
          call mpp_get_memory_domain(domain, isy, iey, jsy, jey, position=ypos)
          allocate(x(isx:iex,jsx:jex,2), expected_x(isx:iex,jsx:jex,2))
          allocate(y(isy:iey,jsy:jey,2), expected_y(isy:iey,jsy:jey,2))
          allocate(permuted_x(2,isx:iex,jsx:jex), permuted_expected_x(2,isx:iex,jsx:jex))
          allocate(permuted_y(2,isy:iey,jsy:jey), permuted_expected_y(2,isy:iey,jsy:jey))
          do indices = 1,2
            call mpp_create_group_update(group, scalar, domain)
            if(indices == 1) then
              call mpp_create_group_update(group, x, y, domain, gridtype=grids(grid))
            else
              call mpp_create_group_update(group, permuted_x, permuted_y, domain, &
                                           gridtype=grids(grid), xdim=2, ydim=3)
            endif
            do mode = 1,2
              scalar = zero; x = zero; y = zero
              do level = 1,2
                do jj = js,je
                  do ii = is,ie
                    scalar(ii,jj,level) = 1000*ii+10*jj+level
                  enddo
                enddo
              enddo
              call mpp_get_compute_domain(domain, isx, iex, jsx, jex, position=xpos)
              call mpp_get_compute_domain(domain, isy, iey, jsy, jey, position=ypos)
              do level = 1,2
                do jj = jsx,jex
                  do ii = isx,iex
                    x(ii,jj,level) = 100*ii+10*jj+level
                  enddo
                enddo
                do jj = jsy,jey
                  do ii = isy,iey
                    y(ii,jj,level) = 100*ii-10*jj-level
                  enddo
                enddo
                permuted_x(level,:,:) = x(:,:,level)
                permuted_y(level,:,:) = y(:,:,level)
              enddo
              expected_x = x; expected_y = y
              call mpp_update_domains(expected_x, expected_y, domain, gridtype=grids(grid))
              if(indices == 1 .AND. mode == 1) then
                update_id = mpp_start_update_domains(x, y, domain, gridtype=grids(grid))
                call mpp_complete_update_domains(update_id, x, y, domain, gridtype=grids(grid))
                call compare_checksums(x, expected_x, 'fold nonblocking vector x')
                call compare_checksums(y, expected_y, 'fold nonblocking vector y')
                do level = 1,2
                  x(:,:,level) = permuted_x(level,:,:)
                  y(:,:,level) = permuted_y(level,:,:)
                enddo
              endif
              if(mode == 1) then
                call mpp_do_group_update(group, domain, zero)
              else
                call mpp_start_group_update(group, domain, zero)
                call mpp_complete_group_update(group, domain, zero)
              endif
              call compare_checksums(scalar, scalar_expected, 'fold mixed scalar group')
              if(indices == 1) then
                call compare_checksums(x, expected_x, 'fold vector group x')
                call compare_checksums(y, expected_y, 'fold vector group y')
              else
                do level = 1,2
                  permuted_expected_x(level,:,:) = expected_x(:,:,level)
                  permuted_expected_y(level,:,:) = expected_y(:,:,level)
                enddo
                call compare_checksums(permuted_x, permuted_expected_x, 'fold permuted vector group x')
                call compare_checksums(permuted_y, permuted_expected_y, 'fold permuted vector group y')
              endif
            enddo
            call mpp_clear_group_update(group)
          enddo
          deallocate(x, y, expected_x, expected_y, permuted_x, permuted_y, permuted_expected_x, permuted_expected_y)
        enddo
        deallocate(scalar, scalar_expected)
        call mpp_deallocate_domain(domain)
      enddo
    enddo
  end subroutine test_fold_group_updates

  subroutine test_fold_group_dgrid_rejection(fold)
    character(len=*), intent(in) :: fold
    type(domain2D) :: domain
    type(mpp_group_update_type) :: group
    real(kind=r8_kind), allocatable :: x(:,:), y(:,:)
    integer :: xflags, yflags, is, ie, js, je

    xflags = CYCLIC_GLOBAL_DOMAIN; yflags = FOLD_SOUTH_EDGE
    select case(fold)
    case('east')
      xflags = FOLD_EAST_EDGE; yflags = CYCLIC_GLOBAL_DOMAIN
    case('west')
      xflags = FOLD_WEST_EDGE; yflags = CYCLIC_GLOBAL_DOMAIN
    case('south')
    case default
      call mpp_error(FATAL, 'test_fold_group_dgrid_rejection: invalid fold')
    end select
    call mpp_define_domains((/1,16,1,12/), (/1,1/), domain, xhalo=2, yhalo=2, &
         xflags=xflags, yflags=yflags, symmetry=.false.)
    call mpp_get_memory_domain(domain, is, ie, js, je)
    allocate(x(is:ie,js:je), y(is:ie,js:je))
    call mpp_create_group_update(group, x, y, domain, gridtype=DGRID_NE)
    call mpp_clear_group_update(group)
    call mpp_deallocate_domain(domain)
  end subroutine test_fold_group_dgrid_rejection

  subroutine test_fold_group_directional_updates()
    integer, parameter :: xlo=7, xhi=22, ylo=-5, yhi=6
    integer, parameter :: grids(2) = (/BGRID_NE,CGRID_NE/)
    integer, parameter :: edges(3) = (/FOLD_SOUTH_EDGE,FOLD_EAST_EDGE,FOLD_WEST_EDGE/)
    integer, parameter :: requests(7) = &
         (/SUPDATE,WUPDATE,EUPDATE,NUPDATE,XUPDATE+YUPDATE,EDGEUPDATE,SUPDATE+EDGEUPDATE/)
    real(kind=r8_kind), parameter :: zero=0
    type(domain2D) :: domain
    type(mpp_group_update_type) :: group
    real(kind=r8_kind), allocatable :: x(:,:), y(:,:), expected_x(:,:), expected_y(:,:)
    real(kind=r8_kind), allocatable :: initial_x(:,:), initial_y(:,:)
    integer :: grid, mode, width, xflags, yflags, test_layout(2), xpos, ypos, fold, symmetry_case
    integer :: request, flags, update_id, component, is, ie, js, je, position
    integer :: isx, iex, jsx, jex, isy, iey, jsy, jey, ii, jj
    logical :: selected, west_on, east_on, south_on, north_on, edge_only
    real(kind=r8_kind) :: actual, initial

    call mpp_define_layout((/xlo,xhi,ylo,yhi/), mpp_npes(), test_layout)
    do fold=1,size(edges)
      do symmetry_case=0,1
        ! Exhaustive masks use self-exchange; distributed cases exercise the reported south-only update.
        if(mpp_npes() > 1 .AND. (fold /= 1 .OR. symmetry_case /= 0)) cycle
        xflags = CYCLIC_GLOBAL_DOMAIN; yflags = edges(fold)
        if(fold > 1) then
          xflags = edges(fold); yflags = CYCLIC_GLOBAL_DOMAIN
        endif
        call mpp_define_domains((/xlo,xhi,ylo,yhi/), test_layout, domain, &
             whalo=2, ehalo=2, shalo=2, nhalo=2, xflags=xflags, yflags=yflags, &
             symmetry=symmetry_case == 1, name='directional fold group updates')

        do grid=1,size(grids)
          xpos = CORNER; ypos = CORNER
          if(grids(grid) == CGRID_NE) then
            xpos = EAST; ypos = NORTH
          endif
          call mpp_get_memory_domain(domain, isx, iex, jsx, jex, position=xpos)
          call mpp_get_memory_domain(domain, isy, iey, jsy, jey, position=ypos)
          allocate(x(isx:iex,jsx:jex), expected_x(isx:iex,jsx:jex), initial_x(isx:iex,jsx:jex))
          allocate(y(isy:iey,jsy:jey), expected_y(isy:iey,jsy:jey), initial_y(isy:iey,jsy:jey))
          do jj=jsx,jex
            do ii=isx,iex
              x(ii,jj) = 1000*ii+jj
            enddo
          enddo
          do jj=jsy,jey
            do ii=isy,iey
              y(ii,jj) = 100000+1000*ii+jj
            enddo
          enddo
          initial_x = x; initial_y = y
          do request=1,size(requests)
            flags = requests(request)
            if(mpp_npes() > 1 .AND. flags /= SUPDATE .AND. flags /= SUPDATE+EDGEUPDATE) cycle
            edge_only = flags == EDGEUPDATE .OR. flags == SUPDATE+EDGEUPDATE
            west_on = BTEST(flags,WEST) .OR. flags == EDGEUPDATE
            east_on = BTEST(flags,EAST) .OR. flags == EDGEUPDATE
            south_on = BTEST(flags,SOUTH) .OR. flags == EDGEUPDATE
            north_on = BTEST(flags,NORTH) .OR. flags == EDGEUPDATE
            do width=0,1
              if(width == 0 .AND. (fold /= 1 .OR. symmetry_case /= 0)) cycle
              expected_x = initial_x; expected_y = initial_y
              call mpp_update_domains(expected_x, expected_y, domain, flags=flags, gridtype=grids(grid), &
                   whalo=width, ehalo=width, shalo=width, nhalo=1)
              do mode=1,3
                x = initial_x; y = initial_y
                if(mode == 1) then
                  update_id = mpp_start_update_domains(x, y, domain, flags=flags, gridtype=grids(grid), &
                       whalo=width, ehalo=width, shalo=width, nhalo=1)
                  call mpp_complete_update_domains(update_id, x, y, domain, flags=flags, gridtype=grids(grid), &
                       whalo=width, ehalo=width, shalo=width, nhalo=1)
                else
                  call mpp_create_group_update(group, x, y, domain, flags=flags, gridtype=grids(grid), &
                       whalo=width, ehalo=width, shalo=width, nhalo=1)
                  if(mode == 2) then
                    call mpp_do_group_update(group, domain, zero)
                  else
                    call mpp_start_group_update(group, domain, zero)
                    call mpp_complete_group_update(group, domain, zero)
                  endif
                  call mpp_clear_group_update(group)
                endif
                call compare_checksums(x, expected_x, 'directional fold group x')
                call compare_checksums(y, expected_y, 'directional fold group y')
                do component=1,2
                  position = xpos
                  if(component == 2) position = ypos
                  call mpp_get_compute_domain(domain, is, ie, js, je, position=position)
                  call mpp_get_memory_domain(domain, isx, iex, jsx, jex, position=position)
                  do jj=jsx,jex
                    do ii=isx,iex
                      selected = ii >= is-width .AND. ii <= ie+width .AND. jj >= js-width .AND. jj <= je+1
                      if(ii < is) selected = selected .AND. west_on
                      if(ii > ie) selected = selected .AND. east_on
                      if(jj < js) selected = selected .AND. south_on
                      if(jj > je) selected = selected .AND. north_on
                      if(edge_only .AND. (ii < is .OR. ii > ie) .AND. (jj < js .OR. jj > je)) selected = .false.
                      if(selected) cycle
                      if(component == 1) then
                        actual = x(ii,jj); initial = initial_x(ii,jj)
                      else
                        actual = y(ii,jj); initial = initial_y(ii,jj)
                      endif
                      if(actual /= initial) then
                        write(*,*) 'excluded fold, symmetry, grid, flags, width, mode, component, i, j:', &
                             fold, symmetry_case, grid, flags, width, mode, component, ii, jj
                        call mpp_error(FATAL, 'directional fold update changed an excluded halo')
                      endif
                    enddo
                  enddo
                enddo
              enddo
            enddo
          enddo
          deallocate(x, y, expected_x, expected_y, initial_x, initial_y)
        enddo
        call mpp_deallocate_domain(domain)
      enddo
    enddo
  end subroutine test_fold_group_directional_updates

  subroutine test_fold_overlap_widths()
    integer, parameter :: xlo=7, xhi=22, ylo=-5, yhi=6
    integer, parameter :: edges(4) = (/FOLD_NORTH_EDGE, FOLD_SOUTH_EDGE, FOLD_EAST_EDGE, FOLD_WEST_EDGE/)
    integer, parameter :: widths(4,5) = reshape((/2,3,1,2, 1,2,0,1, 1,2,0,1, 0,0,0,0, 2,3,1,2/), (/4,5/))
    real(kind=r8_kind), parameter :: unset=-9999
    type(domain2D) :: domain
    real(kind=r8_kind), allocatable :: field(:,:)
    real(kind=r8_kind) :: expected
    integer :: fold, symmetry_case, request, xflags, yflags, test_layout(2)
    integer :: is, ie, js, je, isd, ied, jsd, jed, ii, jj, source_i, source_j
    integer :: west_halo, east_halo, south_halo, north_halo

    call mpp_define_layout((/xlo,xhi,ylo,yhi/), mpp_npes(), test_layout)
    do symmetry_case = 0,1
      do fold = 1,4
        xflags = CYCLIC_GLOBAL_DOMAIN
        yflags = edges(fold)
        if(fold > 2) then
          xflags = edges(fold)
          yflags = CYCLIC_GLOBAL_DOMAIN
        endif
        call mpp_define_domains((/xlo,xhi,ylo,yhi/), test_layout, domain, &
             whalo=2, ehalo=3, shalo=1, nhalo=2, xflags=xflags, yflags=yflags, &
             symmetry=symmetry_case == 1, name='fold overlap widths')
        call mpp_get_compute_domain(domain, is, ie, js, je)
        call mpp_get_memory_domain(domain, isd, ied, jsd, jed)
        allocate(field(isd:ied,jsd:jed))

        do request = 1,size(widths,2)
          west_halo = widths(1,request); east_halo = widths(2,request)
          south_halo = widths(3,request); north_halo = widths(4,request)
          field = unset
          do jj = js,je
            do ii = is,ie
              field(ii,jj) = 1000*ii+jj
            enddo
          enddo
          call mpp_update_domains(field, domain, whalo=west_halo, ehalo=east_halo, &
                                  shalo=south_halo, nhalo=north_halo)
          do jj = jsd,jed
            do ii = isd,ied
              expected = unset
              if(ii >= is-west_halo .AND. ii <= ie+east_halo .AND. &
                 jj >= js-south_halo .AND. jj <= je+north_halo) then
                source_i = ii; source_j = jj
                select case(fold)
                case(1)
                  if(source_j > yhi) then
                    source_i = xlo+xhi-source_i
                    source_j = 2*yhi+1-source_j
                  endif
                case(2)
                  if(source_j < ylo) then
                    source_i = xlo+xhi-source_i
                    source_j = 2*ylo-1-source_j
                  endif
                case(3)
                  if(source_i > xhi) then
                    source_i = 2*xhi+1-source_i
                    source_j = ylo+yhi-source_j
                  endif
                case(4)
                  if(source_i < xlo) then
                    source_i = 2*xlo-1-source_i
                    source_j = ylo+yhi-source_j
                  endif
                end select
                if(fold <= 2) then
                  source_i = xlo+modulo(source_i-xlo,xhi-xlo+1)
                else
                  source_j = ylo+modulo(source_j-ylo,yhi-ylo+1)
                endif
                if(source_i >= xlo .AND. source_i <= xhi .AND. source_j >= ylo .AND. source_j <= yhi) &
                  expected = 1000*source_i+source_j
              endif
              if(field(ii,jj) /= expected) then
                write(*,*) 'fold, symmetry, request, i, j, actual, expected:', &
                            fold, symmetry_case, request, ii, jj, field(ii,jj), expected
                call mpp_error(FATAL, 'test_fold_overlap_widths: incorrect halo value')
              endif
            enddo
          enddo
        enddo
        deallocate(field)
        call mpp_deallocate_domain(domain)
      enddo
    enddo
  end subroutine test_fold_overlap_widths

  !> Perform simple addition on 64-bit real arrays in different domain configurations and update the domains
  subroutine test_halo_update_r8( domain_type )
    character(len=*), intent(in) :: domain_type !< the domain type that will be tested
    real(kind=r8_kind), allocatable, dimension(:,:,:) :: xr8, x1r8, x2r8, x3r8, x4r8
    real(kind=r8_kind), allocatable, dimension(:,:,:) :: yr8, y1r8, y2r8, y3r8, y4r8
    type(domain2D) :: domain
    real(kind=r8_kind),    allocatable :: global1r8(:,:,:), global2r8(:,:,:), globalr8(:,:,:)
    logical, allocatable :: maskmap(:,:)
    integer              :: shift, i, xhalo, yhalo
    logical              :: is_symmetry, folded_south, folded_west, folded_east
    integer              :: is, ie, js, je, isd, ied, jsd, jed
    integer :: pe, npes

    pe = mpp_pe()
    npes = mpp_npes()
    ! when testing maskmap option, nx*ny should be able to be divided by both npes and npes+1
    if ((domain_type == 'Masked') .OR. (domain_type == 'Masked symmetry')) then
      if((mod(nx*ny, npes) .NE. 0) .OR. (mod(nx*ny, npes+1) .NE. 0)) then
        call mpp_error(NOTE,'test_halo_update_r8: nx*ny can not be divided by both npes and npes+1, '//&
                       'Masked test_halo_update_r8 will not be tested')
        return
      end if
    end if

    if(trim(domain_type) == 'Folded xy_halo' ) then
      xhalo = max(whalo, ehalo); yhalo = max(shalo, nhalo)
      allocate(globalr8(1-xhalo:nx+xhalo,1-yhalo:ny+yhalo,nz) )
    else
      allocate(globalr8(1-whalo:nx+ehalo,1-shalo:ny+nhalo,nz) )
    end if
    ! populate the global array
    globalr8 = 0.0
    do k = 1,nz
      do j = 1,ny
        do i = 1,nx
          globalr8(i,j,k) = k + i*1e-3 + j*1e-6
        end do
      end do
    end do

    if(index(domain_type, 'symmetry') == 0) then
       is_symmetry = .false.
    else
       is_symmetry = .true.
    end if
    select case(trim(domain_type))
      case( 'Simple', 'Simple symmetry' )
        call mpp_define_layout( (/1,nx,1,ny/), npes, layout )
        call mpp_define_domains( (/1,nx,1,ny/), layout, domain, whalo=whalo, ehalo=ehalo, &
                                 shalo=shalo, nhalo=nhalo, name=trim(domain_type), symmetry = is_symmetry )
      case( 'Cyclic', 'Cyclic symmetry' )
        call mpp_define_layout( (/1,nx,1,ny/), npes, layout )
        call mpp_define_domains( (/1,nx,1,ny/), layout, domain, whalo=whalo, ehalo=ehalo,        &
             shalo=shalo, nhalo=nhalo, xflags=CYCLIC_GLOBAL_DOMAIN, yflags=CYCLIC_GLOBAL_DOMAIN, &
             name=trim(domain_type), symmetry = is_symmetry )
        globalr8(1-whalo:0,                 1:ny,:) = globalr8(nx-whalo+1:nx,             1:ny,:)
        globalr8(nx+1:nx+ehalo,             1:ny,:) = globalr8(1:ehalo,                   1:ny,:)
        globalr8(1-whalo:nx+ehalo,     1-shalo:0,:) = globalr8(1-whalo:nx+ehalo, ny-shalo+1:ny,:)
        globalr8(1-whalo:nx+ehalo, ny+1:ny+nhalo,:) = globalr8(1-whalo:nx+ehalo,       1:nhalo,:)
      case( 'Folded-north', 'Folded-north symmetry' )
        call mpp_define_layout( (/1,nx,1,ny/), npes, layout )
        call mpp_define_domains( (/1,nx,1,ny/), layout, domain, whalo=whalo, ehalo=ehalo,   &
             shalo=shalo, nhalo=nhalo, xflags=CYCLIC_GLOBAL_DOMAIN, yflags=FOLD_NORTH_EDGE, &
             name=domain_type, symmetry = is_symmetry  )
        call fill_folded_north_halo(globalr8, 0, 0, 0, 0, 1)
      case( 'Folded-south', 'Folded-south symmetry' )
        call mpp_define_layout( (/1,nx,1,ny/), npes, layout )
        call mpp_define_domains( (/1,nx,1,ny/), layout, domain, whalo=whalo, ehalo=ehalo,   &
             shalo=shalo, nhalo=nhalo, xflags=CYCLIC_GLOBAL_DOMAIN, yflags=FOLD_SOUTH_EDGE, &
             name=domain_type, symmetry = is_symmetry  )
        call fill_folded_south_halo(globalr8, 0, 0, 0, 0, 1)
      case( 'Folded-west', 'Folded-west symmetry' )
        call mpp_define_layout( (/1,nx,1,ny/), npes, layout )
        call mpp_define_domains( (/1,nx,1,ny/), layout, domain, whalo=whalo, ehalo=ehalo,   &
             shalo=shalo, nhalo=nhalo, xflags=FOLD_WEST_EDGE, yflags=CYCLIC_GLOBAL_DOMAIN, &
             name=domain_type, symmetry = is_symmetry  )
        call fill_folded_west_halo(globalr8, 0, 0, 0, 0, 1)
      case( 'Folded-east', 'Folded-east symmetry' )
        call mpp_define_layout( (/1,nx,1,ny/), npes, layout )
        call mpp_define_domains( (/1,nx,1,ny/), layout, domain, whalo=whalo, ehalo=ehalo,   &
             shalo=shalo, nhalo=nhalo, xflags=FOLD_EAST_EDGE, yflags=CYCLIC_GLOBAL_DOMAIN, &
             name=domain_type, symmetry = is_symmetry  )
        call fill_folded_east_halo(globalr8, 0, 0, 0, 0, 1)
      case( 'Folded xy_halo' )
        call mpp_define_layout( (/1,nx,1,ny/), npes, layout )
        call mpp_define_domains( (/1,nx,1,ny/), layout, domain, xhalo=xhalo, yhalo=yhalo,   &
             xflags=CYCLIC_GLOBAL_DOMAIN, yflags=FOLD_NORTH_EDGE, name=domain_type, symmetry = is_symmetry  )
        globalr8(1-xhalo:0,                1:ny,:) = globalr8(nx-xhalo+1:nx,                   1:ny,:)
        globalr8(nx+1:nx+xhalo,            1:ny,:) = globalr8(1:xhalo,                         1:ny,:)
        globalr8(1-xhalo:nx+xhalo,ny+1:ny+yhalo,:) = globalr8(nx+xhalo:1-xhalo:-1, ny:ny-yhalo+1:-1,:)
      case( 'Masked', 'Masked symmetry' )
      !with fold and cyclic, assign to npes+1 and mask out the top-rightdomain
        call mpp_define_layout( (/1,nx,1,ny/), npes+1, layout )
        allocate( maskmap(layout(1),layout(2)) )
        maskmap(:,:) = .TRUE.; maskmap(layout(1),layout(2)) = .FALSE.
        call mpp_define_domains( (/1,nx,1,ny/), layout, domain, whalo=whalo, ehalo=ehalo,   &
          shalo=shalo, nhalo=nhalo, xflags=CYCLIC_GLOBAL_DOMAIN, yflags=FOLD_NORTH_EDGE, &
          maskmap=maskmap, name=domain_type, symmetry = is_symmetry  )
        deallocate(maskmap)
       !we need to zero out the globalr8 data on the missing domain.
       !this logic assumes top-right, in an even division
        if( mod(nx,layout(1)).NE.0 .OR. mod(ny,layout(2)).NE.0 )call mpp_error( FATAL, &
             'TEST_MPP_DOMAINS: test for masked domains needs (nx,ny) to divide evenly on npes+1 PEs.' )
        globalr8(nx-nx/layout(1)+1:nx,ny-ny/layout(2)+1:ny,:) = 0
        call fill_folded_north_halo(globalr8, 0, 0, 0, 0, 1)
      case default
        call mpp_error( FATAL, 'test_halo_update_r8: no such test: '//domain_type )
    end select

    ! define the arrays
    call mpp_get_compute_domain( domain, is,  ie,  js,  je  )
    call mpp_get_data_domain( domain, isd, ied, jsd, jed )
    allocate(xr8(isd:ied,jsd:jed,nz) )
    allocate(x1r8(isd:ied,jsd:jed,nz) )
    allocate(x2r8(isd:ied,jsd:jed,nz) )
    allocate(x3r8(isd:ied,jsd:jed,nz) )
    allocate(x4r8(isd:ied,jsd:jed,nz) )
    xr8(:,:,:) = 0.0
    xr8 (is:ie,js:je,:) = globalr8(is:ie,js:je,:)
    x1r8 = xr8; x2r8 = xr8; x3r8 = xr8; x4r8 = xr8

    ! update the halo region
    id = mpp_clock_id( domain_type, flags=MPP_CLOCK_SYNC+MPP_CLOCK_DETAILED )
    call mpp_clock_begin(id)
    call mpp_update_domains( xr8, domain )
    call mpp_clock_end  (id)
    call compare_checksums( xr8, globalr8(isd:ied,jsd:jed,:), domain_type )

    ! update part of the halo region
    id = mpp_clock_id( domain_type//' partial', flags=MPP_CLOCK_SYNC+MPP_CLOCK_DETAILED )
    call mpp_clock_begin(id)
    call mpp_update_domains( x1r8, domain, NUPDATE+EUPDATE, complete=.false. )
    call mpp_update_domains( x2r8, domain, NUPDATE+EUPDATE, complete=.false. )
    call mpp_update_domains( x3r8, domain, NUPDATE+EUPDATE, complete=.false. )
    call mpp_update_domains( x4r8, domain, NUPDATE+EUPDATE, complete=.true. )
    call mpp_clock_end  (id)
    call compare_checksums( x1r8(is:ied,js:jed,:), globalr8(is:ied,js:jed,:), domain_type//' partial x1r8' )
    call compare_checksums( x2r8(is:ied,js:jed,:), globalr8(is:ied,js:jed,:), domain_type//' partial x2r8' )
    call compare_checksums( x3r8(is:ied,js:jed,:), globalr8(is:ied,js:jed,:), domain_type//' partial x3r8' )
    call compare_checksums( x4r8(is:ied,js:jed,:), globalr8(is:ied,js:jed,:), domain_type//' partial x4r8' )

    !--- test vector update for FOLDED and MASKED case.
    if(domain_type == 'Simple' .or. domain_type == 'Simple symmetry' .or. domain_type == 'Cyclic' .or. &
     & domain_type == 'Cyclic symmetry') then
      deallocate(xr8,x1r8,x2r8,x3r8,x4r8)
      return
    end if

    !------------------------------------------------------------------
    !              vector update : BGRID_NE
    !------------------------------------------------------------------
    shift = 0
    if(is_symmetry) then
      shift = 1
      deallocate(globalr8)
      allocate(globalr8(1-whalo:nx+ehalo+shift,1-shalo:ny+nhalo+shift,nz) )
      globalr8(:,:,:) = 0.0
      do k = 1,nz
        do j = 1,ny+1
          do i = 1,nx+1
            globalr8(i,j,k) = k + i*1e-3 + j*1e-6
          end do
        end do
      end do
      if(domain_type == 'Masked symmetry') then
        globalr8(nx-nx/layout(1)+1:nx+1,ny-ny/layout(2)+1:ny+1,:) = 0.0
      endif
      deallocate(xr8, x1r8, x2r8, x3r8, x4r8)
      allocate( xr8(isd:ied+1,jsd:jed+1,nz) )
      allocate( x1r8(isd:ied+1,jsd:jed+1,nz) )
      allocate( x2r8(isd:ied+1,jsd:jed+1,nz) )
      allocate( x3r8(isd:ied+1,jsd:jed+1,nz) )
      allocate( x4r8(isd:ied+1,jsd:jed+1,nz) )
    endif

    folded_south = .false.
    folded_west  = .false.
    folded_east  = .false.
    select case (domain_type)
    case ('Folded-north', 'Masked')
      ! fill in folded north edge, cyclic east and west edge
      call fill_folded_north_halo(globalr8, 1, 1, 0, 0, -1)
    case ('Folded xy_halo')
      ! fill in folded north edge, cyclic east and west edge
      globalr8(1-xhalo:0,                  1:ny,:) =  globalr8(nx-xhalo+1:nx,                     1:ny,:)
      globalr8(nx+1:nx+xhalo,              1:ny,:) =  globalr8(1:xhalo,                           1:ny,:)
      globalr8(1-xhalo:nx+xhalo-1,ny+1:ny+yhalo,:) = -globalr8(nx+xhalo-1:1-xhalo:-1,ny-1:ny-yhalo:-1,:)
      globalr8(nx+xhalo,          ny+1:ny+yhalo,:) = -globalr8(nx-xhalo,             ny-1:ny-yhalo:-1,:)
    case ('Folded-north symmetry', 'Masked symmetry' )
      call fill_folded_north_halo(globalr8, 1, 1, 1, 1, -1)
    case ('Folded-south', 'Folded-south symmetry' )
      folded_south = .true.
      call fill_folded_south_halo(globalr8, 1, 1, shift, shift, -1)
      if(.NOT. is_symmetry) globalr8(:,0,:) = 0
    case ('Folded-west', 'Folded-west symmetry' )
      folded_west = .true.
      call fill_folded_west_halo(globalr8, 1, 1, shift, shift, -1)
      if(.NOT. is_symmetry) globalr8(0,:,:) = 0
    case ('Folded-east', 'Folded-east symmetry' )
      folded_east = .true.
      call fill_folded_east_halo(globalr8, 1, 1, shift, shift, -1)
    case default
      call mpp_error( FATAL, 'TEST_MPP_DOMAINS: no such test: '//domain_type )
    end select

    xr8(:,:,:) = 0.0
    xr8(is:ie+shift,js:je+shift,:) = globalr8(is:ie+shift,js:je+shift,:)
    !set up yr8 array
    allocate( yr8 (isd:ied+shift,jsd:jed+shift,nz) )
    allocate( y1r8(isd:ied+shift,jsd:jed+shift,nz) )
    allocate( y2r8(isd:ied+shift,jsd:jed+shift,nz) )
    allocate( y3r8(isd:ied+shift,jsd:jed+shift,nz) )
    allocate( y4r8(isd:ied+shift,jsd:jed+shift,nz) )
    yr8 = xr8; x1r8 = xr8; x2r8 = xr8; x3r8 = xr8; x4r8 = xr8
    yr8 = xr8; y1r8 = xr8; y2r8 = xr8; y3r8 = xr8; y4r8 = xr8

    id = mpp_clock_id( domain_type//' vector BGRID_NE', flags=MPP_CLOCK_SYNC+MPP_CLOCK_DETAILED )
    call mpp_clock_begin(id)
    call mpp_update_domains( xr8,  yr8,  domain, gridtype=BGRID_NE)
    call mpp_update_domains( x1r8, y1r8, domain, gridtype=BGRID_NE, complete=.false. )
    call mpp_update_domains( x2r8, y2r8, domain, gridtype=BGRID_NE, complete=.false. )
    call mpp_update_domains( x3r8, y3r8, domain, gridtype=BGRID_NE, complete=.false. )
    call mpp_update_domains( x4r8, y4r8, domain, gridtype=BGRID_NE, complete=.true.  )
    call mpp_clock_end  (id)

    ! redundant points must be equal and opposite

    if(folded_south) then
      globalr8(nx/2+shift,            shift,:) = 0.0  !pole points must have 0 velocity
      globalr8(nx+shift  ,            shift,:) = 0.0  !pole points must have 0 velocity
      globalr8(nx/2+1+shift:nx-1+shift,shift,:) = -globalr8(nx/2-1+shift:1+shift:-1, shift,:)
      globalr8(1-whalo:shift,         shift,:) = -globalr8(nx-whalo+1:nx+shift,     shift,:)
      globalr8(nx+1+shift:nx+ehalo+shift,shift,:) = -globalr8(1+shift:ehalo+shift,   shift,:)
      !--- the following will fix the +0/-0 problem on altix
      if(shalo >0) globalr8(shift,shift,:) = 0.0  !pole points must have 0 velocity
    else if(folded_west) then
      globalr8(shift, ny/2+shift, :) = 0.0 !pole points must have 0 velocity
      globalr8(shift, ny+shift,   :) = 0.0 !pole points must have 0 velocity
      globalr8(shift, ny/2+1+shift:ny-1+shift,:) = -globalr8(shift, ny/2-1+shift:1+shift:-1,:)
      globalr8(shift, 1-shalo:shift,          :) = -globalr8(shift, ny-shalo+1:ny+shift,    :)
      globalr8(shift, ny+1+shift:ny+nhalo+shift,:) = -globalr8(shift, 1+shift:nhalo+shift,  :)
      !--- the following will fix the +0/-0 problem on altix
      if(whalo>0) globalr8(shift, shift, :) = 0.0  !pole points must have 0 velocity
    else if(folded_east) then
      globalr8(nx+shift, ny/2+shift, :) = 0.0 !pole points must have 0 velocity
      globalr8(nx+shift, ny+shift,   :) = 0.0 !pole points must have 0 velocity
      globalr8(nx+shift, ny/2+1+shift:ny-1+shift,   :) = -globalr8(nx+shift, ny/2-1+shift:1+shift:-1, :)
      globalr8(nx+shift, 1-shalo:shift,             :) = -globalr8(nx+shift, ny-shalo+1:ny+shift,     :)
      globalr8(nx+shift, ny+1+shift:ny+nhalo+shift, :) = -globalr8(nx+shift, 1+shift:nhalo+shift,     :)
      if(ehalo >0) globalr8(nx+shift, shift, :) = 0.0  !pole points must have 0 velocity
    else
      globalr8(nx/2+shift,                ny+shift,:) = 0.0  !pole points must have 0 velocity
      globalr8(nx+shift  ,                ny+shift,:) = 0.0  !pole points must have 0 velocity
      globalr8(nx/2+1+shift:nx-1+shift,   ny+shift,:) = -globalr8(nx/2-1+shift:1+shift:-1, ny+shift,:)
      if (domain_type == 'Folded xy_halo') then
        globalr8(1-xhalo:shift,             ny+shift,:) = -globalr8(nx-xhalo+1:nx+shift,     ny+shift,:)
        globalr8(nx+1+shift:nx+xhalo+shift, ny+shift,:) = -globalr8(1+shift:xhalo+shift,     ny+shift,:)
      else
        globalr8(1-whalo:shift,             ny+shift,:) = -globalr8(nx-whalo+1:nx+shift,     ny+shift,:)
        globalr8(nx+1+shift:nx+ehalo+shift, ny+shift,:) = -globalr8(1+shift:ehalo+shift,     ny+shift,:)
      end if
      !--- the following will fix the +0/-0 problem on altix
      if(nhalo >0) globalr8(shift,ny+shift,:) = 0.0  !pole points must have 0 velocity
    endif

    call compare_checksums( xr8,  globalr8(isd:ied+shift,jsd:jed+shift,:), domain_type//' BGRID_NE xr8' )
    call compare_checksums( yr8,  globalr8(isd:ied+shift,jsd:jed+shift,:), domain_type//' BGRID_NE yr8' )
    call compare_checksums( x1r8, globalr8(isd:ied+shift,jsd:jed+shift,:), domain_type//' BGRID_NE x1r8' )
    call compare_checksums( x2r8, globalr8(isd:ied+shift,jsd:jed+shift,:), domain_type//' BGRID_NE x2r8' )
    call compare_checksums( x3r8, globalr8(isd:ied+shift,jsd:jed+shift,:), domain_type//' BGRID_NE x3r8' )
    call compare_checksums( x4r8, globalr8(isd:ied+shift,jsd:jed+shift,:), domain_type//' BGRID_NE x4r8' )
    call compare_checksums( y1r8, globalr8(isd:ied+shift,jsd:jed+shift,:), domain_type//' BGRID_NE y1r8' )
    call compare_checksums( y2r8, globalr8(isd:ied+shift,jsd:jed+shift,:), domain_type//' BGRID_NE y2r8' )
    call compare_checksums( y3r8, globalr8(isd:ied+shift,jsd:jed+shift,:), domain_type//' BGRID_NE y3r8' )
    call compare_checksums( y4r8, globalr8(isd:ied+shift,jsd:jed+shift,:), domain_type//' BGRID_NE y4r8' )

    deallocate(globalr8, xr8, x1r8, x2r8, x3r8, x4r8, yr8, y1r8, y2r8, y3r8, y4r8)

    !------------------------------------------------------------------
    !              vector update : CGRID_NE
    !------------------------------------------------------------------
    !--- global1r8 is x-component and global2r8 is y-component
    if(domain_type == 'Folded xy_halo') then
      allocate(global1r8(1-xhalo:nx+xhalo, 1-yhalo:ny+yhalo, nz))
      allocate(global2r8(1-xhalo:nx+xhalo, 1-yhalo:ny+yhalo, nz))
    else
      allocate(global1r8(1-whalo:nx+ehalo+shift, 1-shalo:ny+nhalo, nz))
      allocate(global2r8(1-whalo:nx+ehalo, 1-shalo:ny+nhalo+shift, nz))
    end if
    allocate(xr8 (isd:ied+shift,jsd:jed,nz), yr8 (isd:ied,jsd:jed+shift,nz) )
    allocate(x1r8(isd:ied+shift,jsd:jed,nz), y1r8(isd:ied,jsd:jed+shift,nz) )
    allocate(x2r8(isd:ied+shift,jsd:jed,nz), y2r8(isd:ied,jsd:jed+shift,nz) )
    allocate(x3r8(isd:ied+shift,jsd:jed,nz), y3r8(isd:ied,jsd:jed+shift,nz) )
    allocate(x4r8(isd:ied+shift,jsd:jed,nz), y4r8(isd:ied,jsd:jed+shift,nz) )

    global1r8(:,:,:) = 0.0
    global2r8(:,:,:) = 0.0
    do k = 1,nz
      do j = 1,ny
        do i = 1,nx+shift
          global1r8(i,j,k) = k + i*1e-3 + j*1e-6
        end do
      end do
      do j = 1,ny+shift
        do i = 1,nx
          global2r8(i,j,k) = k + i*1e-3 + j*1e-6
        end do
      end do
    end do

    if(domain_type == 'Masked' .or. domain_type == 'Masked symmetry') then
      global1r8(nx-nx/layout(1)+1:nx+shift,ny-ny/layout(2)+1:ny,:) = 0
      global2r8(nx-nx/layout(1)+1:nx,ny-ny/layout(2)+1:ny+shift,:) = 0
    end if

    select case (domain_type)
    case ('Folded-north', 'Masked')
      !fill in folded north edge, cyclic east and west edge
      call fill_folded_north_halo(global1r8, 1, 0, 0, 0, -1)
      call fill_folded_north_halo(global2r8, 0, 1, 0, 0, -1)
    case ('Folded xy_halo')
      global1r8(1-xhalo:0,                   1:ny,:) =  global1r8(nx-xhalo+1:nx,                     1:ny,:)
      global1r8(nx+1:nx+xhalo,               1:ny,:) =  global1r8(1:xhalo,                           1:ny,:)
     global2r8(1-xhalo:0,                   1:ny,:) =  global2r8(nx-xhalo+1:nx,                     1:ny,:)
      global2r8(nx+1:nx+xhalo,               1:ny,:) =  global2r8(1:xhalo,                           1:ny,:)
      global1r8(1-xhalo:nx+xhalo-1, ny+1:ny+yhalo,:) = -global1r8(nx+xhalo-1:1-xhalo:-1, ny:ny-yhalo+1:-1,:)
      global1r8(nx+xhalo,           ny+1:ny+yhalo,:) = -global1r8(nx-xhalo,              ny:ny-yhalo+1:-1,:)
      global2r8(1-xhalo:nx+xhalo,   ny+1:ny+yhalo,:) = -global2r8(nx+xhalo:1-xhalo:-1,   ny-1:ny-yhalo:-1,:)
    case ('Folded-north symmetry')
      call fill_folded_north_halo(global1r8, 1, 0, 1, 0, -1)
      call fill_folded_north_halo(global2r8, 0, 1, 0, 1, -1)
    case ('Folded-south', 'Folded-south symmetry')
      call fill_folded_south_halo(global1r8, 1, 0, shift, 0, -1)
      call fill_folded_south_halo(global2r8, 0, 1, 0, shift, -1)
      if(.NOT. is_symmetry) global2r8(:,0,:) = 0
    case ('Folded-west', 'Folded-west symmetry')
      call fill_folded_west_halo(global1r8, 1, 0, shift, 0, -1)
      call fill_folded_west_halo(global2r8, 0, 1, 0, shift, -1)
      if(.NOT. is_symmetry) global1r8(0,:,:) = 0
    case ('Folded-east', 'Folded-east symmetry')
      call fill_folded_east_halo(global1r8, 1, 0, shift, 0, -1)
      call fill_folded_east_halo(global2r8, 0, 1, 0, shift, -1)
    case default
       call mpp_error( FATAL, 'test_halo_update_r8: invalid test name: '//domain_type )
    end select

    xr8(:,:,:) = 0.; yr8(:,:,:) = 0.
    xr8(is:ie+shift,js:je,      :) = global1r8(is:ie+shift,js:je,      :)
    yr8(is:ie      ,js:je+shift,:) = global2r8(is:ie,      js:je+shift,:)
    x1r8 = xr8; x2r8 = xr8; x3r8 = xr8; x4r8 = xr8
    y1r8 = yr8; y2r8 = yr8; y3r8 = yr8; y4r8 = yr8

    id = mpp_clock_id( domain_type//' vector CGRID_NE', flags=MPP_CLOCK_SYNC+MPP_CLOCK_DETAILED )
    call mpp_clock_begin(id)
    call mpp_update_domains( xr8,  yr8,  domain, gridtype=CGRID_NE)
    call mpp_update_domains( x1r8, y1r8, domain, gridtype=CGRID_NE, complete=.false. )
    call mpp_update_domains( x2r8, y2r8, domain, gridtype=CGRID_NE, complete=.false. )
    call mpp_update_domains( x3r8, y3r8, domain, gridtype=CGRID_NE, complete=.false. )
    call mpp_update_domains( x4r8, y4r8, domain, gridtype=CGRID_NE, complete=.true.  )
    call mpp_clock_end  (id)

    ! redundant points must be equal and opposite
    if(folded_south) then
      global2r8(nx/2+1:nx, shift,:) = -global2r8(nx/2:1:-1, shift,:)
      global2r8(1-whalo:0, shift,:) = -global2r8(nx-whalo+1:nx, shift,:)
      global2r8(nx+1:nx+ehalo,shift,:) = -global2r8(1:ehalo, shift,:)
    else if(folded_west) then
      global1r8(shift, ny/2+1:ny, :) = -global1r8(shift, ny/2:1:-1, :)
      global1r8(shift, 1-shalo:0, :) = -global1r8(shift, ny-shalo+1:ny,:)
      global1r8(shift, ny+1:ny+nhalo,:) = -global1r8(shift, 1:nhalo, :)
    else if(folded_east) then
      global1r8(nx+shift, ny/2+1:ny,     :) = -global1r8(nx+shift, ny/2:1:-1,     :)
      global1r8(nx+shift, 1-shalo:0,     :) = -global1r8(nx+shift, ny-shalo+1:ny, :)
      global1r8(nx+shift, ny+1:ny+nhalo, :) = -global1r8(nx+shift, 1:nhalo,       :)
    else
      global2r8(nx/2+1:nx,     ny+shift,:) = -global2r8(nx/2:1:-1, ny+shift,:)
      if(domain_type == 'Folded xy_halo') then
        global2r8(1-xhalo:0,     ny+shift,:) = -global2r8(nx-xhalo+1:nx, ny+shift,:)
        global2r8(nx+1:nx+xhalo, ny+shift,:) = -global2r8(1:xhalo,       ny+shift,:)
      else
        global2r8(1-whalo:0,     ny+shift,:) = -global2r8(nx-whalo+1:nx, ny+shift,:)
        global2r8(nx+1:nx+ehalo, ny+shift,:) = -global2r8(1:ehalo,       ny+shift,:)
      end if
    endif

    call compare_checksums( xr8,  global1r8(isd:ied+shift,jsd:jed,      :), domain_type//' CGRID_NE xr8' )
    call compare_checksums( yr8,  global2r8(isd:ied,      jsd:jed+shift,:), domain_type//' CGRID_NE yr8' )
    call compare_checksums( x1r8, global1r8(isd:ied+shift,jsd:jed,      :), domain_type//' CGRID_NE x1r8' )
    call compare_checksums( x2r8, global1r8(isd:ied+shift,jsd:jed,      :), domain_type//' CGRID_NE x2r8' )
    call compare_checksums( x3r8, global1r8(isd:ied+shift,jsd:jed,      :), domain_type//' CGRID_NE x3r8' )
    call compare_checksums( x4r8, global1r8(isd:ied+shift,jsd:jed,      :), domain_type//' CGRID_NE x4r8' )
    call compare_checksums( y1r8, global2r8(isd:ied,      jsd:jed+shift,:), domain_type//' CGRID_NE y1r8' )
    call compare_checksums( y2r8, global2r8(isd:ied,      jsd:jed+shift,:), domain_type//' CGRID_NE y2r8' )
    call compare_checksums( y3r8, global2r8(isd:ied,      jsd:jed+shift,:), domain_type//' CGRID_NE y3r8' )
    call compare_checksums( y4r8, global2r8(isd:ied,      jsd:jed+shift,:), domain_type//' CGRID_NE y4r8' )

    deallocate(global1r8, global2r8, xr8, x1r8, x2r8, x3r8, x4r8, yr8, y1r8, y2r8, y3r8, y4r8)

  end subroutine test_halo_update_r8

  !> Perform simple addition on 32-bit real arrays in different domain configurations and update the domains
  subroutine test_halo_update_r4( domain_type )
   character(len=*), intent(in) :: domain_type !< the domain type that will be tested
   real(kind=r4_kind), allocatable, dimension(:,:,:) :: xr4, x1r4, x2r4, x3r4, x4r4
   real(kind=r4_kind), allocatable, dimension(:,:,:) :: yr4, y1r4, y2r4, y3r4, y4r4
   type(domain2D) :: domain
   real(kind=r4_kind),    allocatable :: global1r4(:,:,:), global2r4(:,:,:), globalr4(:,:,:)
   logical, allocatable :: maskmap(:,:)
   integer              :: shift, i, xhalo, yhalo
   logical              :: is_symmetry, folded_south, folded_west, folded_east
   integer              :: is, ie, js, je, isd, ied, jsd, jed
   integer :: pe, npes

   pe = mpp_pe()
   npes = mpp_npes()

   ! when testing maskmap option, nx*ny should be able to be divided by both npes and npes+1
   if((domain_type == 'Masked') .OR. (domain_type == 'Masked symmetry')) then
      if((mod(nx*ny, npes) .NE. 0) .OR. (mod(nx*ny, npes+1) .NE. 0)) then
        call mpp_error(NOTE,'test_halo_update_r4: nx*ny can not be divided by both npes and npes+1, '//&
              'Masked test_halo_update_r4 will not be tested')
         return
      end if
   end if

   if(trim(domain_type) == 'Folded xy_halo' ) then
     xhalo = max(whalo, ehalo); yhalo = max(shalo, nhalo)
     allocate(globalr4(1-xhalo:nx+xhalo,1-yhalo:ny+yhalo,nz) )
   else
     allocate(globalr4(1-whalo:nx+ehalo,1-shalo:ny+nhalo,nz) )
   end if

   globalr4 = 0
   do k = 1,nz
     do j = 1,ny
       do i = 1,nx
         globalr4(i,j,k) = k + i*1e-3 + j*1e-6
       end do
     end do
   end do

   if(index(domain_type, 'symmetry') == 0) then
     is_symmetry = .false.
   else
     is_symmetry = .true.
   end if
   select case(trim(domain_type))
   case( 'Simple', 'Simple symmetry' )
     call mpp_define_layout( (/1,nx,1,ny/), npes, layout )
     call mpp_define_domains( (/1,nx,1,ny/), layout, domain, whalo=whalo, ehalo=ehalo, &
                             shalo=shalo, nhalo=nhalo, name=trim(domain_type), symmetry = is_symmetry )
   case( 'Cyclic', 'Cyclic symmetry' )
     call mpp_define_layout( (/1,nx,1,ny/), npes, layout )
     call mpp_define_domains( (/1,nx,1,ny/), layout, domain, whalo=whalo, ehalo=ehalo,        &
          shalo=shalo, nhalo=nhalo, xflags=CYCLIC_GLOBAL_DOMAIN, yflags=CYCLIC_GLOBAL_DOMAIN, &
            name=trim(domain_type), symmetry = is_symmetry )
     globalr4(1-whalo:0,                 1:ny,:) = globalr4(nx-whalo+1:nx,             1:ny,:)
     globalr4(nx+1:nx+ehalo,             1:ny,:) = globalr4(1:ehalo,                   1:ny,:)
     globalr4(1-whalo:nx+ehalo,     1-shalo:0,:) = globalr4(1-whalo:nx+ehalo, ny-shalo+1:ny,:)
     globalr4(1-whalo:nx+ehalo, ny+1:ny+nhalo,:) = globalr4(1-whalo:nx+ehalo,       1:nhalo,:)
   case( 'Folded-north', 'Folded-north symmetry' )
     call mpp_define_layout( (/1,nx,1,ny/), npes, layout )
     call mpp_define_domains( (/1,nx,1,ny/), layout, domain, whalo=whalo, ehalo=ehalo,   &
            shalo=shalo, nhalo=nhalo, xflags=CYCLIC_GLOBAL_DOMAIN, yflags=FOLD_NORTH_EDGE, &
            name=domain_type, symmetry = is_symmetry  )
     call fill_folded_north_halo(globalr4, 0, 0, 0, 0, 1)
   case( 'Folded-south', 'Folded-south symmetry' )
     call mpp_define_layout( (/1,nx,1,ny/), npes, layout )
     call mpp_define_domains( (/1,nx,1,ny/), layout, domain, whalo=whalo, ehalo=ehalo,   &
            shalo=shalo, nhalo=nhalo, xflags=CYCLIC_GLOBAL_DOMAIN, yflags=FOLD_SOUTH_EDGE, &
            name=domain_type, symmetry = is_symmetry  )
     call fill_folded_south_halo(globalr4, 0, 0, 0, 0, 1)
   case( 'Folded-west', 'Folded-west symmetry' )
     call mpp_define_layout( (/1,nx,1,ny/), npes, layout )
     call mpp_define_domains( (/1,nx,1,ny/), layout, domain, whalo=whalo, ehalo=ehalo,   &
            shalo=shalo, nhalo=nhalo, xflags=FOLD_WEST_EDGE, yflags=CYCLIC_GLOBAL_DOMAIN, &
            name=domain_type, symmetry = is_symmetry  )
     call fill_folded_west_halo(globalr4, 0, 0, 0, 0, 1)
   case( 'Folded-east', 'Folded-east symmetry' )
     call mpp_define_layout( (/1,nx,1,ny/), npes, layout )
     call mpp_define_domains( (/1,nx,1,ny/), layout, domain, whalo=whalo, ehalo=ehalo,   &
            shalo=shalo, nhalo=nhalo, xflags=FOLD_EAST_EDGE, yflags=CYCLIC_GLOBAL_DOMAIN, &
            name=domain_type, symmetry = is_symmetry  )
     call fill_folded_east_halo(globalr4, 0, 0, 0, 0, 1)
   case( 'Folded xy_halo' )
     call mpp_define_layout( (/1,nx,1,ny/), npes, layout )
     call mpp_define_domains( (/1,nx,1,ny/), layout, domain, xhalo=xhalo, yhalo=yhalo,   &
            xflags=CYCLIC_GLOBAL_DOMAIN, yflags=FOLD_NORTH_EDGE, name=domain_type, symmetry = is_symmetry)
       globalr4(1-xhalo:0,                1:ny,:) = globalr4(nx-xhalo+1:nx,                   1:ny,:)
       globalr4(nx+1:nx+xhalo,            1:ny,:) = globalr4(1:xhalo,                         1:ny,:)
       globalr4(1-xhalo:nx+xhalo,ny+1:ny+yhalo,:) = globalr4(nx+xhalo:1-xhalo:-1, ny:ny-yhalo+1:-1,:)
   case( 'Masked', 'Masked symmetry' )
     ! with fold and cyclic, assign to npes+1 and mask out the top-rightdomain
     call mpp_define_layout( (/1,nx,1,ny/), npes+1, layout )
     allocate( maskmap(layout(1),layout(2)) )
     maskmap(:,:) = .TRUE.; maskmap(layout(1),layout(2)) = .FALSE.
     call mpp_define_domains( (/1,nx,1,ny/), layout, domain, whalo=whalo, ehalo=ehalo,   &
            shalo=shalo, nhalo=nhalo, xflags=CYCLIC_GLOBAL_DOMAIN, yflags=FOLD_NORTH_EDGE, &
            maskmap=maskmap, name=domain_type, symmetry = is_symmetry  )
     deallocate(maskmap)
     ! we need to zero out the globalr4 data on the missing domain.
     ! this logic assumes top-right, in an even division
     if ( mod(nx,layout(1)).NE.0 .OR. mod(ny,layout(2)).NE.0) call mpp_error( FATAL, &
      'test_halo_update_r4: test for masked domains needs (nx,ny) to divide evenly on npes+1 PEs.')
       globalr4(nx-nx/layout(1)+1:nx,ny-ny/layout(2)+1:ny,:) = 0
     call fill_folded_north_halo(globalr4, 0, 0, 0, 0, 1)
   case default
     call mpp_error( FATAL, 'test_halo_update_r4: '//domain_type//' is not a valid test.')
   end select
   ! define the arrays
   call mpp_get_compute_domain( domain, is,  ie,  js,  je  )
   call mpp_get_data_domain( domain, isd, ied, jsd, jed )
   allocate(xr4(isd:ied,jsd:jed,nz) )
   allocate(x1r4(isd:ied,jsd:jed,nz) )
   allocate(x2r4(isd:ied,jsd:jed,nz) )
   allocate(x3r4(isd:ied,jsd:jed,nz) )
   allocate(x4r4(isd:ied,jsd:jed,nz) )
   xr4 = 0.
   xr4 (is:ie,js:je,:) = globalr4(is:ie,js:je,:)
   x1r4 = xr4; x2r4 = xr4; x3r4 = xr4; x4r4 = xr4
   ! update the halo region
   id = mpp_clock_id( domain_type, flags=MPP_CLOCK_SYNC+MPP_CLOCK_DETAILED )
   call mpp_clock_begin(id)
   call mpp_update_domains( xr4, domain )
   call mpp_clock_end  (id)
   call compare_checksums( xr4, globalr4(isd:ied,jsd:jed,:), domain_type )
   ! update part of the halo region
   id = mpp_clock_id( domain_type//' partial', flags=MPP_CLOCK_SYNC+MPP_CLOCK_DETAILED )
   call mpp_clock_begin(id)
   call mpp_update_domains( x1r4, domain, NUPDATE+EUPDATE, complete=.false. )
   call mpp_update_domains( x2r4, domain, NUPDATE+EUPDATE, complete=.false. )
   call mpp_update_domains( x3r4, domain, NUPDATE+EUPDATE, complete=.false. )
   call mpp_update_domains( x4r4, domain, NUPDATE+EUPDATE, complete=.true. )
   call mpp_clock_end  (id)
   call compare_checksums( x1r4(is:ied,js:jed,:), globalr4(is:ied,js:jed,:), domain_type//' partial x1r4' )
   call compare_checksums( x2r4(is:ied,js:jed,:), globalr4(is:ied,js:jed,:), domain_type//' partial x2r4' )
   call compare_checksums( x3r4(is:ied,js:jed,:), globalr4(is:ied,js:jed,:), domain_type//' partial x3r4' )
   call compare_checksums( x4r4(is:ied,js:jed,:), globalr4(is:ied,js:jed,:), domain_type//' partial x4r4' )

   !--- test vector update for FOLDED and MASKED case.
   if(domain_type == 'Simple' .or. domain_type == 'Simple symmetry' .or. domain_type == 'Cyclic' .or. &
    & domain_type == 'Cyclic symmetry') then
      deallocate(xr4,x1r4,x2r4,x3r4,x4r4)
      return
   end if

   !------------------------------------------------------------------
   !              vector update : BGRID_NE
   !------------------------------------------------------------------
   shift = 0
   if (is_symmetry) then
     shift = 1
     deallocate(globalr4)
     allocate(globalr4(1-whalo:nx+ehalo+shift,1-shalo:ny+nhalo+shift,nz) )
     globalr4 = 0.0
     do k = 1,nz
       do j = 1,ny+1
         do i = 1,nx+1
           globalr4(i,j,k) = k + i*1e-3 + j*1e-6
         end do
       end do
     end do
     if (domain_type == 'Masked symmetry') then
       globalr4(nx-nx/layout(1)+1:nx+1,ny-ny/layout(2)+1:ny+1,:) = 0
     endif
     deallocate(xr4, x1r4, x2r4, x3r4, x4r4)
     allocate( xr4(isd:ied+1,jsd:jed+1,nz) )
     allocate( x1r4(isd:ied+1,jsd:jed+1,nz) )
     allocate( x2r4(isd:ied+1,jsd:jed+1,nz) )
     allocate( x3r4(isd:ied+1,jsd:jed+1,nz) )
     allocate( x4r4(isd:ied+1,jsd:jed+1,nz) )
   endif

   folded_south = .false.
   folded_west  = .false.
   folded_east  = .false.
   select case (domain_type)
   case ('Folded-north', 'Masked')
     ! fill in folded north edge, cyclic east and west edge
     call fill_folded_north_halo(globalr4, 1, 1, 0, 0, -1)
   case ('Folded xy_halo')
     ! fill in folded north edge, cyclic east and west edge
     globalr4(1-xhalo:0,                  1:ny,:) =  globalr4(nx-xhalo+1:nx,                     1:ny,:)
     globalr4(nx+1:nx+xhalo,              1:ny,:) =  globalr4(1:xhalo,                           1:ny,:)
     globalr4(1-xhalo:nx+xhalo-1,ny+1:ny+yhalo,:) = -globalr4(nx+xhalo-1:1-xhalo:-1,ny-1:ny-yhalo:-1,:)
     globalr4(nx+xhalo,          ny+1:ny+yhalo,:) = -globalr4(nx-xhalo,             ny-1:ny-yhalo:-1,:)
   case ('Folded-north symmetry', 'Masked symmetry' )
     call fill_folded_north_halo(globalr4, 1, 1, 1, 1, -1)
   case ('Folded-south', 'Folded-south symmetry' )
     folded_south = .true.
     call fill_folded_south_halo(globalr4, 1, 1, shift, shift, -1)
     if(.NOT. is_symmetry) globalr4(:,0,:) = 0
   case ('Folded-west', 'Folded-west symmetry' )
     folded_west = .true.
     call fill_folded_west_halo(globalr4, 1, 1, shift, shift, -1)
     if(.NOT. is_symmetry) globalr4(0,:,:) = 0
   case ('Folded-east', 'Folded-east symmetry' )
     folded_east = .true.
     call fill_folded_east_halo(globalr4, 1, 1, shift, shift, -1)
   case default
     call mpp_error( FATAL, 'TEST_MPP_DOMAINS: no such test: '//domain_type )
   end select

   xr4 = 0.0
   xr4(is:ie+shift,js:je+shift,:) = globalr4(is:ie+shift,js:je+shift,:)
   !set up yr4 array
   allocate( yr4 (isd:ied+shift,jsd:jed+shift,nz) )
   allocate( y1r4(isd:ied+shift,jsd:jed+shift,nz) )
   allocate( y2r4(isd:ied+shift,jsd:jed+shift,nz) )
   allocate( y3r4(isd:ied+shift,jsd:jed+shift,nz) )
   allocate( y4r4(isd:ied+shift,jsd:jed+shift,nz) )
   yr4 = xr4; x1r4 = xr4; x2r4 = xr4; x3r4 = xr4; x4r4 = xr4
   yr4 = xr4; y1r4 = xr4; y2r4 = xr4; y3r4 = xr4; y4r4 = xr4

   id = mpp_clock_id( domain_type//' vector BGRID_NE', flags=MPP_CLOCK_SYNC+MPP_CLOCK_DETAILED )
   call mpp_clock_begin(id)
   call mpp_update_domains( xr4,  yr4,  domain, gridtype=BGRID_NE)
   call mpp_update_domains( x1r4, y1r4, domain, gridtype=BGRID_NE, complete=.false. )
   call mpp_update_domains( x2r4, y2r4, domain, gridtype=BGRID_NE, complete=.false. )
   call mpp_update_domains( x3r4, y3r4, domain, gridtype=BGRID_NE, complete=.false. )
   call mpp_update_domains( x4r4, y4r4, domain, gridtype=BGRID_NE, complete=.true.  )
   call mpp_clock_end  (id)

   ! redundant points must be equal and opposite
   if(folded_south) then
     globalr4(nx/2+shift,            shift,:) = 0.  !pole points must have 0 velocity
     globalr4(nx+shift  ,            shift,:) = 0.  !pole points must have 0 velocity
     globalr4(nx/2+1+shift:nx-1+shift,shift,:) = -globalr4(nx/2-1+shift:1+shift:-1, shift,:)
     globalr4(1-whalo:shift,         shift,:) = -globalr4(nx-whalo+1:nx+shift,     shift,:)
     globalr4(nx+1+shift:nx+ehalo+shift,shift,:) = -globalr4(1+shift:ehalo+shift,   shift,:)

     if(shalo >0) globalr4(shift,shift,:) = 0.0  !pole points must have 0 velocity
   else if(folded_west) then
     globalr4(shift, ny/2+shift, :) = 0.0 !pole points must have 0 velocity
     globalr4(shift, ny+shift,   :) = 0.0 !pole points must have 0 velocity
     globalr4(shift, ny/2+1+shift:ny-1+shift,:) = -globalr4(shift, ny/2-1+shift:1+shift:-1,:)
     globalr4(shift, 1-shalo:shift,          :) = -globalr4(shift, ny-shalo+1:ny+shift,    :)
     globalr4(shift, ny+1+shift:ny+nhalo+shift,:) = -globalr4(shift, 1+shift:nhalo+shift,  :)
     !--- the following will fix the +0/-0 problem on altix
     if(whalo>0) globalr4(shift, shift, :) = 0.0  !pole points must have 0 velocity
   else if(folded_east) then
     globalr4(nx+shift, ny/2+shift, :) = 0.0 !pole points must have 0 velocity
     globalr4(nx+shift, ny+shift,   :) = 0.0 !pole points must have 0 velocity
     globalr4(nx+shift, ny/2+1+shift:ny-1+shift,   :) = -globalr4(nx+shift, ny/2-1+shift:1+shift:-1, :)
     globalr4(nx+shift, 1-shalo:shift,             :) = -globalr4(nx+shift, ny-shalo+1:ny+shift,     :)
     globalr4(nx+shift, ny+1+shift:ny+nhalo+shift, :) = -globalr4(nx+shift, 1+shift:nhalo+shift,     :)
     if(ehalo >0) globalr4(nx+shift, shift, :) = 0.0  !pole points must have 0 velocity
   else
      globalr4(nx/2+shift,                ny+shift,:) = 0.0  !pole points must have 0 velocity
      globalr4(nx+shift  ,                ny+shift,:) = 0.0  !pole points must have 0 velocity
      globalr4(nx/2+1+shift:nx-1+shift,   ny+shift,:) = -globalr4(nx/2-1+shift:1+shift:-1, ny+shift,:)
      if(domain_type == 'Folded xy_halo') then
        globalr4(1-xhalo:shift,             ny+shift,:) = -globalr4(nx-xhalo+1:nx+shift,     ny+shift,:)
        globalr4(nx+1+shift:nx+xhalo+shift, ny+shift,:) = -globalr4(1+shift:xhalo+shift,     ny+shift,:)
      else
        globalr4(1-whalo:shift,             ny+shift,:) = -globalr4(nx-whalo+1:nx+shift,     ny+shift,:)
        globalr4(nx+1+shift:nx+ehalo+shift, ny+shift,:) = -globalr4(1+shift:ehalo+shift,     ny+shift,:)
      end if
      !--- the following will fix the +0/-0 problem on altix
      if(nhalo >0) globalr4(shift,ny+shift,:) = 0.0  !pole points must have 0 velocity
   endif

   call compare_checksums( xr4,  globalr4(isd:ied+shift,jsd:jed+shift,:), domain_type//' BGRID_NE xr4' )
   call compare_checksums( yr4,  globalr4(isd:ied+shift,jsd:jed+shift,:), domain_type//' BGRID_NE yr4' )
   call compare_checksums( x1r4, globalr4(isd:ied+shift,jsd:jed+shift,:), domain_type//' BGRID_NE x1r4' )
   call compare_checksums( x2r4, globalr4(isd:ied+shift,jsd:jed+shift,:), domain_type//' BGRID_NE x2r4' )
   call compare_checksums( x3r4, globalr4(isd:ied+shift,jsd:jed+shift,:), domain_type//' BGRID_NE x3r4' )
   call compare_checksums( x4r4, globalr4(isd:ied+shift,jsd:jed+shift,:), domain_type//' BGRID_NE x4r4' )
   call compare_checksums( y1r4, globalr4(isd:ied+shift,jsd:jed+shift,:), domain_type//' BGRID_NE y1r4' )
   call compare_checksums( y2r4, globalr4(isd:ied+shift,jsd:jed+shift,:), domain_type//' BGRID_NE y2r4' )
   call compare_checksums( y3r4, globalr4(isd:ied+shift,jsd:jed+shift,:), domain_type//' BGRID_NE y3r4' )
   call compare_checksums( y4r4, globalr4(isd:ied+shift,jsd:jed+shift,:), domain_type//' BGRID_NE y4r4' )

   deallocate(globalr4, xr4, x1r4, x2r4, x3r4, x4r4, yr4, y1r4, y2r4, y3r4, y4r4)
   !------------------------------------------------------------------
   !              vector update : CGRID_NE
   !------------------------------------------------------------------
   !--- global1r4 is x-component and global2r4 is y-component
   if(domain_type == 'Folded xy_halo') then
     allocate(global1r4(1-xhalo:nx+xhalo, 1-yhalo:ny+yhalo, nz))
     allocate(global2r4(1-xhalo:nx+xhalo, 1-yhalo:ny+yhalo, nz))
   else
     allocate(global1r4(1-whalo:nx+ehalo+shift, 1-shalo:ny+nhalo, nz))
     allocate(global2r4(1-whalo:nx+ehalo, 1-shalo:ny+nhalo+shift, nz))
   end if
   allocate(xr4 (isd:ied+shift,jsd:jed,nz), yr4 (isd:ied,jsd:jed+shift,nz) )
   allocate(x1r4(isd:ied+shift,jsd:jed,nz), y1r4(isd:ied,jsd:jed+shift,nz) )
   allocate(x2r4(isd:ied+shift,jsd:jed,nz), y2r4(isd:ied,jsd:jed+shift,nz) )
   allocate(x3r4(isd:ied+shift,jsd:jed,nz), y3r4(isd:ied,jsd:jed+shift,nz) )
   allocate(x4r4(isd:ied+shift,jsd:jed,nz), y4r4(isd:ied,jsd:jed+shift,nz) )

   global1r4 = 0.0
   global2r4 = 0.0
   do k = 1,nz
     do j = 1,ny
       do i = 1,nx+shift
         global1r4(i,j,k) = k + i*1e-3 + j*1e-6
       end do
     end do
     do j = 1,ny+shift
       do i = 1,nx
         global2r4(i,j,k) = k + i*1e-3 + j*1e-6
       end do
     end do
   end do

   if (domain_type == 'Masked' .or. domain_type == 'Masked symmetry') then
     global1r4(nx-nx/layout(1)+1:nx+shift,ny-ny/layout(2)+1:ny,:) = 0
     global2r4(nx-nx/layout(1)+1:nx,ny-ny/layout(2)+1:ny+shift,:) = 0
   end if

   select case (domain_type)
   case ('Folded-north', 'Masked')
     !fill in folded north edge, cyclic east and west edge
     call fill_folded_north_halo(global1r4, 1, 0, 0, 0, -1)
     call fill_folded_north_halo(global2r4, 0, 1, 0, 0, -1)
   case ('Folded xy_halo')
     global1r4(1-xhalo:0,                   1:ny,:) =  global1r4(nx-xhalo+1:nx,                     1:ny,:)
     global1r4(nx+1:nx+xhalo,               1:ny,:) =  global1r4(1:xhalo,                           1:ny,:)
     global2r4(1-xhalo:0,                   1:ny,:) =  global2r4(nx-xhalo+1:nx,                     1:ny,:)
     global2r4(nx+1:nx+xhalo,               1:ny,:) =  global2r4(1:xhalo,                           1:ny,:)
     global1r4(1-xhalo:nx+xhalo-1, ny+1:ny+yhalo,:) = -global1r4(nx+xhalo-1:1-xhalo:-1, ny:ny-yhalo+1:-1,:)
     global1r4(nx+xhalo,           ny+1:ny+yhalo,:) = -global1r4(nx-xhalo,              ny:ny-yhalo+1:-1,:)
     global2r4(1-xhalo:nx+xhalo,   ny+1:ny+yhalo,:) = -global2r4(nx+xhalo:1-xhalo:-1,   ny-1:ny-yhalo:-1,:)
   case ('Folded-north symmetry')
     call fill_folded_north_halo(global1r4, 1, 0, 1, 0, -1)
     call fill_folded_north_halo(global2r4, 0, 1, 0, 1, -1)
   case ('Folded-south', 'Folded-south symmetry')
     call fill_folded_south_halo(global1r4, 1, 0, shift, 0, -1)
     call fill_folded_south_halo(global2r4, 0, 1, 0, shift, -1)
     if(.NOT. is_symmetry) global2r4(:,0,:) = 0
   case ('Folded-west', 'Folded-west symmetry')
     call fill_folded_west_halo(global1r4, 1, 0, shift, 0, -1)
     call fill_folded_west_halo(global2r4, 0, 1, 0, shift, -1)
     if(.NOT. is_symmetry) global1r4(0,:,:) = 0
   case ('Folded-east', 'Folded-east symmetry')
     call fill_folded_east_halo(global1r4, 1, 0, shift, 0, -1)
     call fill_folded_east_halo(global2r4, 0, 1, 0, shift, -1)
   case default
     call mpp_error( FATAL, 'TEST_MPP_DOMAINS: no such test: '//domain_type )
   end select

   xr4 = 0.0; yr4 = 0.0
   xr4(is:ie+shift,js:je,      :) = global1r4(is:ie+shift,js:je,      :)
   yr4(is:ie      ,js:je+shift,:) = global2r4(is:ie,      js:je+shift,:)
   x1r4 = xr4; x2r4 = xr4; x3r4 = xr4; x4r4 = xr4
   y1r4 = yr4; y2r4 = yr4; y3r4 = yr4; y4r4 = yr4

   id = mpp_clock_id( domain_type//' vector CGRID_NE', flags=MPP_CLOCK_SYNC+MPP_CLOCK_DETAILED )
   call mpp_clock_begin(id)
   call mpp_update_domains( xr4,  yr4,  domain, gridtype=CGRID_NE)
   call mpp_update_domains( x1r4, y1r4, domain, gridtype=CGRID_NE, complete=.false. )
   call mpp_update_domains( x2r4, y2r4, domain, gridtype=CGRID_NE, complete=.false. )
   call mpp_update_domains( x3r4, y3r4, domain, gridtype=CGRID_NE, complete=.false. )
   call mpp_update_domains( x4r4, y4r4, domain, gridtype=CGRID_NE, complete=.true.  )
   call mpp_clock_end  (id)

   ! redundant points must be equal and opposite
   if(folded_south) then
     global2r4(nx/2+1:nx, shift,:) = -global2r4(nx/2:1:-1, shift,:)
     global2r4(1-whalo:0, shift,:) = -global2r4(nx-whalo+1:nx, shift,:)
     global2r4(nx+1:nx+ehalo,shift,:) = -global2r4(1:ehalo, shift,:)
   else if(folded_west) then
     global1r4(shift, ny/2+1:ny, :) = -global1r4(shift, ny/2:1:-1, :)
     global1r4(shift, 1-shalo:0, :) = -global1r4(shift, ny-shalo+1:ny,:)
     global1r4(shift, ny+1:ny+nhalo,:) = -global1r4(shift, 1:nhalo, :)
   else if(folded_east) then
     global1r4(nx+shift, ny/2+1:ny,     :) = -global1r4(nx+shift, ny/2:1:-1,     :)
     global1r4(nx+shift, 1-shalo:0,     :) = -global1r4(nx+shift, ny-shalo+1:ny, :)
     global1r4(nx+shift, ny+1:ny+nhalo, :) = -global1r4(nx+shift, 1:nhalo,       :)
   else
     global2r4(nx/2+1:nx,     ny+shift,:) = -global2r4(nx/2:1:-1, ny+shift,:)
     if (domain_type == 'Folded xy_halo') then
       global2r4(1-xhalo:0,     ny+shift,:) = -global2r4(nx-xhalo+1:nx, ny+shift,:)
       global2r4(nx+1:nx+xhalo, ny+shift,:) = -global2r4(1:xhalo,       ny+shift,:)
     else
       global2r4(1-whalo:0,     ny+shift,:) = -global2r4(nx-whalo+1:nx, ny+shift,:)
       global2r4(nx+1:nx+ehalo, ny+shift,:) = -global2r4(1:ehalo,       ny+shift,:)
     end if
   endif

   call compare_checksums( xr4,  global1r4(isd:ied+shift,jsd:jed,      :), domain_type//' CGRID_NE xr4' )
   call compare_checksums( yr4,  global2r4(isd:ied,      jsd:jed+shift,:), domain_type//' CGRID_NE yr4' )
   call compare_checksums( x1r4, global1r4(isd:ied+shift,jsd:jed,      :), domain_type//' CGRID_NE x1r4' )
   call compare_checksums( x2r4, global1r4(isd:ied+shift,jsd:jed,      :), domain_type//' CGRID_NE x2r4' )
   call compare_checksums( x3r4, global1r4(isd:ied+shift,jsd:jed,      :), domain_type//' CGRID_NE x3r4' )
   call compare_checksums( x4r4, global1r4(isd:ied+shift,jsd:jed,      :), domain_type//' CGRID_NE x4r4' )
   call compare_checksums( y1r4, global2r4(isd:ied,      jsd:jed+shift,:), domain_type//' CGRID_NE y1r4' )
   call compare_checksums( y2r4, global2r4(isd:ied,      jsd:jed+shift,:), domain_type//' CGRID_NE y2r4' )
   call compare_checksums( y3r4, global2r4(isd:ied,      jsd:jed+shift,:), domain_type//' CGRID_NE y3r4' )
   call compare_checksums( y4r4, global2r4(isd:ied,      jsd:jed+shift,:), domain_type//' CGRID_NE y4r4' )

   deallocate(global1r4, global2r4, xr4, x1r4, x2r4, x3r4, x4r4, yr4, y1r4, y2r4, y3r4, y4r4)

 end subroutine test_halo_update_r4

 !> test a domain update of a 64-bit 3D array on a 9-pe subset of total allotted pes
 !> @note requires at least 16 pes
 subroutine test_subset_update_r8( )
   real(kind=r8_kind), allocatable, dimension(:,:,:) :: x
   type(domain2D) :: domain
   real(kind=r8_kind), allocatable :: global(:,:,:)
   integer              :: i, xhalo, yhalo
   integer              :: is, ie, js, je, isd, ied, jsd, jed
   integer :: pes9(9)=(/1,2,4,6,8,10,12,13,15/)
   integer :: ni, nj
   integer :: pe, npes

   pe = mpp_pe()
   npes = mpp_npes()

   call mpp_declare_pelist(pes9)
   if(any(mpp_pe()==pes9)) then
     call mpp_set_current_pelist(pes9)
     layout = (/3,3/)
     ni = 3; nj =3
     call mpp_define_domains((/1,ni,1,nj/), layout, domain, xhalo=1 &
       &, yhalo=1, xflags=CYCLIC_GLOBAL_DOMAIN, yflags&
       &=CYCLIC_GLOBAL_DOMAIN, name='subset domain')
     call mpp_get_compute_domain(domain, is, ie, js, je)
     print*, "pe=", mpp_pe(), is, ie, js, je

     allocate(global(0:ni+1,0:nj+1,nz) )

     global = 0
     do k = 1,nz
       do j = 1,nj
         do i = 1,ni
           global(i,j,k) = k + i*1e-3 + j*1e-6
         end do
       end do
     end do

     global(0,      1:nj,:) = global(ni,     1:nj,:)
     global(ni+1,   1:nj,:) = global(1,      1:nj,:)
     global(0:ni+1, 0,   :) = global(0:ni+1, nj,  :)
     global(0:ni+1, nj+1,:) = global(0:ni+1, 1,   :)

     ! set up x array
     call mpp_get_compute_domain( domain, is,  ie,  js,  je  )
     call mpp_get_data_domain   ( domain, isd, ied, jsd, jed )
     allocate( x (isd:ied,jsd:jed,nz) )

     x(:,:,:) = 0.0
     x (is:ie,js:je,:) = global(is:ie,js:je,:)

     ! full update
     call mpp_update_domains(x, domain)
     call compare_checksums(x, global(isd:ied,jsd:jed,:), '64-bit array 9 pe subset')

     deallocate(x, global)
     call mpp_deallocate_domain(domain)
   endif

   call mpp_set_current_pelist()

  end subroutine test_subset_update_r8

 !> test a domain update of a 32-bit 3D array on a 9-pe subset of total allotted pes
 !> @note requires at least 16 pes
 subroutine test_subset_update_r4( )
   real(kind=r4_kind), allocatable, dimension(:,:,:) :: x
   type(domain2D) :: domain
   real(kind=r4_kind), allocatable :: global(:,:,:)
   integer              :: i, xhalo, yhalo
   integer              :: is, ie, js, je, isd, ied, jsd, jed
   integer :: pes9(9)=(/1,2,4,6,8,10,12,13,15/)
   integer :: ni, nj
   integer :: pe, npes

   pe = mpp_pe()
   npes = mpp_npes()

   call mpp_declare_pelist(pes9)
   if(any(mpp_pe()==pes9)) then
     call mpp_set_current_pelist(pes9)
     layout = (/3,3/)
     ni = 3; nj =3
     call mpp_define_domains((/1,ni,1,nj/), layout, domain, xhalo=1 &
       &, yhalo=1, xflags=CYCLIC_GLOBAL_DOMAIN, yflags&
       &=CYCLIC_GLOBAL_DOMAIN, name='subset domain')
     call mpp_get_compute_domain(domain, is, ie, js, je)
     print*, "pe=", mpp_pe(), is, ie, js, je

     allocate(global(0:ni+1,0:nj+1,nz) )

     global = 0
     do k = 1,nz
       do j = 1,nj
         do i = 1,ni
           global(i,j,k) = k + i*1e-3 + j*1e-6
         end do
       end do
     end do

     global(0,      1:nj,:) = global(ni,     1:nj,:)
     global(ni+1,   1:nj,:) = global(1,      1:nj,:)
     global(0:ni+1, 0,   :) = global(0:ni+1, nj,  :)
     global(0:ni+1, nj+1,:) = global(0:ni+1, 1,   :)

     ! set up x array
     call mpp_get_compute_domain( domain, is,  ie,  js,  je  )
     call mpp_get_data_domain   ( domain, isd, ied, jsd, jed )
     allocate( x (isd:ied,jsd:jed,nz) )

     x(:,:,:) = 0.0
     x (is:ie,js:je,:) = global(is:ie,js:je,:)

     ! full update
     call mpp_update_domains(x, domain)
     call compare_checksums(x, global(isd:ied,jsd:jed,:), '32-bit array on 9 pe subset')

     deallocate(x, global)
     call mpp_deallocate_domain(domain)
   endif

   call mpp_set_current_pelist()

  end subroutine test_subset_update_r4

end module test_mpp_update_domains_real
