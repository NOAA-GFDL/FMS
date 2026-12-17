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

! for any debug prints
#ifndef DEBUG_REDUCT
#define DEBUG_REDUCT .false.
#endif

!> @brief Do the time_none reduction method (i.e copy the correct portion of the input data)
subroutine DO_TIME_NONE_ (data_out, data_in, mask, is_masked, bounds_in, bounds_out, missing_value, on_device)
  real(FMS_TRM_KIND_),       intent(inout) :: data_out(:,:,:,:,:) !< output data
  real(FMS_TRM_KIND_),       intent(in)    :: data_in(:,:,:,:)    !< data to update the buffer with
  logical,                   intent(in)    :: mask(:,:,:,:)       !< mask
  logical,                   intent(in)    :: is_masked           !< .True. if the field is using a mask
  type(fmsDiagIbounds_type), intent(in)    :: bounds_in           !< indices indicating the correct portion
                                                                  !! of the input buffer
  type(fmsDiagIbounds_type), intent(in)    :: bounds_out          !< indices indicating the correct portion
                                                                  !! of the output buffer
  real(FMS_TRM_KIND_),       intent(in)    :: missing_value       !< Missing_value for data points that are masked
  logical, optional,         intent(in)    :: on_device           !< If true, the data and the buffer are on the
                                                                  !! OpenMP device and the update is done there

  integer :: is_in, ie_in, js_in, je_in, ks_in, ke_in       !< Starting and ending indices of each dimention for
                                                            !! the input buffer
  integer :: is_out, ie_out, js_out, je_out, ks_out, ke_out !< Starting and ending indices of each dimention for
                                                            !! the output buffer
  integer :: i, j, k, l, nl !< For looping
  logical :: dev            !< .True. if the update is done on the device

  dev = .false.
  if (present(on_device)) dev = on_device
  nl = size(data_out, 4)
  is_out = bounds_out%get_imin()
  ie_out = bounds_out%get_imax()
  js_out = bounds_out%get_jmin()
  je_out = bounds_out%get_jmax()
  ks_out = bounds_out%get_kmin()
  ke_out = bounds_out%get_kmax()

  is_in = bounds_in%get_imin()
  ie_in = bounds_in%get_imax()
  js_in = bounds_in%get_jmin()
  je_in = bounds_in%get_jmax()
  ks_in = bounds_in%get_kmin()
  ke_in = bounds_in%get_kmax()

  if (is_masked) then
    !$omp target teams loop collapse(4) if(dev)
    do l = 1, nl
      do k = 0, ke_out - ks_out
        do j = 0, je_out - js_out
          do i = 0, ie_out - is_out
            if (mask(is_in + i, js_in + j, ks_in + k, l)) then
              data_out(is_out + i, js_out + j, ks_out + k, l, 1) = data_in(is_in + i, js_in + j, ks_in + k, l)
            else
              data_out(is_out + i, js_out + j, ks_out + k, l, 1) = missing_value
            endif
          enddo
        enddo
      enddo
    enddo
  else
    !$omp target teams loop collapse(4) if(dev)
    do l = 1, nl
      do k = 0, ke_out - ks_out
        do j = 0, je_out - js_out
          do i = 0, ie_out - is_out
            data_out(is_out + i, js_out + j, ks_out + k, l, 1) = data_in(is_in + i, js_in + j, ks_in + k, l)
          enddo
        enddo
      enddo
    enddo
  endif

end subroutine DO_TIME_NONE_

!> @brief Do the time_min reduction method (i.e maintain the minimum value of the averaging time)
subroutine DO_TIME_MIN_ (data_out, data_in, mask, is_masked, bounds_in, bounds_out, missing_value, on_device)
  real(FMS_TRM_KIND_),       intent(inout) :: data_out(:,:,:,:,:) !< output data
  real(FMS_TRM_KIND_),       intent(in)    :: data_in(:,:,:,:)    !< data to update the buffer with
  logical,                   intent(in)    :: mask(:,:,:,:)       !< mask
  logical,                   intent(in)    :: is_masked           !< .True. if the field is using a mask
  type(fmsDiagIbounds_type), intent(in)    :: bounds_in           !< indices indicating the correct portion
                                                                  !! of the input buffer
  type(fmsDiagIbounds_type), intent(in)    :: bounds_out          !< indices indicating the correct portion
                                                                  !! of the output buffer
  real(FMS_TRM_KIND_),       intent(in)    :: missing_value       !< Missing_value for data points that are masked
  logical, optional,         intent(in)    :: on_device           !< If true, the data and the buffer are on the
                                                                  !! OpenMP device and the update is done there

  integer :: is_in, ie_in, js_in, je_in, ks_in, ke_in       !< Starting and ending indices of each dimention for
                                                            !! the input buffer
  integer :: is_out, ie_out, js_out, je_out, ks_out, ke_out !< Starting and ending indices of each dimention for
                                                            !! the output buffer

  integer :: i, j, k, l !< For looping
  logical :: dev            !< .True. if the update is done on the device

  dev = .false.
  if (present(on_device)) dev = on_device

  is_out = bounds_out%get_imin()
  ie_out = bounds_out%get_imax()
  js_out = bounds_out%get_jmin()
  je_out = bounds_out%get_jmax()
  ks_out = bounds_out%get_kmin()
  ke_out = bounds_out%get_kmax()

  is_in = bounds_in%get_imin()
  ie_in = bounds_in%get_imax()
  js_in = bounds_in%get_jmin()
  je_in = bounds_in%get_jmax()
  ks_in = bounds_in%get_kmin()
  ke_in = bounds_in%get_kmax()

  !> Separated this loops for performance. If is_masked = .false. (i.e "mask" and "rmask" were never passed in)
  !! then mask will always be .True. so the if (mask) is redudant.
  if (is_masked) then
    !$omp target teams loop collapse(4) if(dev)
    do l = 0, size(data_out, 4) - 1
      do k = 0, ke_out - ks_out
        do j = 0, je_out - js_out
          do i = 0, ie_out - is_out
            if (mask(is_in + i, js_in + j, ks_in + k, l + 1)) then
              if (data_out(is_out + i, js_out + j, ks_out + k, l + 1, 1) .gt. &
                data_in(is_in + i, js_in + j, ks_in + k, l + 1) ) then
                  data_out(is_out + i, js_out + j, ks_out + k, l + 1, 1) = &
                    data_in(is_in +i, js_in + j, ks_in + k, l + 1)
              endif
            else
              data_out(is_out + i, js_out + j, ks_out + k, l + 1, 1) = missing_value
            endif
          enddo
        enddo
      enddo
    enddo
  else
    !$omp target teams loop collapse(4) if(dev)
    do l = 0, size(data_out, 4) - 1
      do k = 0, ke_out - ks_out
        do j = 0, je_out - js_out
          do i = 0, ie_out - is_out
            if (data_out(is_out + i, js_out + j, ks_out + k, l + 1, 1) .gt. &
              data_in(is_in + i, js_in + j, ks_in + k, l + 1) ) then
                data_out(is_out + i, js_out + j, ks_out + k, l + 1, 1) = &
                  data_in(is_in +i, js_in + j, ks_in + k, l + 1)
            endif
          enddo
        enddo
      enddo
    enddo
  endif

end subroutine DO_TIME_MIN_

!> @brief Do the time_max reduction method (i.e maintain the maximum value of the averaging time)
subroutine DO_TIME_MAX_ (data_out, data_in, mask, is_masked, bounds_in, bounds_out, missing_value, on_device)
  real(FMS_TRM_KIND_),       intent(inout) :: data_out(:,:,:,:,:) !< output data
  real(FMS_TRM_KIND_),       intent(in)    :: data_in(:,:,:,:)    !< data to update the buffer with
  logical,                   intent(in)    :: mask(:,:,:,:)       !< mask
  logical,                   intent(in)    :: is_masked           !< .True. if the field is using a mask
  type(fmsDiagIbounds_type), intent(in)    :: bounds_in           !< indices indicating the correct portion
                                                                  !! of the input buffer
  type(fmsDiagIbounds_type), intent(in)    :: bounds_out          !< indices indicating the correct portion
                                                                  !! of the output buffer
  real(FMS_TRM_KIND_),       intent(in)    :: missing_value       !< Missing_value for data points that are masked
  logical, optional,         intent(in)    :: on_device           !< If true, the data and the buffer are on the
                                                                  !! OpenMP device and the update is done there

  integer :: is_in, ie_in, js_in, je_in, ks_in, ke_in       !< Starting and ending indices of each dimention for
                                                            !! the input buffer
  integer :: is_out, ie_out, js_out, je_out, ks_out, ke_out !< Starting and ending indices of each dimention for
                                                            !! the output buffer

  integer :: i, j, k, l !< For looping
  logical :: dev            !< .True. if the update is done on the device

  dev = .false.
  if (present(on_device)) dev = on_device

  is_out = bounds_out%get_imin()
  ie_out = bounds_out%get_imax()
  js_out = bounds_out%get_jmin()
  je_out = bounds_out%get_jmax()
  ks_out = bounds_out%get_kmin()
  ke_out = bounds_out%get_kmax()

  is_in = bounds_in%get_imin()
  ie_in = bounds_in%get_imax()
  js_in = bounds_in%get_jmin()
  je_in = bounds_in%get_jmax()
  ks_in = bounds_in%get_kmin()
  ke_in = bounds_in%get_kmax()

  !> Separated this loops for performance. If is_masked = .false. (i.e "mask" and "rmask" were never passed in)
  !! then mask will always be .True. so the if (mask) is redudant.
  if (is_masked) then
    !$omp target teams loop collapse(4) if(dev)
    do l = 0, size(data_out, 4) - 1
      do k = 0, ke_out - ks_out
        do j = 0, je_out - js_out
          do i = 0, ie_out - is_out
            if (mask(is_in + i, js_in + j, ks_in + k, l + 1)) then
              if (data_out(is_out + i, js_out + j, ks_out + k, l + 1, 1) .lt. &
                data_in(is_in + i, js_in + j, ks_in + k, l + 1) ) then
                  data_out(is_out + i, js_out + j, ks_out + k, l + 1, 1) = &
                    data_in(is_in +i, js_in + j, ks_in + k, l + 1)
              endif
            else
              data_out(is_out + i, js_out + j, ks_out + k, l + 1, 1) = missing_value
            endif
          enddo
        enddo
      enddo
    enddo
  else
    !$omp target teams loop collapse(4) if(dev)
    do l = 0, size(data_out, 4) - 1
      do k = 0, ke_out - ks_out
        do j = 0, je_out - js_out
          do i = 0, ie_out - is_out
            if (data_out(is_out + i, js_out + j, ks_out + k, l + 1, 1) .lt. &
              data_in(is_in + i, js_in + j, ks_in + k, l + 1) ) then
                data_out(is_out + i, js_out + j, ks_out + k, l + 1, 1) = &
                  data_in(is_in +i, js_in + j, ks_in + k, l + 1)
            endif
          enddo
        enddo
      enddo
    enddo
  endif
end subroutine DO_TIME_MAX_

!> Update the output buffer for reductions that involve summation (sum, avg, rms, pow).
!! Elements of the running field output buffer (data_out) are set with the following:
!!
!!    buffer(l) = buffer(l) + (weight * field(l)) ^ pow
!!
!! Where l are the indices passed in through the bounds_in/out
subroutine DO_TIME_SUM_UPDATE_(data_out, weight_sum, data_in, mask, is_masked, mask_variant, bounds_in, bounds_out, &
                               missing_value, diurnal_section, weight, pow, on_device)
  real(FMS_TRM_KIND_),       intent(inout) :: data_out(:,:,:,:,:) !< output data
  real(r8_kind),             intent(inout) :: weight_sum(:,:,:,:) !< Sum of weights from the output buffer object
  real(FMS_TRM_KIND_),       intent(in)    :: data_in(:,:,:,:)    !< data to update the buffer with
  logical,                   intent(in)    :: mask(:,:,:,:)       !< mask
  logical,                   intent(in)    :: is_masked           !< .True. if the field is using a mask
  logical,                   intent(in)    :: mask_variant        !< .True. if the mask changes over time
  type(fmsDiagIbounds_type), intent(in)    :: bounds_in           !< indices indicating the correct portion
                                                                  !! of the input buffer
  type(fmsDiagIbounds_type), intent(in)    :: bounds_out          !< indices indicating the correct portion
                                                                  !! of the output buffer
  real(FMS_TRM_KIND_),       intent(in)    :: missing_value       !< Missing_value for data points that are masked
  integer, intent(in)                      :: diurnal_section !< the diurnal "section" if doing a diurnal reduction
                                                              !! indicates which index to add data on 5th axis
                                                              !! if not doing a diurnal reduction, this should always =1
  real(r8_kind),optional, intent(in)       :: weight          !< Weight applied to data_in before added to data_out
                                                              !! used for weighted averages, default 1.0
  integer ,optional, intent(in) :: pow                            !< Used for pow(er) reduction,
                                                                  !! calculates field_data^pow before adding to buffer
  logical, optional,         intent(in)    :: on_device           !< If true, the data and the buffer are on the
                                                                  !! OpenMP device and the update is done there

  real(FMS_TRM_KIND_) :: weight_scale !< local copy of optional weight
  integer, parameter  :: kindl = FMS_TRM_KIND_ !< real kind size as set by macro
  integer :: diurnal !< diurnal index to indicate which daily section is updated
                     !! will be 1 unless using a diurnal reduction

  if(present(weight)) then
    weight_scale = real(weight, kind=kindl)
  else
    weight_scale = 1.0_kindl
  endif

  if(diurnal_section .lt. 0) then
    diurnal = 1
  else
    diurnal = diurnal_section
  endif

  if (is_masked) then
    if (mask_variant) then
      ! Mask changes over time so the weight is an array
      call sum_mask_variant(data_out, data_in, weight_sum, bounds_in, bounds_out, mask, diurnal, weight_scale, pow, &
        on_device)
    else
      call sum_mask(data_out, data_in, weight_sum, bounds_in, bounds_out, mask, diurnal, &
        missing_value, weight_scale, pow, on_device)
    endif
  else
    call sum_no_mask(data_out, data_in, weight_sum, bounds_in, bounds_out, diurnal, weight_scale, pow, on_device)
  endif
end subroutine DO_TIME_SUM_UPDATE_

subroutine SUM_MASK_(data_out, data_in, weight_sum, bounds_in, bounds_out, mask, diurnal, missing_value, &
  weight_scale, pow, on_device)
  real(FMS_TRM_KIND_),       intent(inout) :: data_out(:,:,:,:,:) !< output data
  real(FMS_TRM_KIND_),       intent(in)    :: data_in(:,:,:,:)    !< data to update the buffer with
  real(r8_kind),             intent(inout) :: weight_sum(:,:,:,:) !< Sum of weights from the output buffer object
  type(fmsDiagIbounds_type), intent(in)    :: bounds_in           !< indices indicating the correct portion
                                                                  !! of the input buffer
  type(fmsDiagIbounds_type), intent(in)    :: bounds_out          !< indices indicating the correct portion
                                                                  !! of the output buffer
  logical,                   intent(in)    :: mask(:,:,:,:)       !< mask
  integer,                   intent(in)    :: diurnal             !< diurnal index to indicate which daily section is
                                                                  !! updated will be 1 unless using a diurnal reduction
  real(FMS_TRM_KIND_),       intent(in)    :: missing_value       !< Missing_value for data points that are masked
  real(FMS_TRM_KIND_),       intent(in)    :: weight_scale        !< weight scale to use
  integer ,optional,         intent(in)    :: pow                 !< Used for pow(er) reduction,
                                                                  !! calculates field_data^pow before adding to buffer
  logical, optional,         intent(in)    :: on_device           !< If true, the data and the buffer are on the
                                                                  !! OpenMP device and the update is done there

  integer :: is_in, ie_in, js_in, je_in, ks_in, ke_in       !< Starting and ending indices of each dimention for
                                                            !! the input buffer
  integer :: is_out, ie_out, js_out, je_out, ks_out, ke_out !< Starting and ending indices of each dimention for
                                                            !! the output buffer
  integer :: pow_loc !> local copy of optional pow value (set if using pow reduction)
  integer :: i, j, k, l !< For looping
  integer :: nl         !< Size of the fourth dimension
  logical :: dev        !< .True. if the update is done on the device

  dev = .false.
  if (present(on_device)) dev = on_device
  nl = size(data_out, 4)

  is_out = bounds_out%get_imin()
  ie_out = bounds_out%get_imax()
  js_out = bounds_out%get_jmin()
  je_out = bounds_out%get_jmax()
  ks_out = bounds_out%get_kmin()
  ke_out = bounds_out%get_kmax()

  is_in = bounds_in%get_imin()
  ie_in = bounds_in%get_imax()
  js_in = bounds_in%get_jmin()
  je_in = bounds_in%get_jmax()
  ks_in = bounds_in%get_kmin()
  ke_in = bounds_in%get_kmax()

  weight_sum = weight_sum + weight_scale
  if (present(pow)) then
    pow_loc = pow
    !$omp target teams loop collapse(4) if(dev)
    do l = 1, nl
      do k = 0, ke_out - ks_out
        do j = 0, je_out - js_out
          do i = 0, ie_out - is_out
            if (mask(is_in + i, js_in + j, ks_in + k, l)) then
              data_out(is_out + i, js_out + j, ks_out + k, l, diurnal) =           &
                     data_out(is_out + i, js_out + j, ks_out + k, l, diurnal)  &
                   + (data_in(is_in +i, js_in + j, ks_in + k, l) * weight_scale) ** pow_loc
            else
              data_out(is_out + i, js_out + j, ks_out + k, l, diurnal) = missing_value
            endif
          enddo
        enddo
      enddo
    enddo
  else
    !$omp target teams loop collapse(4) if(dev)
    do l = 1, nl
      do k = 0, ke_out - ks_out
        do j = 0, je_out - js_out
          do i = 0, ie_out - is_out
            if (mask(is_in + i, js_in + j, ks_in + k, l)) then
              data_out(is_out + i, js_out + j, ks_out + k, l, diurnal) =           &
                     data_out(is_out + i, js_out + j, ks_out + k, l, diurnal)  &
                   + (data_in(is_in +i, js_in + j, ks_in + k, l) * weight_scale)
            else
              data_out(is_out + i, js_out + j, ks_out + k, l, diurnal) = missing_value
            endif
          enddo
        enddo
      enddo
    enddo
  endif
end subroutine SUM_MASK_

subroutine SUM_MASK_VARIANT_(data_out, data_in, weight_sum, bounds_in, bounds_out, mask, diurnal, weight_scale, pow, &
  on_device)
  real(FMS_TRM_KIND_),       intent(inout) :: data_out(:,:,:,:,:) !< output data
  real(FMS_TRM_KIND_),       intent(in)    :: data_in(:,:,:,:)    !< data to update the buffer with
  real(r8_kind),             intent(inout) :: weight_sum(:,:,:,:) !< Sum of weights from the output buffer object
  type(fmsDiagIbounds_type), intent(in)    :: bounds_in           !< indices indicating the correct portion
                                                                  !! of the input buffer
  type(fmsDiagIbounds_type), intent(in)    :: bounds_out          !< indices indicating the correct portion
                                                                  !! of the output buffer
  logical,                   intent(in)    :: mask(:,:,:,:)       !< mask
  integer,                   intent(in)    :: diurnal             !< diurnal index to indicate which daily section is
                                                                  !! updated will be 1 unless using a diurnal reduction
  real(FMS_TRM_KIND_),       intent(in)    :: weight_scale        !< weight scale to use
  integer ,optional,         intent(in)    :: pow                 !< Used for pow(er) reduction,
                                                                  !! calculates field_data^pow before adding to buffer
  logical, optional,         intent(in)    :: on_device           !< If true, the data, the weights and the buffer are
                                                                  !! on the OpenMP device and the update is done there

  integer :: is_in, ie_in, js_in, je_in, ks_in, ke_in       !< Starting and ending indices of each dimention for
                                                            !! the input buffer
  integer :: is_out, ie_out, js_out, je_out, ks_out, ke_out !< Starting and ending indices of each dimention for
                                                            !! the output buffer
  integer :: pow_loc !> local copy of optional pow value (set if using pow reduction)
  integer :: i, j, k, l !< For looping
  integer :: nl         !< Size of the fourth dimension
  logical :: dev        !< .True. if the update is done on the device

  dev = .false.
  if (present(on_device)) dev = on_device
  nl = size(data_out, 4)
  is_out = bounds_out%get_imin()
  ie_out = bounds_out%get_imax()
  js_out = bounds_out%get_jmin()
  je_out = bounds_out%get_jmax()
  ks_out = bounds_out%get_kmin()
  ke_out = bounds_out%get_kmax()

  is_in = bounds_in%get_imin()
  ie_in = bounds_in%get_imax()
  js_in = bounds_in%get_jmin()
  je_in = bounds_in%get_jmax()
  ks_in = bounds_in%get_kmin()
  ke_in = bounds_in%get_kmax()

  if (present(pow)) then
    pow_loc = pow
    !$omp target teams loop collapse(4) if(dev)
    do l = 1, nl
      do k = 0, ke_out - ks_out
        do j = 0, je_out - js_out
          do i = 0, ie_out - is_out
            if (mask(is_in + i, js_in + j, ks_in + k, l)) then
              data_out(is_out + i, js_out + j, ks_out + k, l, diurnal) =           &
                     data_out(is_out + i, js_out + j, ks_out + k, l, diurnal)  &
                   + (data_in(is_in +i, js_in + j, ks_in + k, l) * weight_scale) ** pow_loc

              !Increase the weight sum for the grid point that was not masked
              weight_sum(is_out + i, js_out + j, ks_out + k, l) = &
                weight_sum(is_out + i, js_out + j, ks_out + k, l) + weight_scale
            endif
          enddo
        enddo
      enddo
    enddo
  else
    !$omp target teams loop collapse(4) if(dev)
    do l = 1, nl
      do k = 0, ke_out - ks_out
        do j = 0, je_out - js_out
          do i = 0, ie_out - is_out
            if (mask(is_in + i, js_in + j, ks_in + k, l)) then
              data_out(is_out + i, js_out + j, ks_out + k, l, diurnal) =           &
                     data_out(is_out + i, js_out + j, ks_out + k, l, diurnal)  &
                   + (data_in(is_in +i, js_in + j, ks_in + k, l) * weight_scale)

              !Increase the weight sum for the grid point that was not masked
              weight_sum(is_out + i, js_out + j, ks_out + k, l) = &
                weight_sum(is_out + i, js_out + j, ks_out + k, l) + weight_scale
            endif
          enddo
        enddo
      enddo
    enddo
  endif
end subroutine SUM_MASK_VARIANT_

subroutine SUM_NO_MASK_(data_out, data_in, weight_sum, bounds_in, bounds_out, diurnal, weight_scale, pow, on_device)
  real(FMS_TRM_KIND_),       intent(inout) :: data_out(:,:,:,:,:) !< output data
  real(FMS_TRM_KIND_),       intent(in)    :: data_in(:,:,:,:)    !< data to update the buffer with
  real(r8_kind),             intent(inout) :: weight_sum(:,:,:,:) !< Sum of weights from the output buffer object
  type(fmsDiagIbounds_type), intent(in)    :: bounds_in           !< indices indicating the correct portion
                                                                  !! of the input buffer
  type(fmsDiagIbounds_type), intent(in)    :: bounds_out          !< indices indicating the correct portion
                                                                  !! of the output buffer
  integer,                   intent(in)    :: diurnal             !< diurnal index to indicate which daily section is
                                                                  !! updated will be 1 unless using a diurnal reduction
  real(FMS_TRM_KIND_),       intent(in)    :: weight_scale        !< weight scale to use
  integer ,optional,         intent(in)    :: pow                 !< Used for pow(er) reduction,
                                                                  !! calculates field_data^pow before adding to buffer
  logical, optional,         intent(in)    :: on_device           !< If true, the data and the buffer are on the
                                                                  !! OpenMP device and the update is done there

  integer :: is_in, ie_in, js_in, je_in, ks_in, ke_in       !< Starting and ending indices of each dimention for
                                                            !! the input buffer
  integer :: is_out, ie_out, js_out, je_out, ks_out, ke_out !< Starting and ending indices of each dimention for
                                                            !! the output buffer
  integer :: pow_loc    !< Local copy of the optional pow value, which a kernel cannot read from the dummy
  integer :: i, j, k, l !< For looping
  integer :: nl         !< Size of the fourth dimension
  logical :: dev        !< .True. if the update is done on the device

  dev = .false.
  if (present(on_device)) dev = on_device
  nl = size(data_out, 4)
  is_out = bounds_out%get_imin()
  ie_out = bounds_out%get_imax()
  js_out = bounds_out%get_jmin()
  je_out = bounds_out%get_jmax()
  ks_out = bounds_out%get_kmin()
  ke_out = bounds_out%get_kmax()

  is_in = bounds_in%get_imin()
  ie_in = bounds_in%get_imax()
  js_in = bounds_in%get_jmin()
  je_in = bounds_in%get_jmax()
  ks_in = bounds_in%get_kmin()
  ke_in = bounds_in%get_kmax()

  weight_sum = weight_sum + weight_scale

  if (present(pow)) then
    pow_loc = pow
    !$omp target teams loop collapse(4) if(dev)
    do l = 1, nl
      do k = 0, ke_out - ks_out
        do j = 0, je_out - js_out
          do i = 0, ie_out - is_out
            data_out(is_out + i, js_out + j, ks_out + k, l, diurnal) =  &
              data_out(is_out + i, js_out + j, ks_out + k, l, diurnal)  &
              + (data_in(is_in +i, js_in + j, ks_in + k, l) * weight_scale) ** pow_loc
          enddo
        enddo
      enddo
    enddo
  else
    !$omp target teams loop collapse(4) if(dev)
    do l = 1, nl
      do k = 0, ke_out - ks_out
        do j = 0, je_out - js_out
          do i = 0, ie_out - is_out
            data_out(is_out + i, js_out + j, ks_out + k, l, diurnal) =  &
              data_out(is_out + i, js_out + j, ks_out + k, l, diurnal)  &
              + (data_in(is_in +i, js_in + j, ks_in + k, l) * weight_scale)
          enddo
        enddo
      enddo
    enddo
  endif
end subroutine SUM_NO_MASK_

!> To be called with diag_send_complete, finishes reductions
!! Just divides the buffer by the counter array(which is just the sum of the weights used in the buffer's reduction)
!! TODO: change has_mask to an actual logical mask so we don't have to check for missing values
subroutine SUM_UPDATE_DONE_(out_buffer_data, weight_sum, reduction_method, missing_val, has_mask, mask_variant, &
                            n_diurnal_samples)
  real(FMS_TRM_KIND_), intent(inout) :: out_buffer_data(:,:,:,:,:) !< data buffer previously updated with
                                                                   !! do_time_sum_update
  real(r8_kind), intent(in)          :: weight_sum(:,:,:,:) !< sum of weights for averaging,
                                                            !! provided via argument to send data
  integer, intent(in)                :: reduction_method !< which reduction method to use
                                                         !! should always be one of time_avg, time_diurnal, or time_rms
  real(FMS_TRM_KIND_), intent(in)    :: missing_val !< missing value for masked elements
  logical, intent(in)                :: has_mask !< indicates if mask is used so missing values can be skipped
  logical, intent(in)                :: mask_variant !< Indicates if the mask changes over time
  integer, optional, intent(in)      :: n_diurnal_samples !< number of diurnal samples as set in reduction method
  integer, allocatable :: wsum(:,:,:,:) !< local cp of weight_sum, only changed if using diurnal
  !! TODO replace conditional in the `where` with passed in and ajusted mask from the original call
  !logical, optional, intent(in)      :: mask(:,:,:,:) !< logical mask from accept data call, if using one.
  !logical                            :: has_mask !< whether or not mask is present

  integer :: i, j, k, l !< For do loops

  allocate(wsum(size(weight_sum,1), size(weight_sum,3), size(weight_sum,3), size(weight_sum,4)))
  ! need to divide weight sum by amount of samples to get the actual
  ! number of times that the diurnal section was incremented
  ! legacy diag manager stored these weights explicitly, this doesn't so assumes uniformity in when data is sent
  if(reduction_method .eq. time_diurnal) then
    if(.not. present(n_diurnal_samples)) call mpp_error(FATAL, &
      "SUM_UPDATE_DONE_ :: reduction method is diurnal but no sample size was given")
    wsum = weight_sum / n_diurnal_samples
  else
    wsum = weight_sum
  endif

  if ( has_mask ) then
    if (.not. mask_variant) then
      ! The mask does not change over time so wsum is just an integer and it is the same value for all fields
      where(out_buffer_data(:,:,:,:,:) .ne. missing_val)
        out_buffer_data(:,:,:,:,:) = out_buffer_data(:,:,:,:,:) &
                                   / wsum(1,1,1,1)
      endwhere
    else
      ! The mask changes over time
      do l = 1, size(out_buffer_data, 4)
        do k = 1, size(out_buffer_data, 3)
          do j = 1, size(out_buffer_data, 2)
            do i = 1, size(out_buffer_data, 1)
              if (wsum(i, j, k, l) .gt. 0) then
                out_buffer_data(i,j,k,l,:) = out_buffer_data(i,j,k,l,:)/ wsum(i,j,k,l)
              else
                ! Data was never received
                out_buffer_data(i,j,k,l,:) = missing_val
              endif
            enddo
          enddo
        enddo
      enddo
    endif
  else
    ! There is no mask!
    out_buffer_data(:,:,:,:,:) = out_buffer_data(:,:,:,:,:) &
                               / wsum(1,1,1,1)
  endif

  if(reduction_method .eq. time_rms .and. has_mask) then
    where(out_buffer_data(:,:,:,:,1) .ne. missing_val)
      out_buffer_data(:,:,:,:,1) = SQRT(out_buffer_data(:,:,:,:,1))
    endwhere
  else if(reduction_method .eq. time_rms) then
    out_buffer_data(:,:,:,:,1) = SQRT(out_buffer_data(:,:,:,:,1))
  endif

end subroutine

