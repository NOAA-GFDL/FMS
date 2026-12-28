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

!< Program to test files with variables that send data at different frequencies
program test_different_variable_frequency
    use fms_mod, only: fms_init, fms_end, string
    use diag_manager_mod, only: diag_manager_init, diag_axis_init, register_diag_field, send_data, &
                              diag_send_complete, diag_manager_set_time_end, diag_manager_end, &
                              register_static_field                      
    use mpp_mod, only: mpp_error, mpp_pe, mpp_root_pe, FATAL, input_nml_file
    use time_manager_mod, only: time_type, set_calendar_type, JULIAN, set_time, set_date, operator(+), date_to_string
    use fms2_io_mod

    implicit none

    type(time_type)                    :: Time             !< Time of the simulation
    type(time_type)                    :: Time_step        !< Time_step of the simulation
    integer                            :: nx               !< Number of x points
    integer                            :: ny               !< Number of y points
    integer                            :: id_x             !< Axis id for the x dimension
    integer                            :: id_y             !< Axis id for the y dimension
    integer                            :: id_var1          !< Field id for 1st variable
    integer                            :: id_var2          !< Field id for 2nd variable
    integer                            :: id_var3          !< Field id for 3rd variable
    real,                  allocatable :: x(:)             !< X axis data
    real,                  allocatable :: y(:)             !< Y axis_data
    real,                  allocatable :: var1_data(:,:)   !< Data for variable 1
    real,                  allocatable :: var1_read(:,:)   !< Data for variable 1 as read in
    integer                            :: i                !< For do loops
    integer                            :: ntimes           !< Number of times to run the simulation for
    logical                            :: used             !< Dummy argument to send_data

    integer :: test_case = 1
    integer :: io_status

    namelist / test_different_variable_frequency_nml / test_case

    call fms_init()
    read (input_nml_file, test_different_variable_frequency_nml, iostat=io_status)

    if (io_status > 0) call mpp_error(FATAL,'=>test_different_variable_frequency_nml: Error reading input.nml')
    call set_calendar_type(JULIAN)
    call diag_manager_init()

    nx = 10
    ny = 15

    allocate(x(nx), y(ny))
    allocate(var1_data(nx,ny))
    allocate(var1_read(nx,ny))
    do i=1,nx
        x(i) = i
    enddo
    do i=1,ny
        y(i) = -91 + i
    enddo

    Time = set_date(2,1,1,0,0,0)
    Time_step = set_time (900,0)  !< 15 minutes

    id_x  = diag_axis_init('x',  x,  'point_E', 'x', long_name='point_E')
    id_y  = diag_axis_init('y',  y,  'point_N', 'y', long_name='point_N')

    id_var1 = register_diag_field  ('atmos', 'ua', (/id_x, id_y/), Time)
    id_var2 = register_diag_field  ('atmos', 'va', (/id_x, id_y/), Time)
    id_var3 = register_static_field ('atmos', 'sa', (/id_x, id_y/))

    ntimes = 12 * 4 ! 12 hours at 15 minutes intervals

    call diag_manager_set_time_end(set_date(2,1,1,12,0,0))
    var1_data = -0.0
    used = send_data(id_var3, var1_data, Time)
 
    do i = 1, ntimes
        Time = Time + Time_step
        print *, "Current time step: ", date_to_string(Time)
        print *, "-> Calling send_data for variable ua"

        var1_data = real(i)
        used = send_data(id_var1, var1_data, Time)

        if (mod(i, 4) == 0) then
            print *, "-> Calling send_data for variable va"
            used = send_data(id_var2, var1_data, Time)
        endif

        call diag_send_complete(Time_step)
    enddo

    call diag_manager_end(Time)
    call check_answers()
    call fms_end()

    contains

    subroutine check_answers()
        character(len=225) :: filename
        integer :: nfiles
        type(FmsNetcdfFile_t) :: fileobj
        real :: answer
        integer :: file_name_int

        nfiles = 12 
        do i = 1, nfiles
            file_name_int = i
            if (test_case == 2) file_name_int = i - 1

            write(filename, '("test_diff_var_freq_0002_01_01_", I2.2, ".nc")') file_name_int
            print *, string(i), ": Checking File: ", trim(filename)

            if (.not. open_file(fileobj, filename, "read")) &
                call mpp_error(FATAL, "Unable to open the file:"//trim(filename))
            if (test_case == 2) then
              call close_file(fileobj)
              cycle
            endif

            var1_read = -999.999
            answer = real(i * 4)
            call read_data(fileobj, "ua", var1_read)
            if (all(var1_read /= answer)) then
                call mpp_error(FATAL, &
                    "Answer for ua is not the expected answer in "//trim(filename)//"! "//&
                    "Expected Answer: "//string(answer))
            endif

            var1_read = -999.999
            call read_data(fileobj, "va", var1_read)
            if (all(var1_read /= answer)) then
                call mpp_error(FATAL, "Answer for va is not the expected answers!")
            endif

            call close_file(fileobj)

        enddo

    end subroutine check_answers

end program test_different_variable_frequency
