!> \file convert_dayofyear2monthday
!> \brief Simple utility routine to convert day of year to month, day
!!
!! @author Clint Seinen

subroutine convert_dayofyear2monthday(day_of_year, month, day)
    use iso_fortran_env, only : STDERR => error_unit
    implicit none
    !========
    ! Inputs
    !========
    integer, intent(in) :: day_of_year  !< Day of year (1-365) \f$[days]\f$

    !=========
    ! Outputs
    !=========
    integer, intent(out) :: month       !< Integer months (1-12) \f$[months]\f$
    integer, intent(out) :: day         !< Day of month \f$[days]\f$

    !=================
    ! Local variables
    !=================
    integer :: i,j
    integer, dimension(12) :: month_end_days = [31,59,90,120,151,181,212,243,273,304,334,365] ! last Julian day of each month
    integer, last_day_of_year = month_end_days(ubound(month_end_days))

    if ( day_of_year > last_day_of_year ) then
        write(error_unit,*) "convert_dayofyear2monthday: input 'day_of_year' can't be greater than", last_day_of_year
        call xit("convert_dayofyear2monthday", "-1")
    end if

    do i = 1,12
       if ( day_of_year <= month_end_days(i) ) then
            month = i
            exit
       end if
    end do
    day = day_of_year - month_end_days(month-1)
end subroutine convert_dayofyear2monthday 
