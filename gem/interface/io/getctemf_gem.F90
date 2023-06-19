 subroutine getctemf_gem(c_clim_time, iyear, iday, lndcvryr2)
  use msizes, only: lndcvr_offset, lndcvrmod

  implicit none
  !
  !     * output fields.
  !
  real, dimension(3,2), intent(out)   :: c_clim_time !<
  integer,              intent(inout) :: lndcvryr2 !<
  !
  !     * input variables.
  !
  integer, intent(in) :: iday  ! compressed time day     (1, 2, 3...   364, 365)
  integer, intent(in) :: iyear ! current model year
  !
  !     * internal.
  !
  integer, dimension(12), parameter :: mid_month_days = &       !<
                          [16, 46, 75, 106, 136, 167, 197, 228, 259, 289, 320, 350]
                         ! [15, 46, 74, 105, 135, 166, 196, 227, 258, 288, 319, 349]
  integer :: ii
  integer :: monthl1
  integer :: monthp1
  !
  !-----------------------------------------------------------------------------
  !     * find the land cover for the current day using values
  !     * previously extracted.
  !
  if (lndcvrmod == 12345) then
     lndcvryr2 = iyear + lndcvr_offset ! year for which we want to get the land cover

     monthl1 = 0
     monthp1 = 0
     do ii = 1, 12
        if (mid_month_days(ii) > iday) then
           monthp1 = ii
           monthl1 = ii - 1
           exit
        end if
     end do
     if (monthp1 == 0) then
        monthl1 = 12
        monthp1 = 1
        c_clim_time(1,1) = real(lndcvryr2)
        c_clim_time(2,1) = real(mid_month_days(monthl1))
        c_clim_time(3,1) = 0.0
        c_clim_time(1,2) = real(lndcvryr2+1)
        c_clim_time(2,2) = real(mid_month_days(monthp1))
        c_clim_time(3,2) = 0.0
     else if (monthp1 == 1) then
        monthl1 = 12
        c_clim_time(1,1) = real(lndcvryr2-1)
        c_clim_time(2,1) = real(mid_month_days(monthl1))
        c_clim_time(3,1) = 0.0
        c_clim_time(1,2) = real(lndcvryr2)
        c_clim_time(2,2) = real(mid_month_days(monthp1))
        c_clim_time(3,2) = 0.0
     else
        c_clim_time(1,1) = real(lndcvryr2)
        c_clim_time(2,1) = real(mid_month_days(monthl1))
        c_clim_time(3,1) = 0.0
        c_clim_time(1,2) = real(lndcvryr2)
        c_clim_time(2,2) = real(mid_month_days(monthp1))
        c_clim_time(3,2) = 0.
     end if
    !
  else
    !
    !        *  get land cover for the particular year, lndcvrmod. since land
    !        *  cover data are at monthly resolution we get the values for the
    !        *  1st of july for this year
    !
     lndcvryr2 = lndcvrmod
    !
    !        * however, for interpolation using warren's subroutine i do need
    !        * c_clim_time so lets set them as the start and end of the given
    !        * year
    !
     c_clim_time(1,1) = real(lndcvryr2)
     c_clim_time(2,1) = 1.0
     c_clim_time(3,1) = 0.0
    !
     c_clim_time(1,2) = real(lndcvryr2+1)
     c_clim_time(2,2) = 1.0
     c_clim_time(3,2) = 0.0

  end if
  !
  return
 end subroutine getctemf_gem
