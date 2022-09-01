subroutine getctemf_gem (c_clim_time,lndcvryr1,month,iday,lndcvryr2)

  implicit none
  !
  !     * output fields.
  !
  real, intent(out), dimension(3,2) :: c_clim_time !<
  integer, intent(out) :: lndcvryr1 !<
  !
  !     * input variables.
  !
  integer, intent(in) :: iday ! compressed time day     (1, 2, 3...   364, 365)
  integer, intent(in) :: month ! extended time month     (1, 2, 3...  12)
  integer, intent(in) :: lndcvryr2 !<
  !
  !     * internal.
  !
  integer, dimension(12), parameter :: start_days_of_months = & !<
                                 [1,32,60,91,121,152,182,213,244,274,305,335]
  integer, dimension(12), parameter :: mid_month_days = &       !<
                                 [15,46,74,105,135,166,196,227,258,288,319,349]
  integer :: monthp1 !<
  !
  !-----------------------------------------------------------------------------
  !     * find the land cover for the current day using values
  !     * previously extracted.
  !
  lndcvryr1 = lndcvryr2*10000 + month * 100 + iday - &
                  start_days_of_months(month) + 1 ! for use in writecs
  !
  !     * at this time i do not have land cover beyond 2100 so the time stamp
  !     * used in saving land cover in the cm file in writecs subroutine cannot
  !     * be greater than the last day of 2100.
  !
  if (lndcvryr1>21001231) then
    lndcvryr1 = 21001231
  end if
  !
  c_clim_time(1,1)=lndcvryr2
  c_clim_time(2,1)=mid_month_days(month)
  c_clim_time(3,1)=0.0
  !
  monthp1 = month + 1
  if (monthp1/=13) then
    c_clim_time(1,2)=lndcvryr2
    c_clim_time(2,2)=mid_month_days(month+1)
    c_clim_time(3,2)=0.0
  else if (monthp1==13) then
    c_clim_time(1,2)=lndcvryr2+1
    c_clim_time(2,2)=mid_month_days(1)
    c_clim_time(3,2)=0.0
  end if
  !
  return
end subroutine getctemf_gem
