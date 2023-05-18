!> \file
!> \brief Generic routine for reading transient input field for CanAM.
!!
!! @author Deji Akingunola
!
  subroutine transients_io_params(irefyr, irefmn, ib2n, ib2p, w1, w2, io_type, inc_dd)
  !
  !     * read-in transient emission data.
  !
  use times_mod,  only : iday, incd, kount, iyear, mid_month_days
  implicit none

  integer, intent(in)  :: irefyr
  integer, intent(in)  :: irefmn
  integer, intent(out) :: ib2p
  integer, intent(out) :: ib2n
  real,    intent(out) :: w1
  real,    intent(out) :: w2
  logical, intent(in)  :: inc_dd
  character(len=8), intent(in) :: io_type

  ! Local variables
  real :: day1
  real :: day2
  real :: day3
  integer :: ii
  integer :: year_prev
  integer :: year_next
  integer :: mon_prev
  integer :: mon_next
  integer :: curr_year

  !--- a list containing mid month days for each month
  integer, parameter, dimension(12) :: mm_dom = (/ 16,14,16,15,16,15,16,16,15,16,15,16 /)

  !--- mynode used to control i/o to stdout
  integer*4 :: mynode
  common /mpinfo/ mynode

  !----------------------------------------------------------------------
  !
  !.....determine the year for which data is required
  if (irefyr > 0) then
    !--- when irefyr > 0 read emissions from the data file for
    !--- a repeated annual cycle of year irefyr
    curr_year = irefyr
  else
    !--- otherwise read time dependent emissions from the data
    !--- file using iyear to determine the current year
    curr_year = iyear
  end if

  !.....determine previous and next year/month, relative to iday
  mon_prev = 0
  if (iday >= 1 .and. iday < mid_month_days(2)) then
    year_prev = curr_year - 1
    year_next = curr_year
    mon_prev = 12
    mon_next = 1
  else if (iday >= mid_month_days(13) .and. iday <= 365) then
    year_prev = curr_year
    year_next = curr_year + 1
    mon_prev = 12
    mon_next = 1
  else
    do ii = 2, 12
      if (iday >= mid_month_days(ii) .and. iday < mid_month_days(ii+1)) then
        year_prev = curr_year
        year_next = curr_year
        mon_prev = ii - 1
        mon_next = ii
        exit
      end if
    end do
  end if

  if (irefmn > 0) then
    !--- the month is not changing.
    mon_prev = irefmn
    mon_next = irefmn
  end if

  ! xxx
  if (year_prev == 1849 .and. mon_prev == 12) then
    year_prev = 1850
    mon_prev = 12
  end if
  if (year_next == 2001 .and. mon_next == 1) then
    year_next = 2000
    mon_next = 1
  end if
  ! xxx

  !--- determine time stamps (ibuf2 values) to be used to read
  !--- appropriate data from the file
  ! ib2p=1000000*year_prev+10000*mon_prev+100*mm_dom(mon_prev)
  ! ib2n=1000000*year_next+10000*mon_next+100*mm_dom(mon_next)
  ib2p = year_prev * 100 + mon_prev
  ib2n = year_next * 100 + mon_next
  if (inc_dd) then
     ib2p = ib2p * 10000 + 100 * mm_dom(mon_prev)
     ib2n = ib2n * 10000 + 100 * mm_dom(mon_next)
  end if

  if (mynode == 0) then
    write(6, * ) trim(io_type) // ': year_prev,mon_prev,year_next,mon_next: ', &
                     year_prev,mon_prev,year_next,mon_next
    write(6, * )trim(io_type) // ': ib2p,ib2n: ',ib2p,ib2n
  end if
  !
  !     * get new boundary fields for next mid-month day.
  !
  if (incd /= 0 .and. kount == 0) then
     !
     !--- interpolation weights to current day
     !
     day1 = real(mid_month_days(mon_prev+1))
     day2 = real(iday)
     day3 = real(mid_month_days(mon_next+1))
     if (day2 < day1) day2 = day2 + 365.
     if (day3 < day2) day3 = day3 + 365.
     w1 = (day2 - day1) / (day3 - day1)
     w2 = (day3 - day2) / (day3 - day1)
     if (mynode == 0) then
        write(6, * ) &
         trim(io_type) // ': Interpolating at ', curr_year, ' day', iday, &
         ' between ', year_prev, ' day', mid_month_days(mon_prev+1), &
         ' and ', year_next, ' day', mid_month_days(mon_next+1), &
         ' using weights ', w1, w2
     end if
  else
     w1 = 1.0
     w2 = 0.0
  end if

  return
end subroutine transients_io_params
