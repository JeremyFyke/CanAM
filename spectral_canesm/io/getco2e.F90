!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine getco2e(co2epak,co2epal,nlon1,nlat, &
                   irefyr,irefmn,iday,kount,ijpak,nuem,gg)
  !

  !     * april 28, 2018 - m. lazare.    routine built on getco2e, but
  !                                      for surface co2 emissions.
  !
  !***********************************************************************
  ! read monthly averaged surface co2 emissions from a file every mid month day.
  ! this is a multi year data set (currently for years 1850-2002) so this
  ! routine also depends on iyear, passed in via common /keeptim/.
  !***********************************************************************

  implicit none
  integer, intent(in) :: iday  !< Julian calendar day of year \f$[day]\f$
  integer, intent(in) :: ijpak
  integer, intent(in) :: kount  !< Current model timestep \f$[unitless]\f$
  integer, intent(in) :: nlat
  integer, intent(in) :: nlon1
  integer, intent(in) :: nuem
  integer, intent(in) :: irefyr !< Reference year\f$[units]\f$
  integer, intent(in) :: irefmn !< Reference month\f$[units]\f$

  real, intent(inout), dimension(ijpak) :: co2epak !< pak is the interpolated value\f$[units]\f$
  real, intent(out),   dimension(ijpak) :: co2epal !< pal is the target value\f$[units]\f$

  real, intent(in) :: gg( * ) !< Variable description\f$[units]\f$

  !==================================================================
  ! physical (adjustable) parameters
  !
  ! define and document here any adjustable parameters.
  ! this should be variable described using the doxygen format above as
  ! well as a description of its minimum/default/maximum.
  !
  ! here is an example,
  !
  ! real :: beta !< This is the adjustable factor for computing liquid cloud effective radius \f$[]\f$
  !           !! It is compute differently when using bulk or PAM aerosols.
  !           !! For bulk aerosols its minimum/default/maximum is (1.0/1.3/1.5).
  !==================================================================

  !--- local
  real :: curr_year
  real :: day1
  real :: day2
  real :: day3
  integer :: i
  integer :: ib2n
  integer :: ib2p
  integer :: isavdts
  integer :: iyear
  integer :: iymdh
  integer :: myrssti
  real :: w1
  real :: w2

  integer :: year_prev
  integer :: year_next
  integer :: mon_prev
  integer :: mon_next
  integer, external :: nc4to8

  !--- keeptime is required for iyear
  common /keeptim/ iyear,iymdh,myrssti,isavdts

  !--- mynode used to control i/o to stdout
  integer*4 :: mynode
  common /mpinfo/ mynode

  !--- a list containing mid month days of the year
  integer, parameter, dimension(12) :: mm_doy = (/ 16,46,75,106,136,167,197,228,259,289,320,350 /)

  !--- a list containing mid month days for each month
  integer, parameter, dimension(12) :: mm_dom = (/ 16,14,16,15,16,15,16,16,15,16,15,16 /)
  !----------------------------------------------------------------------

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

  !.....check on iday
  if (iday < 1 .or. iday > 365) then
    if (mynode == 0) then
      write(6, * )'GETCO2E: IDAY is out of range. IDAY = ',iday
    end if
    call xit("GETCO2E", - 1)
  end if

  !.....determine previous and next year/month, relative to iday
  mon_prev = 0
  if (irefmn < 0) then
    if (iday >= 1 .and. iday < mm_doy(1)) then
      year_prev = curr_year - 1
      year_next = curr_year
      mon_prev = 12
      mon_next = 1
    else if (iday >= mm_doy(12) .and. iday <= 365) then
      year_prev = curr_year
      year_next = curr_year + 1
      mon_prev = 12
      mon_next = 1
    else
      do i = 2,12
        if (iday >= mm_doy(i - 1) .and. iday < mm_doy(i)) then
          year_prev = curr_year
          year_next = curr_year
          mon_prev = i - 1
          mon_next = i
          exit
        end if
      end do
    end if
  else
    !--- the month is not changing.
    mon_prev = irefmn
    mon_next = irefmn
  end if

  if (mon_prev == 0) then
    if (mynode == 0) then
      write(6, * )'GETCO2E: Problem setting year/month on IDAY = ',iday
    end if
    call xit("GETCO2E", - 2)
  end if

  if (kount == 0) then     !--- starting up

    !--- get field for previous mid-month day
    if (mynode == 0) then
      write(6, * )"GETCO2E: Reading surface CO2 emission values", &
       " for year,month: ",year_prev,mon_prev," IDAY = ",iday, &
       " KOUNT = ",kount
    end if
    ib2p = year_prev * 100 + mon_prev
    rewind nuem
    call getggbx(co2epak,nc4to8(" CO2"),nuem, &
                 nlon1,nlat,ib2p,1,gg)

    !--- get field for next mid-month day
    if (mynode == 0) then
      write(6, * )"GETCO2E: Reading surface CO2 emission values", &
       " for year,month: ",year_next,mon_next," IDAY = ",iday, &
       " KOUNT = ",kount
    end if
    ib2n = year_next * 100 + mon_next
    rewind nuem
    call getggbx(co2epal,nc4to8(" CO2"),nuem, &
                 nlon1,nlat,ib2n,1,gg)

    !--- interpolate to current day
    day1 = real(mm_doy(mon_prev))
    day2 = real(iday)
    day3 = real(mm_doy(mon_next))
    if (day2 < day1) day2 = day2 + 365.
    if (day3 < day2) day3 = day3 + 365.
    w1 = (day2 - day1)/(day3 - day1)
    w2 = (day3 - day2)/(day3 - day1)
    if (mynode == 0) then
      write(6, * )'GETCO2E: Interpolating between days ', &
       mm_doy(mon_prev),' and ',mm_doy(mon_next),' to day ',iday, &
       ' using weights ',w1,w2
    end if

    do i = 1,ijpak
      co2epak(i) = w1 * co2epal(i) + w2 * co2epak(i)
    end do

  else     !--- continue a run

    if (mynode == 0) then
      write(6, * )"GETCO2E: Reading surface CO2 emission values", &
       " for year,month: ",year_next,mon_next," IDAY = ",iday, &
       " KOUNT = ",kount
    end if
    !--- get field for next mid-month day
    ib2n = year_next * 100 + mon_next
    rewind nuem
    call getggbx(co2epal,nc4to8(" CO2"),nuem, &
                 nlon1,nlat,ib2n,1,gg)
  end if

  return
end subroutine getco2e
!> \file
!> This is an example of adding text at the end of the routine.
!! Your detailed description of the routine can be put here, including scientific
!! numerics, and another other important information.
!! Doxygen should be able to translate LaTeX and it is possible to include
!! references using "\cite", for example, \cite vonSalzen2013.
!! Equations can be included as well, as inline equations \f$ F=ma \f$,
!! or in the equation environment \n
!! (NOTE that HTML will not number the equation but it will in LaTeX),
!! \f{equation}{
!!  F_1=ma_1
!! \f}


