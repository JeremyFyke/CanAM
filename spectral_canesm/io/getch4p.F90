!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine getch4p(nlon,incd,irefyr,iday,kount,ijpak,nucp)
  !
  !     * April 9, 2026 - C. Whaley & D. Akingunola.
  !
  !     * read-in transient prognostic methane data.
  !
  use mpi_info_mod, only : mynode
  use msizes, only: ilat
  use compak

  implicit none
  integer, intent(in) :: iday  !< Julian calendar day of year \f$[day]\f$
  integer, intent(in) :: ijpak
  integer, intent(in) :: incd
  integer, intent(in) :: irefyr
  integer, intent(in) :: kount  !< Current model timestep \f$[unitless]\f$
  integer, intent(in) :: nlon
  integer, intent(in) :: nucp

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

  real :: day1
  real :: day2
  real :: day3
  integer :: i
  integer :: ijpakx
  integer :: imdh
  integer :: isavdts
  integer :: iyear
  integer :: myrssti
  integer, external :: nc4to8
  real :: w1
  real :: w2

  !--- keeptime is required for iyear
  common /keeptim/ iyear,imdh,myrssti,isavdts

  !--- local
  integer :: year_prev
  integer :: year_next
  integer :: mon_prev
  integer :: mon_next
  integer :: ib2p
  integer :: ib2n
  integer :: curr_year

  !--- a list containing mid month days of the year
  integer, parameter, dimension(12) :: mm_doy = (/ 16,46,75,106,136,167,197,228,259,289,320,350 /)

  !--- a list containing mid month days for each month
  integer, parameter, dimension(12) :: mm_dom = (/ 16,14,16,15,16,15,16,16,15,16,15,16 /)
  !----------------------------------------------------------------------
  !

  if (mynode == 0) then
    write(6, * )'GETCH4P: NEW PROGNOSTIC METHANE FORCING REQUIRED'
  end if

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
      write(6, * )'GETCH4P: IDAY is out of range. IDAY = ',iday
    end if
    call xit("GETCH4P", - 1)
  end if

  !.....determine previous and next year/month, relative to iday
  mon_prev = 0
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

  if (mon_prev == 0) then
    if (mynode == 0) then
      write(6, * )'GETCH4P: Problem setting year/month on IDAY = ',iday
    end if
    call xit("GETCH4P", - 2)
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

  if (mynode == 0) then
    write(6, * )'GETCH4P: year_prev, mon_prev, year_next, mon_next: ', &
                     year_prev, mon_prev, year_next, mon_next
    write(6, * )'GETCH4P: ib2p,ib2n: ', ib2p, ib2n
  end if
  !
  !     * get new boundary fields for next mid-month day.
  !

  if (incd == 0) then
    !
    !       * model is stationary.
    !
    if (kount == 0) then
      !
      !         * start-up time. read-in fields for average of month.
      !         * initialize target fields as well, although not used.
      !
      rewind nucp
      call getagbx(csffpak,nc4to8("CSFF"),nucp,nlon,nlat,ib2n)
      call getagbx(cstkpak,nc4to8("CSTK"),nucp,nlon,nlat,ib2n)
      call getagbx(cshipak,nc4to8("CSHI"),nucp,nlon,nlat,ib2n)
      call getagbx(cabbpak,nc4to8("CABB"),nucp,nlon,nlat,ib2n)
      call getagbx(cairpak,nc4to8("CAIR"),nucp,nlon,nlat,ib2n)
      call getagbx(csavpak,nc4to8("CSAV"),nucp,nlon,nlat,ib2n)
      call getagbx(cfirpak,nc4to8("CFIR"),nucp,nlon,nlat,ib2n)
      call getagbx(cterpak,nc4to8("CTER"),nucp,nlon,nlat,ib2n)
      call getagbx(cothpak,nc4to8("COTH"),nucp,nlon,nlat,ib2n)
      call getagbx(csuppak,nc4to8("CSUP"),nucp,nlon,nlat,ib2n)

      call getagbx(csffpal,nc4to8("CSFF"),nucp,nlon,nlat,ib2n)
      call getagbx(cstkpal,nc4to8("CSTK"),nucp,nlon,nlat,ib2n)
      call getagbx(cshipal,nc4to8("CSHI"),nucp,nlon,nlat,ib2n)
      call getagbx(cabbpal,nc4to8("CABB"),nucp,nlon,nlat,ib2n)
      call getagbx(cairpal,nc4to8("CAIR"),nucp,nlon,nlat,ib2n)
      call getagbx(csavpal,nc4to8("CSAV"),nucp,nlon,nlat,ib2n)
      call getagbx(cfirpal,nc4to8("CFIR"),nucp,nlon,nlat,ib2n)
      call getagbx(cterpal,nc4to8("CTER"),nucp,nlon,nlat,ib2n)
      call getagbx(cothpal,nc4to8("COTH"),nucp,nlon,nlat,ib2n)
      call getagbx(csuppal,nc4to8("CSUP"),nucp,nlon,nlat,ib2n)

    end if  ! end case incd==0, kount==0
  
  else  ! incd != 0
    !
    !       * the model is moving.
    !
    if (kount == 0) then
      !
      !         * start-up time. get fields for previous and target mid-month days.
      !
      rewind nucp
      call getagbx(csffpak,nc4to8("CSFF"),nucp,nlon,nlat,ib2p)
      call getagbx(cstkpak,nc4to8("CSTK"),nucp,nlon,nlat,ib2p)
      call getagbx(cshipak,nc4to8("CSHI"),nucp,nlon,nlat,ib2p)
      call getagbx(cabbpak,nc4to8("CABB"),nucp,nlon,nlat,ib2p)
      call getagbx(cairpak,nc4to8("CAIR"),nucp,nlon,nlat,ib2p)
      call getagbx(csavpak,nc4to8("CSAV"),nucp,nlon,nlat,ib2p)
      call getagbx(cfirpak,nc4to8("CFIR"),nucp,nlon,nlat,ib2p)
      call getagbx(cterpak,nc4to8("CTER"),nucp,nlon,nlat,ib2p)
      call getagbx(cothpak,nc4to8("COTH"),nucp,nlon,nlat,ib2p)
      call getagbx(csuppak,nc4to8("CSUP"),nucp,nlon,nlat,ib2p)

      rewind nucp
      call getagbx(csffpal,nc4to8("CSFF"),nucp,nlon,nlat,ib2n)
      call getagbx(cstkpal,nc4to8("CSTK"),nucp,nlon,nlat,ib2n)
      call getagbx(cshipal,nc4to8("CSHI"),nucp,nlon,nlat,ib2n)
      call getagbx(cabbpal,nc4to8("CABB"),nucp,nlon,nlat,ib2n)
      call getagbx(cairpal,nc4to8("CAIR"),nucp,nlon,nlat,ib2n)
      call getagbx(csavpal,nc4to8("CSAV"),nucp,nlon,nlat,ib2n)
      call getagbx(cfirpal,nc4to8("CFIR"),nucp,nlon,nlat,ib2n)
      call getagbx(cterpal,nc4to8("CTER"),nucp,nlon,nlat,ib2n)
      call getagbx(cothpal,nc4to8("COTH"),nucp,nlon,nlat,ib2n)
      call getagbx(csuppal,nc4to8("CSUP"),nucp,nlon,nlat,ib2n)

      !
      !--- interpolate to current day
      day1 = real(mm_doy(mon_prev))
      day2 = real(iday)
      day3 = real(mm_doy(mon_next))
      if (day2 < day1) day2 = day2 + 365.
      if (day3 < day2) day3 = day3 + 365.
      w1 = (day2 - day1)/(day3 - day1)
      w2 = (day3 - day2)/(day3 - day1)
      if (mynode == 0) then
        write(6, * ) &
         'GETCH4P: Interpolating at ',curr_year,' day',iday, &
         ' between ',year_prev,' day',mm_doy(mon_prev), &
         ' and ',year_next,' day',mm_doy(mon_next), &
         ' using weights ',w1,w2
      end if
      !
      ijpakx = (nlon - 1) * ilat
      do i = 1,ijpakx
         cairpak(i) = w1 * cairpal(i) + w2 * cairpak(i)
         cshipak(i) = w1 * cshipal(i) + w2  *cshipak(i)
         cstkpak(i) = w1 * cstkpal(i) + w2 * cstkpak(i)
         cfirpak(i) = w1 * cfirpal(i) + w2 * cfirpak(i)
         csffpak(i) = w1 * csffpal(i) + w2 * csffpak(i)
         cabbpak(i) = w1 * cabbpal(i) + w2 * cabbpak(i)
         csavpak(i) = w1 * csavpal(i) + w2 * csavpak(i)
         cterpak(i) = w1 * cterpal(i) + w2 * cterpak(i)
         cothpak(i) = w1 * cothpal(i) + w2 * cothpak(i)
         csuppak(i) = w1 * csuppal(i) + w2 * csuppak(i)
      end do
    else
      !
      !         * this is in the middle of a run.
      !      
      rewind nucp
      call getagbx(csffpal,nc4to8("CSFF"),nucp,nlon,nlat,ib2n)
      call getagbx(cstkpal,nc4to8("CSTK"),nucp,nlon,nlat,ib2n)
      call getagbx(cshipal,nc4to8("CSHI"),nucp,nlon,nlat,ib2n)
      call getagbx(cabbpal,nc4to8("CABB"),nucp,nlon,nlat,ib2n)
      call getagbx(cairpal,nc4to8("CAIR"),nucp,nlon,nlat,ib2n)
      call getagbx(csavpal,nc4to8("CSAV"),nucp,nlon,nlat,ib2n)
      call getagbx(cfirpal,nc4to8("CFIR"),nucp,nlon,nlat,ib2n)
      call getagbx(cterpal,nc4to8("CTER"),nucp,nlon,nlat,ib2n)
      call getagbx(cothpal,nc4to8("COTH"),nucp,nlon,nlat,ib2n)
      call getagbx(csuppal,nc4to8("CSUP"),nucp,nlon,nlat,ib2n)
    end if
  end if
       
  return
end subroutine getch4p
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
