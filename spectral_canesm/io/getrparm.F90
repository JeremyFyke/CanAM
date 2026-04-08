!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine getrparm(nfl,slope,width,length,direction,gw_delay, &
                    lat1,lat2,lat3,lat4,lat5,lat6,lat7, &
                    lon1,lon2,lon3,lon4,lon5,lon6,lon7, &
                    landmask,nlon,nlat)
  !
  !=======================================================================
  !     * aug 20/2016 - m.lazare. add in new landmask ("GC") field and
  !     *                         re-order to fit order within Vivek's
  !     *                         new file.
  !     * nov 10/2015 - m.lazare. adapted from coupler routine for agcm:
  !     *                         - no cpp directives.
  !     *                         - lon,lat,maxx passed in instead of
  !     *                           parameter statement.
  !     *
  !     * get the river routing parameters from the parameter file
  !     *
  !=======================================================================

  implicit none

  integer, intent(in) :: nlon !< Variable description\f$[units]\f$
  integer, intent(in) :: nlat !< Variable description\f$[units]\f$
  integer, intent(in) :: nfl !< Variable description\f$[units]\f$

  real, intent(out), dimension(nlon,nlat) :: slope !< Variable description\f$[units]\f$
  real, intent(out), dimension(nlon,nlat) :: width !< Variable description\f$[units]\f$
  real, intent(out), dimension(nlon,nlat) :: length !< Variable description\f$[units]\f$
  real, intent(out), dimension(nlon,nlat) :: direction !< Variable description\f$[units]\f$
  real, intent(out), dimension(nlon,nlat) :: gw_delay !< Variable description\f$[units]\f$

  real, intent(out), dimension(nlon,nlat) :: lat1 !< Variable description\f$[units]\f$
  real, intent(out), dimension(nlon,nlat) :: lat2 !< Variable description\f$[units]\f$
  real, intent(out), dimension(nlon,nlat) :: lat3 !< Variable description\f$[units]\f$
  real, intent(out), dimension(nlon,nlat) :: lat4 !< Variable description\f$[units]\f$
  real, intent(out), dimension(nlon,nlat) :: lat5 !< Variable description\f$[units]\f$
  real, intent(out), dimension(nlon,nlat) :: lat6 !< Variable description\f$[units]\f$
  real, intent(out), dimension(nlon,nlat) :: lat7 !< Variable description\f$[units]\f$
  real, intent(out), dimension(nlon,nlat) :: lon1 !< Variable description\f$[units]\f$
  real, intent(out), dimension(nlon,nlat) :: lon2 !< Variable description\f$[units]\f$
  real, intent(out), dimension(nlon,nlat) :: lon3 !< Variable description\f$[units]\f$
  real, intent(out), dimension(nlon,nlat) :: lon4 !< Variable description\f$[units]\f$
  real, intent(out), dimension(nlon,nlat) :: lon5 !< Variable description\f$[units]\f$
  real, intent(out), dimension(nlon,nlat) :: lon6 !< Variable description\f$[units]\f$
  real, intent(out), dimension(nlon,nlat) :: lon7 !< Variable description\f$[units]\f$
  real, intent(out), dimension(nlon,nlat) :: landmask !< Variable description\f$[units]\f$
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

  integer :: ibuf
  integer :: idat
  integer :: machine
  integer :: intsize
  integer :: maxx
  integer :: nc4to8
  logical :: ok
  !
  common /icom/ ibuf(8),idat(1)
  common /machtyp/ machine, intsize
  !-----------------------------------------------------------------------
  maxx = ( nlon * nlat + 8) * machine
  rewind nfl

  call getfld2(nfl,direction, - 1, - 1,nc4to8("DIRE"), - 1,ibuf,maxx,ok)
  if (.not.ok) then
    call                                 xit('GETRPARM', - 1)
  end if

  call getfld2(nfl,length,   - 1, - 1,nc4to8("DIST"), - 1,ibuf,maxx,ok)
  if (.not.ok) then
    call                                 xit('GETRPARM', - 2)
  end if

  call getfld2(nfl,landmask, - 1, - 1,nc4to8("  GC"), - 1,ibuf,maxx,ok)
  if (.not.ok) then
    call                                 xit('GETRPARM', - 3)
  end if

  call getfld2(nfl,gw_delay, - 1, - 1,nc4to8("  GW"), - 1,ibuf,maxx,ok)
  if (.not.ok) then
    call                                 xit('GETRPARM', - 4)
  end if

  call getfld2(nfl,lat1,     - 1, - 1,nc4to8("LAT1"), - 1,ibuf,maxx,ok)
  if (.not.ok) then
    call                                 xit('GETRPARM', - 5)
  end if

  call getfld2(nfl,lat2,     - 1, - 1,nc4to8("LAT2"), - 1,ibuf,maxx,ok)
  if (.not.ok) then
    call                                 xit('GETRPARM', - 6)
  end if

  call getfld2(nfl,lat3,     - 1, - 1,nc4to8("LAT3"), - 1,ibuf,maxx,ok)
  if (.not.ok) then
    call                                   xit('GETRPARM', - 7)
  end if

  call getfld2(nfl,lat4,     - 1, - 1,nc4to8("LAT4"), - 1,ibuf,maxx,ok)
  if (.not.ok) then
    call                                 xit('GETRPARM', - 8)
  end if

  call getfld2(nfl,lat5,     - 1, - 1,nc4to8("LAT5"), - 1,ibuf,maxx,ok)
  if (.not.ok) then
    call                                 xit('GETRPARM', - 9)
  end if

  call getfld2(nfl,lat6,     - 1, - 1,nc4to8("LAT6"), - 1,ibuf,maxx,ok)
  if (.not.ok) then
    call                                 xit('GETRPARM', - 10)
  end if

  call getfld2(nfl,lat7,     - 1, - 1,nc4to8("LAT7"), - 1,ibuf,maxx,ok)
  if (.not.ok) then
    call                                 xit('GETRPARM', - 11)
  end if

  call getfld2(nfl,lon1,     - 1, - 1,nc4to8("LNG1"), - 1,ibuf,maxx,ok)
  if (.not.ok) then
    call                                 xit('GETRPARM', - 12)
  end if

  call getfld2(nfl,lon2,     - 1, - 1,nc4to8("LNG2"), - 1,ibuf,maxx,ok)
  if (.not.ok) then
    call                                 xit('GETRPARM', - 13)
  end if

  call getfld2(nfl,lon3,     - 1, - 1,nc4to8("LNG3"), - 1,ibuf,maxx,ok)
  if (.not.ok) then
    call                                 xit('GETRPARM', - 14)
  end if

  call getfld2(nfl,lon4,     - 1, - 1,nc4to8("LNG4"), - 1,ibuf,maxx,ok)
  if (.not.ok) then
    call                                 xit('GETRPARM', - 15)
  end if

  call getfld2(nfl,lon5,     - 1, - 1,nc4to8("LNG5"), - 1,ibuf,maxx,ok)
  if (.not.ok) then
    call                                 xit('GETRPARM', - 16)
  end if

  call getfld2(nfl,lon6,     - 1, - 1,nc4to8("LNG6"), - 1,ibuf,maxx,ok)
  if (.not.ok) then
    call                                 xit('GETRPARM', - 17)
  end if

  call getfld2(nfl,lon7,     - 1, - 1,nc4to8("LNG7"), - 1,ibuf,maxx,ok)
  if (.not.ok) then
    call                                 xit('GETRPARM', - 18)
  end if

  call getfld2(nfl,slope,    - 1, - 1,nc4to8(" SLP"), - 1,ibuf,maxx,ok)
  if (.not.ok) then
    call                                 xit('GETRPARM', - 19)
  end if

  call getfld2(nfl,width,    - 1, - 1,nc4to8("WDTH"), - 1,ibuf,maxx,ok)
  if (.not.ok) then
    call                                 xit('GETRPARM', - 20)
  end if

  return
end subroutine getrparm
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
