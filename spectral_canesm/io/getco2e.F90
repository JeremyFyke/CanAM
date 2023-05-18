!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine getco2e(co2epak, co2epal, nlon1, nlat, &
                   irefyr, irefmn, kount, ijpak, nuem)
  !

  !     * april 28, 2018 - m. lazare.    routine built on getco2e, but
  !                                      for surface co2 emissions.
  !
  !***********************************************************************
  ! read monthly averaged surface co2 emissions from a file every mid month day.
  ! this is a multi year data set (currently for years 1850-2002) so this
  ! routine also depends on iyear, passed in via common /keeptim/.
  !***********************************************************************

  use msizes, only: ilat
  implicit none
  integer, intent(in) :: ijpak
  integer, intent(in) :: kount  !< Current model timestep \f$[unitless]\f$
  integer, intent(in) :: nlat
  integer, intent(in) :: nlon1
  integer, intent(in) :: nuem
  integer, intent(in) :: irefyr !< Reference year\f$[units]\f$
  integer, intent(in) :: irefmn !< Reference month\f$[units]\f$

  real, intent(inout), dimension(ijpak) :: co2epak !< pak is the interpolated value\f$[units]\f$
  real, intent(out),   dimension(ijpak) :: co2epal !< pal is the target value\f$[units]\f$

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

  !--- mynode used to control i/o to stdout
  integer*4 :: mynode
  common /mpinfo/ mynode

  !--- local
  integer :: ib2p
  integer :: ib2n
  integer :: ijpakx
  integer, external :: nc4to8
  real :: w1
  real :: w2
  !----------------------------------------------------------------------

  !.....determine the year for which data is required

  ijpakx = (nlon1 - 1) * ilat

  call transients_io_params(irefyr, irefmn, ib2n, ib2p, w1, w2, "GETCO2E ", .false.)

  if (kount == 0) then     !--- starting up

    !--- get field for previous mid-month day
    rewind nuem
    call getggbx(co2epak, nc4to8(" CO2"), nuem, nlon1, nlat, ib2p, 1)

    !--- get field for next mid-month day
    rewind nuem
    call getggbx(co2epal, nc4to8(" CO2"), nuem, nlon1, nlat, ib2n, 1)

    co2epak(1:ijpakx) = w1 * co2epal(1:ijpakx) + w2 * co2epak(1:ijpakx)

  else     !--- continue a run

    !--- get field for next mid-month day
    rewind nuem
    call getggbx(co2epal, nc4to8(" CO2"), nuem, nlon1, nlat, ib2n, 1)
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


