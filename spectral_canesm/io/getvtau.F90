!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine getvtau(vtaupak, vtaupal, nlon1, nlat, &
                   irefyr, irefmn, kount, ijpak, nuvt)
  !

  !     * dec 20, 2016 - j. cole.    modified code so it can read the data
  !                                  as fully transient, repeated annual cycle
  !                                  or repeating a particular month.
  !
  !     * april 17, 2015 - m.lazare.     cosmetic revision (same name kept)
  !     *                                to have "keeptim" common block
  !     *                                definition line in upper case,
  !     *                                so that "myrssti" does not conflict
  !     *                                with the cpp directive (compiler
  !     *                                warnings generated).
  !
  !***********************************************************************
  ! read monthly averaged sato et al (1993) stratospheric volcanic aerosol
  ! optical depths from a file every mid month day.
  ! this is a multi year data set (currently for years 1850-2002) so this
  ! routine also depends on iyear, passed in via common /keeptim/.
  !
  ! larry solheim nov,2007
  !***********************************************************************

  use msizes, only: ilat
  implicit none
  integer, intent(in) :: ijpak
  integer, intent(in) :: kount  !< Current model timestep \f$[unitless]\f$
  integer, intent(in) :: nlat
  integer, intent(in) :: nlon1
  integer, intent(in) :: nuvt
  integer, intent(in) :: irefyr !< Reference year\f$[units]\f$
  integer, intent(in) :: irefmn !< Reference month\f$[units]\f$

  real, intent(inout), dimension(ijpak) :: vtaupak !< pak is the interpolated value\f$[units]\f$
  real, intent(out),   dimension(ijpak) :: vtaupal !< pal is the target value\f$[units]\f$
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
  integer :: ll
  integer, external :: nc4to8
  real :: w1
  real :: w2

  ijpakx = (nlon1 - 1) * ilat

  !.....determine the year for which data is required
  call transients_io_params(irefyr, irefmn, ib2n, ib2p, w1, w2, "GETVTAU ", .true.)


  if (kount == 0) then     !--- starting up

    rewind nuvt
    call getggbx(vtaupak, nc4to8("VTAU"), nuvt, nlon1, nlat, ib2p, 1)

    !--- get field for next mid-month day
    rewind nuvt
    call getggbx(vtaupal, nc4to8("VTAU"), nuvt, nlon1, nlat, ib2n, 1)

    vtaupak(1:ijpakx) = w1 * vtaupal(1:ijpakx) + w2 * vtaupak(1:ijpakx)

  else     !--- continue a run

    !--- get field for next mid-month day
    rewind nuvt
    call getggbx(vtaupal, nc4to8("VTAU"), nuvt, nlon1, nlat, ib2n, 1)
  end if

  return
end subroutine getvtau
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
