!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine getracna3(nf,tracna,ilev,lh,itrac,ntrac,ntracn, &
                     indxna,itrnam,itric,itrlvs,itrlvf, &
                     ijpak,nlon,nlat,gg)
  !
  !     * feb 20/2004 - j.scinocca. new version (getracna3) for gcm13d
  !     *                           onward, passing in and using itrlvs
  !     *                           and itrlvf as subset of complete
  !     *                           vertical domain for non-advected
  !     *                           tracers.
  !     * dec 10/2003 - m.lazare.   new version (getracna2) for gcm13c:
  !     *                           modified for mpi.
  !     * oct 31/2002 - j.scinocca. previous version getracna.
  !
  !     * selectively gets non-advected tracers for spectral case.
  !
  implicit none
  integer, intent(in) :: ijpak
  integer, intent(in) :: ilev  !< Number of vertical levels \f$[unitless]\f$
  integer, intent(in) :: itrac  !< Switch to indicate use of tracers in CanAM (0 = no, 1 = yes) \f$[unitless]\f$
  integer :: l
  integer :: n
  integer :: nam
  integer, intent(in) :: nf
  integer, intent(in) :: nlat
  integer, intent(in) :: nlon
  integer :: nn
  integer, intent(in) :: ntrac  !< Total number of tracers in atmospheric model \f$[unitless]\f$
  integer, intent(in) :: ntracn !< Variable description\f$[units]\f$
  !
  real, intent(in), dimension(ijpak,ilev,ntracn) :: tracna !< Variable description\f$[units]\f$
  integer, intent(in), dimension(ntrac) :: itrnam !< Variable description\f$[units]\f$
  integer, intent(in), dimension(ntrac) :: indxna !< Variable description\f$[units]\f$
  integer, intent(in), dimension(ntrac) :: itric !< Variable description\f$[units]\f$
  integer, intent(in), dimension(ntrac) :: itrlvs !< Variable description\f$[units]\f$
  integer, intent(in), dimension(ntrac) :: itrlvf !< Variable description\f$[units]\f$
  integer, intent(in), dimension(ilev) :: lh !< Variable description\f$[units]\f$
  !
  !     * work field:
  !
  real, intent(in), dimension(1) :: gg !< Variable description\f$[units]\f$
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
  !--------------------------------------------------------------------------
  do nn = 1,ntracn
    n = indxna(nn)
    if (itric(n) == 1) then
      nam = itrnam(n)
      do l = itrlvs(n),itrlvf(n)
        call getggbx(tracna(1,l,nn),nam,nf,nlon,nlat,0,lh(l),gg)
      end do ! loop 200
    end if
  end do ! loop 300
  return
  !--------------------------------------------------------------------------
end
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
