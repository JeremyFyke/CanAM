!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine vraima3 (vtg,utg,tutg,tvtg,eg,ttg,sutg,svtg,xutg,xvtg, &
                          itrac,ntrac,ilg,lon,ilev,levs,cosj,a)
  !
  !     * oct 15/92 - m.lazare. cosj now a passed array for multi-
  !     *                       latitude formulation.
  !     * jul 14/92 - previous version vraima2.
  !
  !     * convert real :: tendencies to images one (in the old tradition).
  !     * NOTE THAT IN LOOP 100, THE L.H.S.'S OF (VTG,UTG) ARE MEANT TO
  !     * correspond to old model version (putg,pvtg) to allow old model
  !     * version mhanl4 to be used. (see appendix iii-1 of "ADIABATIC
  !     * formulation of the aes/ccc multi-level spectral general
  !     * circulation model" FOR REFERENCE).
  !     * similarily, (tutg,tvtg) are multiplied by (-1) because the
  !     * old model version used "BIG PEE" which acted like "-T".
  !
  implicit none
  real, intent(inout) :: a
  integer :: i
  integer, intent(inout) :: ilev  !< Number of vertical levels \f$[unitless]\f$
  integer, intent(inout) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(inout) :: itrac  !< Switch to indicate use of tracers in CanAM (0 = no, 1 = yes) \f$[unitless]\f$
  integer :: l
  integer, intent(inout) :: levs  !< Number of moisture levels in the vertical \f$[unitless]\f$
  integer, intent(inout) :: lon
  integer :: n
  integer, intent(inout) :: ntrac  !< Total number of tracers in atmospheric model \f$[unitless]\f$

  real, intent(inout), dimension(ilg,ilev) :: vtg !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: utg !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: tutg !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: tvtg !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: eg !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: ttg !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev,ntrac) :: xutg !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev,ntrac) :: xvtg !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,levs) :: sutg !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,levs) :: svtg !< Variable description\f$[units]\f$
  real*8, intent(in) , dimension(ilg) :: cosj !< Variable description\f$[units]\f$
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

  !-------------------------------------------------------------------
  do l=1,ilev
    do i=1,lon
      vtg (i,l) =-vtg (i,l) * (cosj(i)/a)
      utg (i,l) = utg (i,l) * (cosj(i)/a)
      tutg (i,l) =-tutg (i,l) * (cosj(i)/a)
      tvtg (i,l) =-tvtg (i,l) * (cosj(i)/a)
      eg   (i,l) = eg   (i,l) *((cosj(i)/a)**2)*2.
    end do ! loop 100
  end do ! loop 200
  if (itrac/=0) then
    do n=1,ntrac
      do l=1,ilev
        do i=1,lon
          xutg(i,l,n)=xutg(i,l,n)*(cosj(i)/a)
          xvtg(i,l,n)=xvtg(i,l,n)*(cosj(i)/a)
        end do
      end do
    end do ! loop 210
  end if
  !
  do l=1,levs
    do i=1,lon
      sutg (i,l) = sutg (i,l) * (cosj(i)/a)
      svtg (i,l) = svtg (i,l) * (cosj(i)/a)
    end do ! loop 300
  end do ! loop 400
  return
  !-----------------------------------------------------------------------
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
