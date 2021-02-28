!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine alpwei3x(alpx,dalpx,delalpx, &
                          alp,dalp,delalp, &
                          wl,wosl,lsr,lm,nlat,iram)

  !     * sep 02/03 - m.lazare. reverse order of alpx,dalpx,delalpx.
  !     * feb 02/94 - m.lazare. previous version alpwei3.
  !     * oct 15/92 - m.lazare. previous version alpwei2.
  !     * jul 14/92 - r.laprise.previous version alpwei.
  !
  !     * normalize the legendre polynomials and their derivatives
  !     * by the gaussian weigths as required for the direct
  !     * transform from fourier to spectral.
  !     * delalp also includes the factor -0.5 required for the
  !     * divergence tendency term involving the kinetic energy.
  !
  implicit none
  integer :: i
  integer, intent(in) :: iram
  integer, intent(in) :: lm
  integer :: nj
  integer, intent(in) :: nlat
  integer :: nr

  !     * output fields:
  !
  real*8, intent(inout) , dimension(nlat,iram) :: alpx !< Variable description\f$[units]\f$
  real*8, intent(inout) , dimension(nlat,iram) :: dalpx !< Variable description\f$[units]\f$
  real*8, intent(inout) , dimension(nlat,iram) :: delalpx !< Variable description\f$[units]\f$
  !
  !     * input fields:
  !
  real*8, intent(in) , dimension(nlat,iram) :: alp !< Variable description\f$[units]\f$
  real*8, intent(in) , dimension(nlat,iram) :: dalp !< Variable description\f$[units]\f$
  real*8, intent(in) , dimension(nlat,iram) :: delalp !< Variable description\f$[units]\f$
  real*8, intent(in) , dimension(nlat) :: wl !< Variable description\f$[units]\f$
  real*8, intent(in) , dimension(nlat) :: wosl !< Variable description\f$[units]\f$
  integer, intent(in) :: lsr(2,lm+1) !< Variable description\f$[units]\f$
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
  !-----------------------------------------------------------------------
  nr=lsr(2,lm+1)-1
  do i=1,nr
    do nj=1,nlat
      alpx(nj,i)=   alp(nj,i)*wl(nj)
      dalpx(nj,i)=  dalp(nj,i)*wosl(nj)
      delalpx(nj,i)=delalp(nj,i)*wosl(nj)*(-0.5)
    end do
  end do ! loop 100
  !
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
