!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine alpdy3x(dalp,alp,lsr,lm,epsi,nlat,iram)
  !
  !     * oct 29/03 - m. lazare. reverse order of polynomials
  !     *                        and do over all latitudes.
  !     * oct 15/92 - previous version alpdy3.
  !     * jul 14/92 - previous version alpdy2.
  !
  !     * sets dalp to n-s derivative of legendre polynomials in alp.
  !     * epsi contains precomputed constants.
  !     * lsr contains row length onfo.
  !
  implicit none
  real*8 :: alpilm
  real*8 :: fns
  integer, intent(in) :: iram
  integer :: k
  integer :: kl
  integer :: kr
  integer, intent(in) :: lm
  integer :: m
  integer :: ms
  integer :: nj
  integer, intent(in) :: nlat
  real*8, intent(inout) , dimension(nlat,iram) :: dalp !< Variable description\f$[units]\f$
  real*8, intent(in) , dimension(nlat,iram) :: alp !< Variable description\f$[units]\f$
  real*8, intent(in) , dimension(iram) :: epsi !< Variable description\f$[units]\f$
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
  !--------------------------------------------------------------------
  do m=1,lm
    ms=m-1
    kl=lsr(2,m)
    kr=lsr(2,m+1)-2
    do k=kl,kr
      fns=float(ms+k-kl)
      do nj=1,nlat
        alpilm=0.
        if (k>kl) alpilm=alp(nj,k-1)
        dalp(nj,k)=(fns+1)*epsi(k)*alpilm-fns*epsi(k+1)*alp(nj,k+1)
      end do ! loop 200
    end do ! loop 210
    !
    do nj=1,nlat
      dalp(nj,kr+1)=0.
    end do ! loop 220
  end do ! loop 300
  !
  return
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
