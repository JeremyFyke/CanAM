!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine coolw(cw,cmh2o,t,amuvf,pvf,kmx,lmx,il1,il2)

  !****************************************************************************
  !*                                                                          *
  !*                       subroutine  coolw                                  *
  !*                                                                          *
  !****************************************************************************
  !
  ! to calculate cooling rate due to rotational h2o band (cooling-to-space
  ! approximation, lte).
  ! method used: gordiets & markov (1982), desribed by fomichev et al. (jatp,
  ! 1986, vol. 48, no 6, pp 529-544).
  !                                          v fomichev, october, 1999
  ! called by mamrad
  ! calls nothing

  implicit none
  real :: alta
  real :: f1
  real :: f2
  real :: fl
  integer :: il
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer :: k
  integer, intent(in) :: kmx
  integer, intent(in) :: lmx
  real :: t2
  real :: ta

  !
  ! output:
  ! cw - cooling rate in k/sec*(specific heat)

  real, intent(inout), dimension(lmx,kmx) :: cw !< Variable description\f$[units]\f$

  ! input (all input data are specified for a level in question):
  ! cmh2o - h2o mass mixing ratio
  ! t - temperature (k)

  real, intent(in), dimension(lmx,kmx) :: cmh2o !< Variable description\f$[units]\f$
  real, intent(in), dimension(lmx,kmx) :: t !< Variable description\f$[units]\f$
  real, intent(in), dimension(kmx) :: amuvf !< Variable description\f$[units]\f$
  real, intent(in), dimension(kmx) :: pvf !< Variable description\f$[units]\f$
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
  !----------------------------------------------------------------------
  !     * initialize.
  !
  do k=1,kmx
    do il=il1,il2
      cw(il,k)=0.
    end do
  end do ! loop 5
  !
  do k=1,kmx
    do il = il1,il2

      t2 = t(il,k)*t(il,k)

      ! to define the optical depth:
      ta = 1.096e12*amuvf(k)*pvf(k)*cmh2o(il,k)/t2

      ! escape function:
      alta = log(ta)
      if (alta<=1) then
        fl=1.           ! to avoid dividing by zero... l>1 in this case
      else
        alta = log(ta*alta)
        f1 = 373.1*sqrt(pvf(k)/(ta*t(il,k)*sqrt(t(il,k))))
        f2 = 1.2/ta*(1.2+.5*alta+1.2/alta)
        fl = f1+f2
        if (fl>1) fl = 1.
      end if

      ! cooling rate:
      cw(il,k) = 2007.*cmh2o(il,k)*t2*fl

    end do ! loop 20
  end do ! loop 10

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
