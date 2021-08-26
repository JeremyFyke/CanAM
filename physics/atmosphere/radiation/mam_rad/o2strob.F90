!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine o2strob(heat,rmu0,pmb,to2,effsrc,o2vf,amuvf,cpvf, &
                         kmx,kmxp, lmx,il1,il2)

  !***********************************************************************
  !*                                                                     *
  !*              subroutine o2strob                                     *
  !*                                                                     *
  !***********************************************************************
  !
  ! to calculate the solar heating due to absorption in schumann-runge
  ! continuum (src) and schumann-runge bands by the method of strobel (jrg,
  ! vol 83, p 6225, 1978) with taking into account the heating efficiency for
  ! src from mlynczack &solomon (jgr, vol 98, p 10517, 1993) (efficiency for srb
  ! is unit).
  ! the src heating efficiency and o2 column amount is calculated in thermdat
  ! subroutine and passed through common block thersh (arrays: effsrc and to2)
  !                                             v. fomichev, november, 1997

  ! called by mamrad
  ! calls nothing

  implicit none
  real :: g
  real :: heato2
  integer :: i
  integer :: il
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: kmx
  integer, intent(in) :: kmxp
  integer, intent(in) :: lmx
  real :: srb
  real :: src
  real :: src1
  real :: src2

  real, intent(inout), dimension(lmx,kmx) :: heat !< Variable description\f$[units]\f$
  real, intent(in), dimension(lmx,kmxp) :: pmb !< Variable description\f$[units]\f$
  real, intent(in), dimension(lmx) :: rmu0 !< Variable description\f$[units]\f$
  real, intent(in), dimension(kmx) :: to2 !< Variable description\f$[units]\f$
  real, intent(in), dimension(kmx) :: effsrc !< Variable description\f$[units]\f$
  real, intent(in), dimension(kmx) :: o2vf !< Variable description\f$[units]\f$
  real, intent(in), dimension(kmx) :: amuvf !< Variable description\f$[units]\f$
  real, intent(in), dimension(kmx) :: cpvf !< Variable description\f$[units]\f$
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
  !========================================================================
  do i = 1, kmx
    do il = il1, il2
      heato2 = 0.0
      if (rmu0(il) > 0.0) then

        !           * o2 amount: downward looking paths

        g=to2(i)*35./sqrt(1224.0*rmu0(il)*rmu0(il)+1.)

        !           * src:

        src1=2.716e6*exp(-1.e-17*g)
        src2=(5.902e23*exp(-2.9e-19*g)-3.312e23*exp(-1.7e-18*g) &
            -2.590e23*exp(-1.15e-17*g))/g
        src = (src1+src2)*effsrc(i)

        !           * srb:

        srb=1.463e5
        if (g>1.e18) srb=1./(1.113e-24*g+5.712e-15*sqrt(g))

        !           * o2 heating (k/s):

        heato2=o2vf(i)*(src+srb)/amuvf(i)/cpvf(i)
      end if

      !         * total heating (o2 heating is added to the values from
      !         * heat(kmx,lmx) array)

      heat(il,i) = heat(il,i) + heato2

    end do ! loop 10
  end do ! loop 20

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
