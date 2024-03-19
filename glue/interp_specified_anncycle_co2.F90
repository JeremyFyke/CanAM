!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine interp_specified_anncycle_co2(co2_lowlev_anncycle, day)
  !
  !     * aug 10/2013 - m.lazare.
  !
  !     * interpolates between twelve mid-month values representing
  !     * departure from annual mean of co2_ppm, to be added
  !     * to co2_ppm (conserving annual mean) to get specified
  !     * co2 for lowest level under that cpp option.
  !
  !     * co2_lowlev_anncycle = interpolated value to add to annual mean.
  !
  !     * day    = current day.
  !     * mdayt  = date of next mid-month.
  !
  !     * internal:
  !     * mdayt1 = date of previous mid-month.
  !     * mon    = integer :: number of next mid-month (ie may=5).
  !     * mon1   = integer :: number of previous mid-month.
  !
  use times_mod,   only: delt, mdayt, stepsm
  use phys_consts, only: daylnt
  implicit none

  real, intent(out)   :: co2_lowlev_anncycle !< Variable description\f$[units]\f$
  real, intent(in)    :: day      !< Real values of current day \f$[seconds]\f$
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
  !
  real :: flday !<
  real :: daysl !<
  real :: stepsl !<
  real :: co2m !<
  real :: co2p !<
  integer :: l !<
  integer :: m !<
  integer :: mm !<
  integer :: mon !<
  integer :: mon1 !<
  integer :: mdayt1 !<
  !
  !     * mid-month specified co2 departure from annual mean.
  !
  real, dimension(12), parameter :: co2t  = &!<
           [ 0.725193, 1.12429,        1.22137,   0.950729, &
            0.504833, 5.2302983e-04, -0.434364, -0.958304,  &
           -1.55863, -1.24994,       -0.469586,  0.217938 ]
  !
  !     * mid-month julian day values as per usual.
  !
  integer, dimension(12), parameter :: mmd = &!<
                                      [16, 46, 75,106,136,167,197,228,259,289,320,350]
  !--------------------------------------------------------------------
  !
  !     * get previous mid-month target for initialization at kount=0.
  !
  m=0
  do mm=1,12
    if (mmd(mm)==mdayt) m=mm
  end do
  mon=m
  l=m-1
  if (l==0) l=12
  mdayt1=mmd(l)
  mon1=l
  !
  flday=real(mdayt1)
  if (flday>day) flday=flday-365.
  daysl=day-flday
  stepsl=daysl * daylnt/delt
  co2p=co2t(mon)
  co2m=co2t(mon1)
  !
  !     * now interpolate.
  !
  co2_lowlev_anncycle = (stepsm*co2m + stepsl*co2p) / (stepsl+stepsm)

  return
end subroutine interp_specified_anncycle_co2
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
