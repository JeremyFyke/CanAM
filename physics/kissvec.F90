!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine kissvec(seed1,seed2,seed3,seed4,ran_arr,il1,il2,ilg)

  ! the  kiss (keep it simple stupid) random number generator. combines:
  ! (1) the congruential generator x(n)=69069*x(n-1)+1327217885, period 2^32.
  ! (2) a 3-shift shift-register generator, period 2^32-1,
  ! (3) two 16-bit multiply-with-carry generators, period 597273182964842497>2^59
  !  overall period>2^123
  ! this should be threadsafe

  implicit none

  !
  ! inout
  !

  real(8), dimension (ilg), intent(inout)   :: ran_arr !< Variable description\f$[units]\f$

  integer(4), dimension(ilg), intent(inout) :: seed1 !< Variable description\f$[units]\f$
  integer(4), dimension(ilg), intent(inout) :: seed2 !< Variable description\f$[units]\f$
  integer(4), dimension(ilg), intent(inout) :: seed3 !< Variable description\f$[units]\f$
  integer(4), dimension(ilg), intent(inout) :: seed4 !< Variable description\f$[units]\f$

  !
  ! input
  !

  integer, intent(in) :: il1   !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2   !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilg   !< Total number of atmospheric columns \f$[unitless]\f$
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
  ! local
  !

  integer    :: i !<
  integer    :: sz !<
  integer    :: kiss !<
  integer(4) :: m !<
  integer(4) :: k !<
  integer(4) :: n !<

  ! inline function
  m(k, n) = ieor (k, ishft (k, n) )

  sz = size(ran_arr)
  do i = il1, il2
    seed1(i)   = 69069_4 * seed1(i) + 1327217885_4
    seed2(i)   = m (m (m (seed2(i), 13_4), - 17_4), 5_4)
    seed3(i)   = 18000_4 * iand (seed3(i), 65535_4) &
                      + ishft (seed3(i), - 16_4)
    seed4(i)   = 30903_4 * iand (seed4(i), 65535_4) &
                      + ishft (seed4(i), - 16_4)
    kiss       = seed1(i) + seed2(i) &
                      + ishft (seed3(i), 16_4) + seed4(i)
    ran_arr(i) = kiss*2.328306e-10 + 0.5
  end do ! i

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
