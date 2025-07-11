!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine kissvec(seed,ran_arr,il1,il2,ilg)

  ! the  kiss (keep it simple stupid) random number generator. combines:
  ! (1) the congruential generator x(n)=69069*x(n-1)+1327217885, period 2^32.
  ! (2) a 3-shift shift-register generator, period 2^32-1,
  ! (3) two 16-bit multiply-with-carry generators, period 597273182964842497>2^59
  !  overall period>2^123
  ! this should be threadsafe

  implicit none
  !
  ! input
  !
  integer, intent(in) :: il1   !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2   !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilg   !< Total number of atmospheric columns \f$[unitless]\f$
  !
  ! inout
  !
  real(8), dimension (ilg), intent(inout)   :: ran_arr !< Variable description\f$[units]\f$

  integer(4), dimension(ilg, 4), intent(inout) :: seed !< Variable description\f$[units]\f$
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

  sz = size(ran_arr)
  do i = il1, il2
    seed(i,1)   = 69069_4 * seed(i,1) + 1327217885_4
    seed(i,2)   = mint (mint (mint (seed(i,2), 13_4), - 17_4), 5_4)
    seed(i,3)   = 18000_4 * iand (seed(i,3), 65535_4) &
                      + ishft (seed(i,3), - 16_4)
    seed(i,4)   = 30903_4 * iand (seed(i,4), 65535_4) &
                      + ishft (seed(i,4), - 16_4)
    kiss       = seed(i,1) + seed(i,2) &
                      + ishft (seed(i,3), 16_4) + seed(i,4)
    ran_arr(i) = kiss*2.328306e-10 + 0.5
  end do ! i

  return

  contains

  ! internal function
   integer function mint(k, n)
    integer(4) :: m !<
    integer(4) :: k !<
    integer(4) :: n !<

    mint = ieor (k, ishft (k, n) )
    return
   end function mint

end subroutine kissvec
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
