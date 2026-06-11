!> \file nan_artihmetic
!> This module contanins calculations that allow NaNs 
!!
!! @author Carsten Abraham
!

module nan_artihmetic

use, intrinsic :: ieee_arithmetic
implicit none

private 

public :: max2_ignore_nan, min2_ignore_nan

contains 

  pure elemental function max2_ignore_nan(a, b) result(c)
    !> Function to return the maximum of two values or arrays 
    !> that ignores possible NaNs 
    implicit none

    real, intent(in) :: a, b
    real :: c
    logical :: a_is_nan, b_is_nan
    
    !Evaluate whether input is already NaN
    a_is_nan = ieee_is_nan(a)
    b_is_nan = ieee_is_nan(b)
  
    if (a_is_nan .and. b_is_nan) then
      c = ieee_value(0.0, ieee_quiet_nan) 
    else if (a_is_nan) then
      c = b
    else if (b_is_nan) then
      c = a
    else
      c = max(a, b)
    end if
  
  end function max2_ignore_nan


  pure elemental function min2_ignore_nan(a, b) result(c)
    !> Function to return the minimum of two values or arrays 
    !> that ignores possible NaNs
    implicit none

    real, intent(in) :: a, b
    real :: c
    logical :: a_is_nan, b_is_nan
 
    !Evaluate whether input is already NaN
    a_is_nan = ieee_is_nan(a)
    b_is_nan = ieee_is_nan(b)

    if (a_is_nan .and. b_is_nan) then
      c = ieee_value(0.0, ieee_quiet_nan)
    else if (a_is_nan) then
      c = b
    else if (b_is_nan) then
      c = a  
    else
      c = min(a, b)
    end if
  
  end function min2_ignore_nan

end module nan_artihmetic
