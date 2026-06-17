!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Carsten Abraham
!
!
module interpolation
    implicit none

contains 

    pure function lerp(a, b, t) result(interpolated)
    ! Computes the linear interpolation between a and b, if the parameter t is inside [​0​, 1) (the linear extrapolation otherwise),
    ! i.e. the result of a+t(b−a).
        implicit none
        real, intent(in) :: a, b, t
        real :: interpolated
        interpolated = (1 - t) * a + t * b  ! better stability than a + t*(b-a) when t~=1
    end function lerp

    subroutine pw_linear_inter_1d(n_in, z_in, x_in, n_out, z_out, x_out)
!
!         * piecewise linearly interpolate a state variable from one set 
!           of 1-d coordinates to a new one

        implicit none
!
!         * i/o scalars
        integer, intent(in)                 :: n_in    ! Number of data points of original array
        integer, intent(in)                 :: n_out   ! Number of data points of interpolated array
!
!         * i/o arrays
!   
        real, intent(in), dimension(n_in)   :: x_in    ! Original input data
        real, intent(in), dimension(n_in)   :: z_in    ! Coordinates of input data
        real, intent(out), dimension(n_out) :: x_out   ! Data array of interpolated values
        real, intent(in), dimension(n_out)  :: z_out   ! Coordintates to which the data should be interpolated
!
!         * internal scalars     
!
        integer                             :: i       ! Looping integer for the coordinates of the  
        integer                             :: n       ! Looping integer for the 
!
!         * internal logicals
        logical                             :: l_stop  ! logical variable to stop the search loop

        ! Piecewise linear interpolation loop
        do i = 1, n_out                      ! Loop through all desired output coordinates
            l_stop = .true.                  ! Logical to stop the while loop when the two elements to interpolate 
                                             ! between have been identified
            n = 1                            ! Integer to loop through the elements of the input array 
            ! Loop through the input array until closest elements are found
            do while (l_stop)                 
                ! Identify the two adjacent array elemtents in the input array to the desired coordinate
                if ((z_in(n) < z_out(i) .and. z_out(i) < z_in(n+1)) & 
                         .or.  (z_in(n) > z_out(i) .and. z_out(i) > z_in(n+1))) then
                    ! Calculate the new value through linear interpolation between the two data points  
                    x_out(i) = x_in(n) + (x_in(n+1)-x_in(n)) / (z_in(n+1) - z_in(n)) * & 
                                      (z_out(i)-z_in(n))
                    ! Stop the loop for this desired element
                    l_stop = .false.
                ! Do not interpolate if the output coordinate equals the input coordinate
                else if (z_in(n) == z_out(i)) then
                    ! Set the desired value to the input value
                    x_out(i) = x_in(n)
                    ! Stop the loop for this desired element
                    l_stop = .false.
                else
                    ! Increase the element index of the input array if no neighbouring elements were identified
                    n = n+1
                end if
            end do
        end do
        return
    !> \file
    !> A simple piece-wise linear interpolation function. 
    !! For each cordinate value to which the data should be interpolated this routine
    !! searches for the two nearest points (lower and upper bound) in the original array
    !! and linearly interpolates to the desired coordinate. 
    !
    !! --------> ATTENTION <--------
    !! This routine can only interpolate and not extrapolate. Make sure that the 
    !! minimum and maxium coordinates of the desired interpolation points are 
    !! respectively larger and lower than the minimum and maximum coordinates 
    !! of the original array. Also, the original coordinates have to be ordered in 
    !! increasing or decreasing order. The coordinates to which is interpolated to 
    !! are not required to be sorted. 
    end subroutine pw_linear_inter_1d

end module interpolation
