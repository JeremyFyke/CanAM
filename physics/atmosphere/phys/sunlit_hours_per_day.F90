!> \file
!> \brief Compute the (inverse of) number of sunlit hours in a day at a given latitude
!!
!! @author Jason Cole and Mike Lazare
!

 subroutine sunlit_hours_per_day(latitude,         & ! Input
                                 sin_declination,  &
                                 cos_declination,  &
                                 pi,               &
                                 il1,              &
                                 il2,              &
                                 ilg,              &
                                 inv_frac_sunlit_hours ) ! Output

   implicit none

! Input

   integer, intent(in) :: il1 !< Index of first atmospheric column for calculations \f$[unitless]\f$
   integer, intent(in) :: il2 !< Index of last atmospheric column for calculations \f$[unitless]\f$
   integer, intent(in) :: ilg !< Total number of atmospheric columns \f$[unitless]\f$

   real, intent(in)    :: sin_declination !< Sine   of declination angle for current timestep \f$[unitless]\f$
   real, intent(in)    :: cos_declination !< Cosine of declination angle for current timestep \f$[unitless]\f$
   real, intent(in)    :: pi              !< Physical constant \f$[unitless]\f$

   real, intent(in), dimension(ilg) :: latitude !< Latitude for atmospheric columns \f$[degrees (radians?)]\f$

! Output

   real, intent(out), dimension(ilg) :: inv_frac_sunlit_hours !< Inverse of the fraction of sunlit hours in a day for current latitude and timestep \f$[unitless]\f$

! Parameters
   real, parameter :: hours_per_day = 24.0 ! Hours per day [hours]
   real, parameter :: earth_rotation_rate = 15.0 ! Rotation rate of Earth [degrees/hour]

! Local

   integer :: il
   real(kind=8) :: cos_sunrise_hour_angle ! Cosine of the solar hour angle at sunrise [unitless]
   real(kind=8) :: sunrise_hour_angle     ! Solar hour angle at sunrise [degrees]
   real(kind=8) :: rad2deg

   real, dimension(ilg) :: sunlit_hours ! Number of sunlit hours [hours]
   real, dimension(ilg) :: frac_sunlit_hours !< Fraction of sunlit hours in a day for current latitude and timestep \f$[unitless]\f$

   rad2deg = 180.0_8/pi

   ! Initialize arrays
   sunlit_hours      = 0.0
   !frac_sunlit_hours = 0.0
   inv_frac_sunlit_hours = 0.0

   do il=il1,il2
      cos_sunrise_hour_angle = -tan(latitude(il)) * (sin_declination/cos_declination) 
      if (cos_sunrise_hour_angle <= -1.0_8) then ! Sun is up all day
         sunlit_hours(il) = hours_per_day
      else if (cos_sunrise_hour_angle >= 1.0_8) then ! Sun is down all day
         sunlit_hours(il) = 0.0
      else ! Sun is up part of the day
         ! Compute the hour angle of the sunrise
         sunrise_hour_angle = acos(cos_sunrise_hour_angle) * rad2deg

         ! The portion of the day where the sun is up is symmetric about local solar noon.
         ! If one converts the sunrise solar angle to solar time, then assume
         ! it is symmetric then one get the result below. E.g., the same time passes between
         ! sunrise and local solar noon and then local solar noon and sunset.
         sunlit_hours(il) = 2.0 * real(sunrise_hour_angle) / earth_rotation_rate
      end if ! cos_sunrise_hour_angle
   enddo ! il

   ! Scale the number of sunlit hours by the number of hours per day.
   !frac_sunlit_hours = sunlit_hours / hours_per_day
   where (sunlit_hours > 0.0) inv_frac_sunlit_hours = hours_per_day / sunlit_hours

   return

 end subroutine sunlit_hours_per_day

!> \file
!> This routine computes the number of sunlit hours at a particular latitude for a given timestep.
! This is done using the equations in the following reference,
!\n
! Forsythe et al., a model comparison for daylength as a function of latitude and day of year, ecological modelling, 1995.
! https://www.sciencedirect.com/science/article/pii/030438009400034f
! https://gist.github.com/anttilipp/ed3ab35258c7636d87de6499475301ce
!\n
! NOTE: This subroutine actually returns the inverse of the number of sunlit hours
!!
!!There is no pre-git comments, as such there is no pre-git history
