module tropopause_mod
   implicit none
contains
   pure real function wmo_tropopause(temperature, geopotential_height, start_level)
      !---------------------------------------------------------------------------
      ! WMO thermal tropopause pressure (WMO 1957 definition)
      !
      ! The tropopause is the lowest level where the mean lapse rate from that
      ! level to any level within the next 2 km does not exceed 2 °C km⁻¹.
      !
      ! Arguments:
      !   temperature:
      !       temperature array [K], orderding of TOA -> surface
      !   geopotential_height:
      !         geopotential height array [m], same ordering
      !   start_level:
      !       first level index to start the search, must be between
      !       size(temperature) and 1. Used to avoid boundary layer inversions.
      !
      ! Returns:
      !   trop_index - tropopause index, or -999.0 if not found
      !---------------------------------------------------------------------------
      use phys_consts, only : grav
      use interpolation, only: lerp

      implicit none

      integer, intent(in) :: start_level             !< First index to begin search
      real, intent(in) :: temperature(:)             !< Temperature \f$[K]\f$
      real, intent(in) :: geopotential_height(:)     !< Geopotential height \f$[m2/s2]\f$

      ! work values
      real, parameter :: check_depth = 2000.0 * grav ! Altitude above the trop that lapse rate must be satisfied [m2/s2]
      real, parameter :: lapse_rate = 2.0e-3         ! Lapse rate [K/m]
      real :: gamma_ij, gamma_jk  ! mid-level lapse rates
      real :: check_height        ! altitude above the tropopause
      real :: dz                  ! altitude difference between levels 
      real :: dT                  ! temperature difference between levels
      logical :: valid            ! check that trop is valid
      integer :: i, j             ! loop indices

      wmo_tropopause = -999.0 ! output pressure

      ! check each altitude to see if lapse rate is satisfied. Once found make sure it is satisfied
      ! for entire `check_depth` region. If not, keep moving up. Once actual trop is found, linearly
      ! interpolate between indices.
      outer: do i = start_level - 1, 1, -1

         dz = (geopotential_height(i) - geopotential_height(i+1)) / grav
         dT = temperature(i) - temperature(i+1)
         gamma_ij = -dT / dz  ! lapse rate, positive = stable

         ! lapse rate > target, keep moving up
         if (gamma_ij > lapse_rate) cycle outer

         valid = .true.  ! assume things are fine to start
         check_height = geopotential_height(i) + check_depth

         ! check that there are no altitudes within check_depth that have a larger lapse rater than the target
         inner: do j = i - 1, 1, -1

            ! outside check range, found tropopause
            if (geopotential_height(j) >= check_height) exit inner

            dz = (geopotential_height(j) - geopotential_height(j+1)) / grav
            dT = temperature(j) - temperature(j+1)
            gamma_jk = -dT / dz

            if (gamma_jk > lapse_rate) then
               valid = .false.
               exit inner
            end if

         end do inner

         if (valid) then
            if (i == start_level - 1) then
               wmo_tropopause = i + 0.5  ! return first dT/dz altitude
               return
            end if

            ! Linear interpolation in coordinate space to the lapse rate level
            dz = (geopotential_height(i+1) - geopotential_height(i+2)) / grav
            dT = temperature(i+1) - temperature(i+2)
            gamma_jk = -dT / dz
            wmo_tropopause = lerp(i + 1.5, i + 0.5, (lapse_rate - gamma_jk) / (gamma_ij - gamma_jk))
            
            exit outer
         end if

      end do outer

   end function
end module