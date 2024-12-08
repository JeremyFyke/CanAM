!> Contains gcm18 types that hold configureable items
module agcm_types_mod

 implicit none; private

 type, public :: phys_options_type

! Character string indicating the choice of radiative transfer scheme.
! Current options are 'RADDRIV10' and 'RADDRIV11'
   character (len=16) :: scheme_rad
! Character string indicating the choice of the aeromx3data_resoln which indicates which level of interpolation lookup-table should be called
! for the optical properties of black carbon. Current possibilities are "LOW" for low resolution and "HIGH" for high resolution
   character (len=4)  :: aeromxdata_resoln
! Character string indicating the choice of the deep convection scheme.
! Options are ZM, AED (adaptive entrainment and detrainment)
   character (len=4)  :: scheme_deep_conv

   contains

   procedure, public :: initialize => initialize_phys_options
 end type phys_options_type

 type(phys_options_type), public, target, save :: phys_options

contains 


!> Set runtime configurable parameters affecting phys_arrays. Currently these are being set via CPP keys, but
!! there is hope that they may actually be set from a namelist
subroutine initialize_phys_options( self, nml_unit, mynode )
  implicit none

  class(phys_options_type), intent(inout) :: self !< Contains all configurable parameters affecting phys_arrays
  integer,                  intent(in   ) :: nml_unit !< Handle to the namelist file
  integer,                  intent(in   ) :: mynode   !< MPI CPU tile

  !--- Set the default radiative transfer scheme
  character(len=16) :: scheme_rad = "RADDRIV11"     ! Other option is 'RADDRIV10'
  character(len=4)  :: aeromxdata_resoln = "HIGH"   ! Other option is 'LOW' (only for bulk aerosol)
  !--- Set the default deep convection sceheme
  character(len=4)  :: scheme_deep_conv = "ZM"      ! Default is the "AED" (adaptive entrainment and detrainment) scheme
                         ! Other option is "ZM" (Zhang-McFarlane)

  self%scheme_rad = scheme_rad
  self%aeromxdata_resoln = aeromxdata_resoln

  return
end subroutine initialize_phys_options

end module agcm_types_mod
