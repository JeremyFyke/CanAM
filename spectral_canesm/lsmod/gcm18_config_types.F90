!> Contains gcm18 types that hold configureable items
module gcm18_config_types

use phys_mpi_spectral_mod, only : phys_mpi_spectral_config_type

implicit none; private

!> The main configuration type for gcm18
type, public :: gcm18_config_type
  type(phys_mpi_spectral_config_type) ::  phys_mpi_config
end type gcm18_config_type

end module gcm18_config_types