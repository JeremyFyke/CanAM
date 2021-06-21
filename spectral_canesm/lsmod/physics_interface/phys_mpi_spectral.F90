!> Extends the basic phys_mpi module with any specific changes needed for the spectral dynamical core
#include "memory_macros.h"
#include "cppdef_config.h"
module phys_mpi_spectral_mod

  use phys_mpi_mod, only : phys_mpi_type
  use phys_mpi_mod, only : phys_mpi_spectral_options_type => phys_mpi_options_type
  use phys_mpi_mod, only : phys_mpi_spectral_options => options
  use phys_mpi_mod, only : phys_mpi_spectral_dims_type => phys_mpi_dims_type
  use phys_mpi_mod, only : phys_mpi_spectral_dims => dims

  implicit none; private

  !> Contains runtime options and various dimensions used throughout the physics
  type, public :: phys_mpi_spectral_config_type
    type(phys_mpi_spectral_options_type), pointer :: options !< Runtime configurable options
    type(phys_mpi_spectral_dims_type)   , pointer :: dims    !< Dimensions of arrays in the physics

    contains

    procedure, public :: initialize => initialize_config

    end type phys_mpi_spectral_config_type

  !> Extension of the phys_mpi type needed for interfacing the physics with the spectral dynamical core
  type, public, extends(phys_mpi_type) :: phys_mpi_spectral_type
    contains
    procedure, public:: setup
  end type phys_mpi_spectral_type

  public :: phys_mpi_spectral_options_type
  public :: phys_mpi_spectral_options
  public :: phys_mpi_spectral_dims_type
  public :: phys_mpi_spectral_dims

  contains

  !> Sets up the arrays used within the physics. In the case of dynamic/static allocation this
  !!  supercedes the 'unpack' functionality. When a pointer mode is supported this will point the
  !! row arrays (thread-based working array) into the pack arrays (persistent, array on every MPI tile).
  subroutine setup(self, ioff, il1, il2, ioffz, il1z, kount, kstart)
    use compak

    class(phys_mpi_spectral_type),         intent(inout) :: self
    integer,                               intent(in   ) :: ioff !< The offset from the beginning of the array
                                                                 !! that the thread is working on
    integer,                               intent(in   ) :: il1  !< Starting index for the thread to work on
    integer,                               intent(in   ) :: il2  !< Ending index for the thread to work on
    integer,                               intent(in   ) :: ioffz  !< Offset for the explosive volcano forcing
    integer,                               intent(in   ) :: il1z   !< Index for the explosive volcano forcing
    integer,                               intent(in   ) :: kount  !< Current timestep of the model
    integer,                               intent(in   ) :: kstart !< First timestep of the model


    integer :: i, nil

#   if defined(_DYNAMIC_ALLOCATION) || defined(_STATIC_ALLOCATION)
#     include "unpack10.inc"
#   elif defined(_POINTER_ASSIGNMENT)
#     include "assign_row_to_pak.inc"
#   else
      stop 'Memory model (_DYNAMIC_ALLOCATION, _STATIC_ALLOCATION, or _POINTER_ASSIGNMENT)\\'//
           'for phys_mpi must be specified at compile time'
#   endif

  end subroutine setup

  subroutine initialize_config( self, nml_unit )
    class(phys_mpi_spectral_config_type), intent(inout) :: self
    integer, optional, intent(in)                       :: nml_unit !< Handle to the opened namelist

    self%options => phys_mpi_spectral_options
    call self%options%initialize(nml_unit)
    self%dims => phys_mpi_spectral_dims
    call self%dims%initialize(nml_unit)

  end subroutine initialize_config

end module phys_mpi_spectral_mod