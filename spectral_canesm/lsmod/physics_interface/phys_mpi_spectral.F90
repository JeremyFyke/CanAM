!> Extends the basic phys_mpi type with any modifications needed for the spectral dynamical core
#include "memory_macros.h"
#include "cppdef_config.h"
module phys_mpi_spectral_mod

  use phys_mpi_mod, only : phys_mpi_type, phys_mpi_spectral_config_type => phys_mpi_config_type

  implicit none; private

  type, public, extends(phys_mpi_type) :: phys_mpi_spectral_type
    contains
    procedure, public:: setup
  end type phys_mpi_spectral_type

  public :: phys_mpi_spectral_config_type

  contains

  subroutine setup(self, config, ioff, il1, il2, ioffz, il1z, kount, kstart)
    use compak

    class(phys_mpi_spectral_type),         intent(inout) :: self
    type(phys_mpi_spectral_config_type),   intent(in   ) :: config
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

end module phys_mpi_spectral_mod