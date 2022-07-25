!> Definition of the Physics arrays for the spectral dynamical core
#include "memory_macros.h"
module phys_arrays_mod

  use agcm_types_mod, only : options => phys_options
  use agcm_types_mod, only : dims => phys_dims
  use phys_parm_defs, only : switch_gas_chem
  use chem_params_mod, only: levssad, nlvarc, nchdg, nlso4, nsfcem, nvdep, nwflx

  implicit none; private

!> Holds prognostic and diagnostic arrays used in the CCCma physics
  type, public :: phys_arrays_type

#  define PHYARRDCL
#  include "array_operations.inc"
#  include "phys_arrays.inc"

  end type phys_arrays_type

  !> Extension of the phys_arrays type needed for interfacing the physics with the spectral dynamical core
  type, public, extends(phys_arrays_type) :: phys_spectral_type
    contains
    procedure, public :: constructor
    procedure, public :: destructor
    procedure, public :: setup
    procedure, public :: pack11
  end type phys_spectral_type

  contains

!> Sets up the arrays in phys_arrays_vars. In the case of dynamically allocated arrays arrays are explicitly allocated.
!! For static allocation, nothing is done.
  subroutine constructor( self )
! Dimensions that are defined in other modules
    use compar,    only : nrmfld, kextt, isdust, isdiag, isdnum
    use msizes,    only : lonsz
    use psizes_19, only : ictem, ican, ignd, levozc, levwf, levair, nlklm
    use rdmod,     only : nbs, nbl

    class(phys_spectral_type), intent(inout) :: self   !< The phys_arrays type to be all allocated

    integer, pointer :: nrfp, ntld, ilev, ilg, ntrac, levoz, levox, im, levsa

    nrfp => dims%nrfp;    ntld => dims%ntld;     ilev => dims%ilev;     ilg => dims%ilg
    ntrac => dims%ntrac;  levoz => dims%levoz;   levox => dims%levox;
    im => dims%im; levsa => dims%levsa

#if defined(_DYNAMIC_ALLOCATION)
#  undef PHYARRDCL
#  define ALLOC_
#  undef ASSIGN_
#  undef DEALLOC_
#  include "array_operations.inc"
#  include "phys_arrays.inc"
#endif ! DYNAMIC_ALLOCATION

  end subroutine constructor

!> Deallocate all the arrays used in the phys_arrays type
  subroutine destructor(self)
    class(phys_spectral_type), target, intent(inout) :: self

#ifdef _DYNAMIC_ALLOCATION
#  undef PHYARRDCL
#  undef ALLOC_
#  undef ASSIGN_
#  define DEALLOC_
#  include "array_operations.inc"
#  include "phys_arrays.inc"
#endif

  end subroutine destructor

  !> Sets up the arrays used within the physics. In the case of dynamic/static allocation this
  !!  supercedes the 'unpack' functionality. When a pointer mode is supported this will point the
  !! row arrays (thread-based working array) into the pack arrays (persistent, array on every MPI tile).
  subroutine setup(self, ioff, il1, il2, ioffz, il1z, kount, kstart)
    use compak

    class(phys_spectral_type), intent(inout) :: self
    integer,                   intent(in   ) :: ioff   !< The offset from the beginning of the array
                                                       !! that the thread is working on
    integer,                   intent(in   ) :: il1    !< Starting index for the thread to work on
    integer,                   intent(in   ) :: il2    !< Ending index for the thread to work on
    integer,                   intent(in   ) :: ioffz  !< Offset for the explosive volcano forcing
    integer,                   intent(in   ) :: il1z   !< Index for the explosive volcano forcing
    integer,                   intent(in   ) :: kount  !< Current timestep of the model
    integer,                   intent(in   ) :: kstart !< First timestep of the model

    integer :: nil, ioff1, ioff2

    nil = il2-il1+1
    ioff1 = ioff + il1 ; ioff2 = ioff + dims%ilg

#undef PHYARRDCL
#undef ALLOC_
#undef DEALLOC_
#if defined(_DYNAMIC_ALLOCATION) || defined(_STATIC_ALLOCATION)
#define ASSIGN_
#undef POINT_
#elif defined(_POINTER_ASSIGNMENT)
#define POINT_
#undef ASSIGN_
#else
      stop 'Memory model (_DYNAMIC_ALLOCATION, _STATIC_ALLOCATION, or _POINTER_ASSIGNMENT)\\'//&
           'for phys_arrays must be specified at compile time'
#endif
#include "array_operations.inc"
#include "phys_arrays.inc"

     if (options%use_cosp) call cosp_canesm_input(ioff, il1, il2)

  end subroutine setup

  !> Pack the physics array back into the PAK/PAL arrays (only needed for non-pointer mode).
  subroutine pack11(self, ioff, il1, il2, ioffz, il1z)
    use compak

    class(phys_spectral_type), intent(inout) :: self
    integer,                   intent(in   ) :: ioff   !< The offset from the beginning of the array
                                                       !! that the thread is working on
    integer,                   intent(in   ) :: il1    !< Starting index for the thread to work on
    integer,                   intent(in   ) :: il2    !< Ending index for the thread to work on
    integer,                   intent(in   ) :: ioffz  !< Offset for the explosive volcano forcing
    integer,                   intent(in   ) :: il1z   !< Index for the explosive volcano forcing

#undef PHYARRDCL
#undef ALLOC_
#undef DEALLOC_
#if defined(_DYNAMIC_ALLOCATION) || defined(_STATIC_ALLOCATION)
#define PACK_
#undef ASSIGN_
#undef POINT_
#else
      stop 'Memory model (_DYNAMIC_ALLOCATION, _STATIC_ALLOCATION, or _POINTER_ASSIGNMENT)\\'//&
           'for phys_arrays must be specified at compile time'
#endif
#include "array_operations.inc"
#include "phys_arrays.inc"

  end subroutine pack11

end module phys_arrays_mod
