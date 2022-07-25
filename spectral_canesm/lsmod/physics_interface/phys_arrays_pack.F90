  !> Pack the physics array back into the PAK/PAL arrays (only needed for non-pointer mode).
  subroutine phys_arrays_pack(pa, ioff, il1, il2, ioffz, il1z)
    use compak
    use agcm_types_mod, only : phys_arrays_type
    use agcm_types_mod, only : options => phys_options
    use phys_parm_defs, only : switch_gas_chem

    implicit none
    type(phys_arrays_type), intent(inout) :: pa
    integer,                intent(in   ) :: ioff   !< The offset from the beginning of the array
                                                       !! that the thread is working on
    integer,                intent(in   ) :: il1    !< Starting index for the thread to work on
    integer,                intent(in   ) :: il2    !< Ending index for the thread to work on
    integer,                intent(in   ) :: ioffz  !< Offset for the explosive volcano forcing
    integer,                intent(in   ) :: il1z   !< Index for the explosive volcano forcing

    integer :: ioff1, ioff2

    ioff1 = ioff + il1
    ioff2 = ioff + il2


#undef PHYARRDCL
#undef ALLOC_
#undef DEALLOC_
#undef ASSIGN_
#undef POINT_
#if defined(_DYNAMIC_ALLOCATION) || defined(_STATIC_ALLOCATION)
#define PACK_
#include "memory_macros.h"
#include "array_operations.inc"
#include "phys_arrays.inc"
#elif defined(_POINTER_ASSIGNMENT)
#undef PACK_
#else
      stop 'Memory model (_DYNAMIC_ALLOCATION, _STATIC_ALLOCATION, or _POINTER_ASSIGNMENT)\\'//&
           'for phys_arrays must be specified at compile time'
#endif

  end subroutine phys_arrays_pack
