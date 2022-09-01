  !> Sets up the arrays used within the physics. In the case of dynamic/static allocation this
  !!  supercedes the 'unpack' functionality. When a pointer mode is supported this will point the
  !! row arrays (thread-based working array) into the pack arrays (persistent, array on every MPI tile).
  subroutine phys_arrays_setup(pa, ioff, il1, il2, ioffz, il1z, kount, kstart)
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
    integer,                intent(in   ) :: kount  !< Current timestep of the model
    integer,                intent(in   ) :: kstart !< First timestep of the model

    integer :: nil, ioff1, ioff2, ioffg

    nil = il2-il1+1
    ioff1 = ioff + il1
    ioff2 = ioff + il2
    ioffg = ioff + ilg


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

#include "memory_macros.h"
#include "array_operations.inc"
#include "phys_arrays.inc"

     if (options%use_cosp) call cosp_canesm_input(ioff, il1, il2)

  end subroutine phys_arrays_setup

