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
#define PACK_
#if defined(_DYNAMIC_ALLOCATION) || defined(_STATIC_ALLOCATION)
#include "memory_macros.h"
#include "array_operations.inc"
#include "phys_arrays.inc"
#elif defined(_POINTER_ASSIGNMENT)
#include "array_operations.inc"

IF_BLOCK(options%explvol)
  MKSARR3DN(sw_ext_sa_row ,  sw_ext_sa_pak, ilg, levsa, nbs)
  MKSARR3DN(sw_ext_sa_rol ,  sw_ext_sa_pal, ilg, levsa, nbs)
  MKSARR3DN(sw_ssa_sa_row ,  sw_ssa_sa_pak, ilg, levsa, nbs)
  MKSARR3DN(sw_ssa_sa_rol ,  sw_ssa_sa_pal, ilg, levsa, nbs)
  MKSARR3DN(sw_g_sa_row   ,    sw_g_sa_pak, ilg, levsa, nbs)
  MKSARR3DN(sw_g_sa_rol   ,    sw_g_sa_pal, ilg, levsa, nbs)
  MKSARR3DN(lw_ext_sa_row ,  lw_ext_sa_pak, ilg, levsa, nbl)
  MKSARR3DN(lw_ext_sa_rol ,  lw_ext_sa_pal, ilg, levsa, nbl)
  MKSARR3DN(lw_ssa_sa_row ,  lw_ssa_sa_pak, ilg, levsa, nbl)
  MKSARR3DN(lw_ssa_sa_rol ,  lw_ssa_sa_pal, ilg, levsa, nbl)
  MKSARR3DN(lw_g_sa_row   ,    lw_g_sa_pak, ilg, levsa, nbl)
  MKSARR3DN(lw_g_sa_rol   ,    lw_g_sa_pal, ilg, levsa, nbl)
  MKSARR2DN(w055_ext_sa_row, w055_ext_sa_pak, ilg, levsa)
  MKSARR2DN(w055_ext_sa_rol, w055_ext_sa_pal, ilg, levsa)
  MKSARR2DN(w110_ext_sa_row, w110_ext_sa_pak, ilg, levsa)
  MKSARR2DN(w110_ext_sa_rol, w110_ext_sa_pal, ilg, levsa)
  MKSARR2DN(pressure_sa_row, pressure_sa_pak, ilg, levsa)
  MKSARR2DN(pressure_sa_rol, pressure_sa_pal, ilg, levsa)
IF_BLOCK_END(options%explvol)
#else
      stop 'Memory model (_DYNAMIC_ALLOCATION, _STATIC_ALLOCATION, or _POINTER_ASSIGNMENT)\\'//&
           'for phys_arrays must be specified at compile time'
#endif

  end subroutine phys_arrays_pack
