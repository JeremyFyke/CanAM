!> \file
!> \brief Pack the physics array back into the PAK/PAL arrays (only needed for non-pointer mode).
!!
!! @author Andrew Shao and Deji Akingunola
!
  !> 
  subroutine phys_arrays_pack(pa, ioff, il1, il2, ioffz, il1z, kount)
    use compak
    use times_mod,      only : kstart
    use agcm_types_mod, only : phys_arrays_type
    use agcm_types_mod, only : options => phys_options
    use agcm_types_mod, only : diag_options => phys_diag

    implicit none
    type(phys_arrays_type), intent(inout) :: pa
    integer,                intent(in   ) :: ioff   !< The offset from the beginning of the array
                                                       !! that the thread is working on
    integer,                intent(in   ) :: il1    !< Starting index for the thread to work on
    integer,                intent(in   ) :: il2    !< Ending index for the thread to work on
    integer,                intent(in   ) :: ioffz  !< Offset for the explosive volcano forcing
    integer,                intent(in   ) :: il1z   !< Index for the explosive volcano forcing
    integer,                intent(in   ) :: kount  !< Current model timestep \f$[unitless]\f$

    integer :: ioff1, ioff2

    ioff1 = ioff + il1
    ioff2 = ioff + il2

#define KOUNT_OPTION  kount == kstart
#define PHY_INVARIANTS  .false.

#undef PHYARRDCL
#undef ALLOC_
#undef DEALLOC_
#undef ASSIGN_
#undef POINT_
#define PACK_
#include "array_operations.inc"
#include "phys_arrays.inc"

  end subroutine phys_arrays_pack
