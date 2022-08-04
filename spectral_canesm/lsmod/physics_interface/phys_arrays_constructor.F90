!> Sets up the arrays in phys_arrays_vars. In the case of dynamically allocated arrays arrays are explicitly allocated.
!! For static allocation, nothing is done.

  subroutine phys_arrays_constructor( pa )
! Dimensions that are defined in other modules
    use agcm_types_mod,  only : phys_arrays_type
    use agcm_types_mod,  only : options => phys_options
    use phys_parm_defs,  only : switch_gas_chem
    use chem_params_mod, only : levssad, nlvarc, nchdg, nlso4, nsfcem, nvdep, nwflx
    use compar,          only : nrmfld, kextt, isdust, isdiag, isdnum
    use msizes,          only : lonsz, ntld, ilev, ilg, ntrac, im
    use psizes_19,       only : levoz, levox, levsa
    use psizes_19,       only : ictem, ican, ignd, levozc, levwf, levair, nlklm, nrfp
    use rdmod,           only : nbs, nbl

    implicit none
    type(phys_arrays_type), intent(inout) :: pa   !< The phys_arrays type to be all allocated

#if defined(_DYNAMIC_ALLOCATION)
#  undef PHYARRDCL
#  define ALLOC_
#  undef ASSIGN_
#  undef DEALLOC_
#  include "memory_macros.h"
#  include "array_operations.inc"
#  include "phys_arrays.inc"
#endif ! DYNAMIC_ALLOCATION

  end subroutine phys_arrays_constructor

