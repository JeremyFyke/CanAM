!> \file
!> \brief Sets up the arrays in phys_arrays_vars. In the case of dynamically allocated arrays arrays are explicitly allocated.
!! For static allocation, nothing is done.
!!
!! @author Andrew Shao and Deji Akingunola
!

  subroutine phys_arrays_constructor( pa )
! Dimensions that are defined in other modules
    use agcm_types_mod,  only : phys_arrays_type, options => phys_options, &
                                diag_options => phys_diag
    use chem_params_mod, only : levssad, nlvarc, nchdg, nlso4, nsfcem, nvdep, &
                                nwflx, nchl
    use compar,          only : kextt, isdust, isdiag, isdnum
    use sdparm,          only : isaint, kints
    use msizes,          only : lonsz, ntld, ilev, klev, ilevp2, ilg, ntrac, im
    use psizes_19,       only : levoz, levox, levsa, icanp1, ictemp1, ictemp2
    use psizes_19,       only : ictem, ican, ignd, nslopes, levozc, levwf, levair, nlklm, nrfp
    use psizes_19,       only : izpblm, izpblt
    use rdmod,           only : nbs, nbl
    use em_scenarios_defs, only: ivtau
    use classicParams,   only : ctem_options => c_switch

    implicit none
    type(phys_arrays_type), intent(inout) :: pa   !< The phys_arrays type to be all allocated


#if !defined(_POINTER_ASSIGNMENT) && !defined(ECCCGEM)
#  undef PHYARRDCL
#  undef PAKARRDCL
#  undef PHYBUSINDDCL
#  define ALLOC_
#  undef ASSIGN_
#  undef DEALLOC_
#  undef PAKALLOC_
#  undef PACK_
#  undef POINT_
#  include "array_operations.inc"
#  include "phys_arrays.inc"
#endif ! DYNAMIC_ALLOCATION

  end subroutine phys_arrays_constructor

  subroutine phys_arrays_destructor( pa )
! Dimensions that are defined in other modules
    use agcm_types_mod,  only : phys_arrays_type, options => phys_options, &
                                diag_options => phys_diag
    use sdparm,          only : isaint
    use em_scenarios_defs, only: ivtau
    use classicParams,   only : ctem_options => c_switch

    implicit none
    type(phys_arrays_type), intent(inout) :: pa   !< The phys_arrays type to be all allocated


#if !defined(_POINTER_ASSIGNMENT) && !defined(ECCCGEM)
#  undef PHYARRDCL
#  undef PAKARRDCL
#  undef PHYBUSINDDCL
#  undef ALLOC_
#  undef ASSIGN_
#  define DEALLOC_
#  undef PAKALLOC_
#  undef PACK_
#  undef POINT_
#  include "array_operations.inc"
#  include "phys_arrays.inc"
#endif ! DYNAMIC_ALLOCATION

  end subroutine phys_arrays_destructor

