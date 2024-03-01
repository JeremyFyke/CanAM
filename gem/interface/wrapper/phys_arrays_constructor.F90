!> Sets up the arrays in phys_arrays_gem.
 module phys_arrays_constructor_mod

  contains

  subroutine phys_arrays_constructor(pa, p, psiz, v, vsiz)
! Dimensions that are defined in other modules
    use phybus
    use agcm_types_mod,  only : phys_arrays_type
    use agcm_types_mod,  only : options => phys_options
    use agcm_types_mod,  only : diag_options => phys_diag
    use compar,          only : kextt, isdust, isdiag, isdnum
    use sdparm,          only : isaint, kints
    use msizes,          only : ntld, ilev, ilevp2, ilg, ntrac, im
    use psizes_19,       only : levoz, levox, levsa, ictemp1, ictemp2, icanp1
    use psizes_19,       only : ictem, ican, ignd, nslopes, levozc, levwf, levair, nlklm, nrfp
    use psizes_19,       only : izpblm, izpblt
    use rdmod,           only : nbs, nbl
    use chem_params_mod, only : levssad, nlvarc, nchdg, nlso4, nsfcem, nvdep, nwflx, nchl

    implicit none
    type(phys_arrays_type), intent(inout) :: pa

    integer, intent(in) :: psiz !<
    integer, intent(in) :: vsiz !<
    real, target, dimension(psiz), intent(in) :: p !< Physics permanent bus
    real, target, dimension(vsiz), intent(in) :: v !< Physics volatile bus

#  undef PHYPTRDCL
#  undef PHYARRDCL
#  undef PAKARRDCL
#  undef PHYBUSINDDCL
#  define BUSPOINT_
#  undef ALLOC_
#  undef ASSIGN_
#  undef DEALLOC_
#  undef PAKALLOC_
#  undef PACK_
#  undef POINT_
#  include "array_operations.inc"
#  include "phys_arrays.inc"

  end subroutine phys_arrays_constructor

 end module phys_arrays_constructor_mod
