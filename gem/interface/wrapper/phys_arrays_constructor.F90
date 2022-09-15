!> Sets up the arrays in phys_arrays_gem.
 module phys_arrays_constructor_mod

  contains

  subroutine phys_arrays_constructor(pa, fbus, fsiz, vbus, vsiz, &
                                     igdrrot_fp, isndrot_fp, iseedrow_fp)
! Dimensions that are defined in other modules
    use phybus
    use agcm_types_mod,  only : phys_arrays_type
    use agcm_types_mod,  only : options => phys_options
    use compar,          only : nrmfld, kextt, isdust, isdiag, isdnum
    use msizes,          only : ntld, ilev, ilg, ntrac, im
    use psizes_19,       only : levoz, levox, levsa
    use psizes_19,       only : ictem, ican, ignd, levozc, levwf, levair, nlklm, nrfp
    use rdmod,           only : nbs, nbl
    use chem_params_mod, only : levssad, nlvarc, nchdg, nlso4, nsfcem, nvdep, nwflx
    use phys_parm_defs,  only : switch_gas_chem

    implicit none
    type(phys_arrays_type), intent(inout) :: pa

    integer, intent(in) :: fsiz !<
    integer, intent(in) :: vsiz !<
    real, target, dimension(fsiz), intent(in) :: fbus !< Physics permanent bus
    real, target, dimension(vsiz), intent(in) :: vbus !< Physics volatile bus
    real, dimension(ilg, ntld, ignd), intent(in) :: isndrot_fp
    real, dimension(ilg, ntld),       intent(in) :: igdrrot_fp
    real, dimension(ilg, 4),          intent(in) :: iseedrow_fp

#  undef PHYPTRDCL
#  include "phys_arrays_gem.inc"

  end subroutine phys_arrays_constructor

 end module phys_arrays_constructor_mod
