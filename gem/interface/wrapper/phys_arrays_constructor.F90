!> Sets up the arrays in phys_arrays_gem.
 module phys_arrays_constructor_mod

  contains

  subroutine phys_arrays_constructor(pa, p, v)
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
    use em_scenarios_defs, only : ivtau

    implicit none
    type(phys_arrays_type), intent(inout) :: pa
    
    real, dimension(:), pointer, contiguous :: p !< Physics permanent bus
    real, dimension(:), pointer, contiguous :: v !< Physics volatile bus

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
   
    ! Special treatment for the Ratio of in-cloud over clear-sky tracer mixing ratios
    nullify(pa%sfrcrol)
    pa%sfrcrol(1:ilg, 1:ilev, 1:ntrac) => p(n_sfrcrol:)
    
    ! Special treatment for the stratospheric aerosol fields
    if (options%explvol .and. ivtau == 2) then
       nullify(pa%sw_ext_sa_rol)
       pa%sw_ext_sa_rol(1:ilg, 1:levsa, 1:nbs) => p(n_swe1_rol:)
       nullify(pa%sw_ssa_sa_rol)
       pa%sw_ssa_sa_rol(1:ilg, 1:levsa, 1:nbs) => p(n_sws1_rol:)
       nullify(pa%sw_g_sa_rol)
       pa%sw_g_sa_rol(1:ilg, 1:levsa, 1:nbs) => p(n_swg1_rol:)
!       
       nullify(pa%lw_ext_sa_rol)
       pa%lw_ext_sa_rol(1:ilg, 1:levsa, 1:nbl) => p(n_lwe1_rol:)
       nullify(pa%lw_ssa_sa_rol)
       pa%lw_ssa_sa_rol(1:ilg, 1:levsa, 1:nbl) => p(n_lws1_rol:)
       
       ! ROL fields
       nullify(pa%sw_ext_sa_row)
       pa%sw_ext_sa_row(1:ilg, 1:levsa, 1:nbs) => p(n_sle1_row:)
       nullify(pa%sw_ssa_sa_row)
       pa%sw_ssa_sa_row(1:ilg, 1:levsa, 1:nbs) => p(n_sls1_row:)
       nullify(pa%sw_g_sa_row)
       pa%sw_g_sa_row(1:ilg, 1:levsa, 1:nbs) => p(n_slg1_row:)
!       
       nullify(pa%lw_ext_sa_row)
       pa%lw_ext_sa_row(1:ilg, 1:levsa, 1:nbl) => p(n_lle1_row:)
       nullify(pa%lw_ssa_sa_row)
       pa%lw_ssa_sa_row(1:ilg, 1:levsa, 1:nbl) => p(n_lls1_row:)
     end if

     ! Temporary work-aeound for extraneous lake temperature levels (TLAK)
     nullify(pa%tlakrow)
     pa%tlakrow(1:ilg, 1:nlklm) => p(n_tlakrow1:)
     
     return
  end subroutine phys_arrays_constructor

 end module phys_arrays_constructor_mod
