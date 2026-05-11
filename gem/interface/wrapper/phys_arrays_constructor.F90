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
    use msizes,          only : ntld, klev, ilevp2, ilg, ntrac, im
    use psizes_19,       only : levoz, levox, levsa, ictemp1, ictemp2, icanp1
    use psizes_19,       only : ictem, ican, ignd, nslopes, levozc, levwf, levair, nlklm, nrfp
    use psizes_19,       only : izpblm, izpblt
    use rdmod,           only : nbs, nbl
    use chem_params_mod, only : levssad, nlvarc, nchdg, nlso4, nsfcem, nvdep, nwflx, nchl
    use em_scenarios_defs, only : ivtau
    use classicParams,   only : ctem_options => c_switch

    implicit none
    type(phys_arrays_type), intent(inout) :: pa
    
    real, dimension(:), pointer, contiguous :: p !< Physics permanent bus
    real, dimension(:), pointer, contiguous :: v !< Physics volatile bus

    integer :: nn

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
   

    nullify(pa%sfrcrol)
    !do nn = 1, ntrac
    !   pa%sfrcrol(1:ilg, 1:klev, nn:nn) => p(sfrc_offset(nn):)
    !end do
    pa%sfrcrol(1:ilg, 1:klev, 1:ntrac) => p(n_sfrcrol:)

    if (options%use_tke) then
       nullify(pa%xlmrot)
       !do nn = 1, im
       !   pa%xlmrot(1:ilg, 1:klev, nn:nn) => p(xlm_offset(nn):)
       !end do
       pa%xlmrot(1:ilg, 1:klev, 1:im) => p(n_xlmrot:)
    end if

    ! Special treatment for the stratospheric aerosol fields
    if (options%explvol .and. ((ivtau == 2) .OR. (ivtau == 3))) then
       nullify(pa%sw_ext_sa_rol)
       pa%sw_ext_sa_rol(1:ilg, 1:levsa, 1:nbs) => p(n_sw_ext_sa_rol:)
       nullify(pa%sw_ssa_sa_rol)
       pa%sw_ssa_sa_rol(1:ilg, 1:levsa, 1:nbs) => p(n_sw_ssa_sa_rol:)
       nullify(pa%sw_g_sa_rol)
       pa%sw_g_sa_rol(1:ilg, 1:levsa, 1:nbs) => p(n_sw_g_sa_rol:)
!       
       nullify(pa%lw_ext_sa_rol)
       pa%lw_ext_sa_rol(1:ilg, 1:levsa, 1:nbl) => p(n_lw_ext_sa_rol:)
       nullify(pa%lw_ssa_sa_rol)
       pa%lw_ssa_sa_rol(1:ilg, 1:levsa, 1:nbl) => p(n_lw_ssa_sa_rol:)
       
       ! ROL fields
       nullify(pa%sw_ext_sa_row)
       pa%sw_ext_sa_row(1:ilg, 1:levsa, 1:nbs) => p(n_sw_ext_sa_row:)
       nullify(pa%sw_ssa_sa_row)
       pa%sw_ssa_sa_row(1:ilg, 1:levsa, 1:nbs) => p(n_sw_ssa_sa_row:)
       nullify(pa%sw_g_sa_row)
       pa%sw_g_sa_row(1:ilg, 1:levsa, 1:nbs) => p(n_sw_g_sa_row:)
!       
       nullify(pa%lw_ext_sa_row)
       pa%lw_ext_sa_row(1:ilg, 1:levsa, 1:nbl) => p(n_lw_ext_sa_row:)
       nullify(pa%lw_ssa_sa_row)
       pa%lw_ssa_sa_row(1:ilg, 1:levsa, 1:nbl) => p(n_lw_ssa_sa_row:)
    end if

    ! Special treatment for large CLASSIC arrays
    if (options%agcm_classic) then
       nullify(pa%litrmassrot)
       pa%litrmassrot(1:ilg, 1:ntld, 1:ictemp2, 1:ignd) => p(n_litrmassrot:)
       nullify(pa%soilcmasrot)
       pa%soilcmasrot(1:ilg, 1:ntld, 1:ictemp2, 1:ignd) => p(n_soilcmasrot:)
       nullify(pa%tracLitrMassrot)
       pa%tracLitrMassrot(1:ilg, 1:ntld, 1:ictemp2, 1:ignd)  => p(n_tracLitrMassrot:)
       nullify(pa%tracSoilCMassrot)
       pa%tracSoilCMassrot(1:ilg, 1:ntld, 1:ictemp2, 1:ignd) => p(n_tracSoilCMassrot:)
    end if
     
    ! Temporary work-around for extraneous lake temperature levels (TLAK)
    if (.not. options%reduced_lake_levels) then
       nullify(pa%tlakrow)
       pa%tlakrow(1:ilg, 1:nlklm) => p(n_tlakrow:)
    end if
     
    if (options%pla .and. options%pam) then
       nullify(pa%oednrow)
       pa%oednrow(1:ilg, 1:klev, 1:kextt) => p(n_oednrow:)
       nullify(pa%oercrow)
       pa%oercrow(1:ilg, 1:klev, 1:kextt) => p(n_oercrow:)
       nullify(pa%devbrow)
       pa%devbrow(1:ilg, 1:klev, 1:kextt) => p(n_devbrow:)
       nullify(pa%dembrow)
       pa%dembrow(1:ilg, 1:klev, 1:kextt) => p(n_dembrow:)
       nullify(pa%decbrow)
       pa%decbrow(1:ilg, 1:klev, 1:kextt) => p(n_decbrow:)
       nullify(pa%revbrow)
       pa%revbrow(1:ilg, 1:klev, 1:kextt) => p(n_revbrow:)
       nullify(pa%rembrow)
       pa%rembrow(1:ilg, 1:klev, 1:kextt) => p(n_rembrow:)
       nullify(pa%recbrow)
       pa%recbrow(1:ilg, 1:klev, 1:kextt) => p(n_recbrow:)
    end if

    return
  end subroutine phys_arrays_constructor

 end module phys_arrays_constructor_mod
