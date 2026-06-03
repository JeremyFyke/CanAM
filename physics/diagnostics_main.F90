!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
module diagnostics_main_mod

 implicit none

 public :: diagnostics_main
 contains

  subroutine diagnostics_main(pa, xrow, qrow, throw, urow, vrow, tfrow, &
                              xtg, ttg, qtg, utg, vtg, pressg, dpog, dz, &
                              shj, shtj, sgj, sgbj, shtxkj, shxkj, &
                              cdmrot, z0_momentum_rot, z0_heat_rot, qgrot, &
                              il1, il2, lstag, save1hr, save3hr, savehf, saverad, savemon)
   use agcm_types_mod,  only: phys_arrays_type  !> derived type of physics variables
   use agcm_types_mod,  only: phys_diag         !> derived type for physical diagnostics
   use psizes_19,       only: ilev, ilg, im, ntrac
   use intervals,       only: ishf
   use phys_consts,     only: grav
   use pbl_diag_mod,    only: pbl_diag
   use tropopause_mod,  only: wmo_tropopause
   use interpolation,   only: lerp
   use surface_index,   only: surface_index_diag
   use grid_calc,       only: height_pressure_from_sigma, &
                              vertical_integral_hydrostatic_mass_weighted
   use diag_ver_int_transport, only : vert_int_transports_diag

   implicit none

   type(phys_arrays_type), intent(inout) :: pa

   integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
   integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
   logical, intent(in) :: lstag
   real,    intent(in) :: saverad !< Reciprocal of timestep interval to save radiative transfer output \f$[unitless]\f$
   real,    intent(in) :: savemon !< Reciprocal of timestep interval to save monthly output \f$[unitless]\f$
   real,    intent(in) :: save1hr !< Reciprocal of timestep interval to save 1-hour output \f$[unitless]\f$
   real,    intent(in) :: save3hr !< Reciprocal of timestep interval to save 3-hour output \f$[unitless]\f$
   real,    intent(in) :: savehf !< Reciprocal of timestep interval to save high-frequency (??) output \f$[unitless]\f$
   real, intent(in), dimension(ilg,ilev,ntrac) :: xrow !< Tracer mixing ratio \f$[units]\f$
   real, intent(in), dimension(ilg,ilev)   :: qrow  !< Physics internal field for specific humidity \f$[kg kg^{-1}]\f$
   real, intent(in), dimension(ilg,ilev)   :: urow !< u-wind (real).
   real, intent(in), dimension(ilg,ilev)   :: vrow !< v-wind (real).
   real, intent(in), dimension(ilg,ilev)   :: throw !< Physics internal field for temperature \f$[K]\f$
   real, intent(in), dimension(ilg,ilev,ntrac) :: xtg !< Tracer mixing ratio tendencies \f$[units]\f$
   real, intent(in), dimension(ilg,ilev)   :: ttg !< Air temperature tendencies \f$[K]\f$
   real, intent(in), dimension(ilg, ilev)  :: qtg !< Humidty tendencies \f$[kg/kg]\f$
   real, intent(in), dimension(ilg,ilev)   :: utg !< Zonal wind tendencies \f$[m/s]\f$
   real, intent(in), dimension(ilg,ilev)   :: vtg !< Meridional wind tendencies \f$[m/s]\f$
   real, intent(in), dimension(ilg,ilev+1) :: tfrow  !< Temperature at interface. \f$[K]\f$
   real, intent(in), dimension(ilg)        :: pressg !< Surface pressure \f$[Pa]\f$
   real, intent(in), dimension(ilg,ilev)   :: sgj   !< Eta-level for mid-point of the momentum layer \f$[unitless]\f$
   real, intent(in), dimension(ilg,ilev)   :: sgbj   !< Eta-level for base of momentum layers \f$[unitless]\f$
   real, intent(in), dimension(ilg,ilev+1) :: shtj   !< Eta-level for top of thermodynamic layer, plus eta-level for surface (base of lowest layer) \f$[unitless]\f$
   real, intent(in), dimension(ilg,ilev)   :: shj    !< Eta-level for mid-point of thermodynamic layer \f$[unitless]\f$
   real, intent(in), dimension(ilg,ilev)   :: dpog   !< Mass of air in grid cell area \f$[kg/m2]\f$
   real, intent(in), dimension(ilg,ilev)   :: dz     !< Atmospheric layer thickness \f$[m]\f$
   real, intent(in), dimension(ilg,ilev)   :: shtxkj !< sigma**(rgas/cpres) at layers tops \f$[unitless]\f$
   real, intent(in), dimension(ilg,ilev)   :: shxkj !< sigma**(rgas/cpres) at layers centres \f$[unitless]\f$
   real, intent(in), dimension(ilg,im)     :: cdmrot !< drag coefficient for momentum over each tile \f$[unitless]\f$
   real, intent(in), dimension(ilg,im)     :: z0_momentum_rot !< surface roughness for momentum \f$[m]\f$
   real, intent(in), dimension(ilg,im)     :: z0_heat_rot !< surface roughness for heat \f$[m]\f$
   real, intent(in), dimension(ilg,im)     :: qgrot !< specific humidity of atmosphere directly above surface for each tile \f$[kg kg-1]\f$

   ! * internal arrays
   real, dimension(ilg)      :: pwatrol !<
   real, dimension(ilg)      :: pblhrol !<
   real, dimension(ilg,ilev) :: p_therm_mid              !< Pressure on thermodynamic mid-levels \f$[Pa]\f$
   real, dimension(ilg,ilev) :: z_therm_mid              !< Physical height of thermodynamic mid-levels \f$[m]\f$
   real, dimension(ilg,ilev) :: p_therm_interface        !< Pressure on thermodynamic interface-levels \f$[Pa]\f$
   real, dimension(ilg,ilev) :: z_therm_interface        !< Physical height of thermodynamic interface-levels \f$[m]\f$

   integer :: i
   integer :: il
   integer :: jk
   integer :: l
   integer :: n
   integer :: trop_lower
   real :: trop_index
   !
   !     * calculate the diagnostic vertically-integrated tracers.
   !
   do n=1,ntrac
      do il=il1,il2
         pa%xtviros(il,n) = 0.
         do jk=1,ilev
            pa%xtviros(il,n) = pa%xtviros(il,n) + dpog(il,jk) * xrow(il,jk,n)
            pa%xtvirow(il,n) = pa%xtvirow(il,n) + dpog(il,jk) * xrow(il,jk,n) * saverad
            pa%xtvirom(il,n) = pa%xtvirom(il,n) + dpog(il,jk) * xrow(il,jk,n) * savemon
         end do
      end do ! loop 600
   end do ! loop 620
   !========================================================================
   !     * calculation of precipitable water.
   !
   !pwatrol(il1:il2) = vertical_integral_hydrostatic_mass_weighted (qrow(il1:il2,:), &
   !                                                                dpog(il1:il2,:), &
   !                                                                ilev,ilg,il1,il2)
   pwatrol(il1:il2) = 0.0
   !
   do l=1,ilev
      do il=il1,il2
         pwatrol(il) = pwatrol(il) + dpog(il,l)*qrow(il,l)
      end do
   end do
   !=======================================================================
   ! * Accumulate diagnostic output fields.

   do il=il1,il2
      pa%pwatrow(il)   = pa%pwatrow(il) + pwatrol(il) * saverad
      pa%pwatrom(il)   = pa%pwatrom(il) + pwatrol(il) * savemon
      pa%psarow (il)   = pa%psarow (il) + 0.01 * pressg (il) * saverad
      pa%pwatirol(il)  = pwatrol(il)
   end do

   if (phys_diag%extra_diag_3h) then
      do il=il1,il2
         pa%pwat3hrow(il) = pa%pwat3hrow(il) + pwatrol(il) * save3hr
      end do
   end if

   if (phys_diag%extra_diag_6h) then
     do il=il1,il2
        pa%pwat6irol(il) = pwatrol(il)
     end do
   end if

   !=======================================================================
   !
   ! * Calculate diagnostic human indices
   !
   if (phys_diag%switch_human_surface_index_cmip .or. phys_diag%switch_human_surface_index_eccc) then
      call surface_index_diag(pa, pressg, ilg, il1, il2, saverad)
   end if

   !
   !     * calculate PBL height.
   !     * for now, pbl height is not accumulated. should it be in the
   !     * future, the instantaneous calculation (pblhrol) is avaialable.
   !     * Carsten: This is not done corretly. Should be evaluated as a column
   !                integral before applying temperature tendencies
   !
   pblhrol(il1:il2) = 0.0
   !
   do l=ilev,1,-1
      do il=il1,il2
         if (l >= nint(pa%pbltrow(il))) then
            pblhrol(il) = pblhrol(il) + dz(il,l)
         end if
      end do
   end do ! loop 975
   !
   ! Accumulate boundary layer height and keep the maximum/minimum daily boundary layer height
   !
   do il=il1,il2
      pa%pblhrow(il) = pa%pblhrow(il) + pblhrol(il) * saverad
      pa%pblhmaxrow(il) = max(pa%pblhmaxrow(il), pblhrol(il))
      pa%pblhminrow(il) = min(pa%pblhminrow(il), pblhrol(il))
   end do

   if (phys_diag%extra_diag_1h) then
      pa%pblh1hrow(il1:il2) = pa%pblh1hrow(il1:il2) + pblhrol(il1:il2) * save1hr
   end if

   if (phys_diag%extra_diag_3h) then
      pa%pblh3irol(il1:il2) = pblhrol(il1:il2)
   end if
   ! =========================================================================
   !      * Determine vertical integrated transports
   !
   if (phys_diag%switch_vert_int_transports) then

       call height_pressure_from_sigma(z_therm_mid, p_therm_mid, &
                                       z_therm_interface, p_therm_interface, &
                                       throw, tfrow, pressg, pa%gtrow, &
                                       shj, shtj, ilg, il1, il2, ilev)


       call vert_int_transports_diag(pa, phys_diag, z_therm_mid, throw, urow, vrow, qrow, dpog, &
                                     ilg, il1, il2, ilev, saverad)
   end if
   !=============================================================================
   ! Determine information about the tropopause

   if (phys_diag%wmo_tropopause) then
      do il=il1, il2

       ! start looking for trop above this level to avoid boundary layer inversions
         do l=ilev,1,-1
            if (shj(il, l) * pressg(il) < 50000.0) exit
         end do

         trop_index = wmo_tropopause(throw(il, :), pa%zgrol(il, :), l)

         if (trop_index > 0) then

            trop_lower = int(trop_index)  ! index at altitude above tropopause

            ! linearly interpolate the geopotential height
            pa%wmotrophgtrol(il) = lerp(pa%zgrol(il, trop_lower), pa%zgrol(il, trop_lower + 1), trop_index - trop_lower) / grav
            pa%wmotrophgtrow(il) = pa%wmotrophgtrow(il) + pa%wmotrophgtrol(il) * saverad

            ! linearly interpolate the pressure
            pa%wmotroppresrow(il) = lerp(shj(il, trop_lower) * pressg(il), shj(il, trop_lower + 1) * pressg(il), trop_index - trop_lower)
            pa%wmotroppresrow(il) = pa%wmotroppresrow(il) + pa%wmotroppresrol(il) * saverad

            ! linearly interpolate the temperature
            pa%wmotroptemprol(il) = lerp(throw(il, trop_lower), throw(il, trop_lower + 1), trop_index - trop_lower)
            pa%wmotroptemprow(il) = pa%wmotroptemprow(il) + pa%wmotroptemprol(il) * saverad

         else

           ! if tropopause wasn't found, just use the current average to avoid saverad normalization issues.
           ! This isn't strictly correct, but happend rarely and avoids masks or an additional count array that would need to be carried along

           pa%wmotrophgtrow(il) = pa%wmotrophgtrow(il) + pa%wmotrophgtrol(il) * saverad
           pa%wmotroppresrow(il) = pa%wmotroppresrow(il) + pa%wmotroppresrol(il) * saverad
           pa%wmotroptemprow(il) = pa%wmotroptemprow(il) + pa%wmotroptemprol(il) * saverad

         end if ! trop_index
       end do ! il
   end if

   !=============================================================================
   !=================== EXTRA BOUNDARY LAYER DIAGNOSTICS ========================
   !=============================================================================
   if (phys_diag%switch_pbl_diag) then
      call pbl_diag(pa, qrow, throw, urow, vrow, tfrow, &
                    pressg, shj, shtj, sgj, sgbj, shtxkj, shxkj, &
                    ilev, il1, il2, ilg, im, save3hr, savehf, ishf, &
                    lstag, cdmrot, z0_momentum_rot, z0_heat_rot, qgrot)
   end if
   !=============================================================================
   !
   !     * accumulate temperature tendency.
   !
   if (phys_diag%tprhs) then
      do l = 1, ilev
         do il = il1, il2
            pa%ttprow(il,l) = pa%ttprow(il,l) + ttg(il,l)*saverad
         end do
      end do ! loop 992
   end if
 !
 !     * accumulate specific humidity tendency.
 !
   if (phys_diag%qprhs) then
      do l = 1, ilev
         do il = il1, il2
            pa%qtprow(il,l) = pa%qtprow(il,l) + qtg(il,l)*saverad
         end do
      end do ! loop 993
   end if
 !
 !     * accumulate u-wind tendency.
 !
   if (phys_diag%uprhs) then
      do l = 1, ilev
         do il = il1, il2
            pa%utprow(il,l) = pa%utprow(il,l) + utg(il,l)*saverad
         end do
      end do ! loop 994
   end if
 !
 !     * accumulate v-wind tendency.
 !
   if (phys_diag%vprhs) then
      do l = 1, ilev
         do il = il1, il2
            pa%vtprow(il,l) = pa%vtprow(il,l) + vtg(il,l)*saverad
         end do
      end do ! loop 995
   end if
 !
 !     * accumulate tracer tendency.
 !
   if (phys_diag%xprhs) then
      do n = 1, ntrac
         do l = 1, ilev
            do il = il1, il2
               pa%xtprow(il,l,n) = pa%xtprow(il,l,n) + xtg(il,l,n)*saverad
            end do
         end do
      end do
   end if
   ! instantaneous samples for diagnostics
   do l=1,ilev
     do il=il1,il2
       pa%ttprol(il,l) = ttg(il,l)
       pa%qtprol(il,l) = qtg(il,l)
     end do ! il
   end do  ! l

   return
 end subroutine diagnostics_main

end module diagnostics_main_mod
