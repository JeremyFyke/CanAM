!> \file strat_aerosol_optics.F90
!>\brief Compute the stratospheric aerosols optical properties
!!
!! @author
!
 module strat_aerosol_mod
  use psizes_19, only : nbs, nbl
  implicit none
! weights to related the stratospheric aerosol extinction at 550 nm
! to that at each band in the radiation.  this is used for the "decay"
! option controlled by the switch "switch_decay_strat_aerosol".

  real, parameter :: sw_sa_weight(nbs) = (/1.0704744, 0.6936452, 0.2615633, 0.0870727/)
  real, parameter :: lw_sa_weight(nbl) = (/0.0573556, 0.0552949, 0.0532003, 0.1229232,&
                                           0.0880285, 0.0417163, 0.0282683, 0.0169088,&
                                           0.00001/)
  !
  !...  single scattering albedo / asymmetry factor for vocano
  !     styratospheric aerosol, assuming the main component is h2so4 and
  !     the dry size 0.35 um (data from li et al 2002 jas)
  !
  real, parameter, dimension(nbs) :: vsssca = (/0.9999998,0.9999966,0.9976643,0.4911379/)
  real, parameter, dimension(nbs) :: vscga =  (/0.7328027,0.7189081,0.6573516,0.5193004/)

 contains

  subroutine strat_aerosol_optics(vstau, vsssa, vsg, vsabs, shtj, shj, dz, pressg, &
                           vtaurow, troprow, sw_ext_sa_row, sw_ssa_sa_row, sw_g_sa_row, &
                           lw_ext_sa_row, lw_ssa_sa_row, w055_ext_sa_row, w110_ext_sa_row, &
                           pressure_sa_row, vtaurol, &
                           sw_ext_sa_rol, lw_ext_sa_rol, w055_ext_sa_rol, w110_ext_sa_rol, &
                           w055_vtau_sa_rol, w110_vtau_sa_rol, &
                           w055_ext_gcm_sa_rol, w110_ext_gcm_sa_rol, &
                           ivtau, il1, il2, ilg, lay, lev, delt, lcsw, lclw, &
                           switch_decay_strat_aerosol)

    use phys_parm_defs, only : pp_vtau_background,         &
                               pp_ext_sa_background,       &
                               pp_e_folding_strat_aerosol
    use psizes_19, only : levsa
    implicit none

    real,    intent(in) :: delt  !< Timestep for atmospheric model \f$[seconds]\f$
    integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
    integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
    integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
    integer, intent(in) :: ivtau  !< Switch for type of stratospheric aerosol \f$[unitless]\f$
    integer, intent(in) :: lay  !< Number of vertical layers \f$[unitless]\f$
    integer, intent(in) :: lev  !< Number of vertical levels plus 1 \f$[unitless]\f$
    logical, intent(in) :: lcsw   !< Switch to do solar radiative transfer
                                  !! (.true.= use, .false. = don't use) \f$[unitless]\f$
    logical, intent(in) :: lclw   !< Switch to do thermal radiative transfer
                                  !! (.true.= use, .false. = don't use) \f$[unitless]\f$
    logical, intent(in) :: switch_decay_strat_aerosol

    real, dimension(ilg, lev),      intent(in)  :: shtj   !< Eta-level for top of thermodynamic layer,
                                                          !! plus eta-level for surface (base of lowest layer) \f$[1]\f$
    real, dimension(ilg, lay),      intent(in)  :: shj   !< Eta-level for mid-point of thermodynamic layer \f$[1]\f$
    real, dimension(ilg, lay),      intent(in)  :: dz   !< Layer thickness for thermodynamic layers \f$[m]\f$
    real, dimension(ilg),           intent(in)  :: pressg   !< Surface presure \f$[Pa]\f$

    real, dimension(ilg, lay, nbs), intent(out) :: vstau  !< Output solar stratospheric aerosol optical depth \f$[1]\f$
    real, dimension(ilg, lay, nbs), intent(out) :: vsssa  !< Output solar stratospheric aerosol single scattering albedo \f$[1]\f$
    real, dimension(ilg, lay, nbs), intent(out) :: vsg    !< Output solar stratospheric aerosol asymmetry factor \f$[1]\f$
    real, dimension(ilg, lay, nbl), intent(out) :: vsabs  !< Output thermal stratospheric aerosol absorptance \f$[m^2/gram]\f$

    real, dimension(ilg),             intent(inout) :: vtaurow !< Stratospheric aerosol optical depth at 0.55\f$\mu\f$m \f$[1]\f$
    real, dimension(ilg),             intent(inout) :: troprow !< Height of tropopause \f$[m]\f$
    real, dimension(ilg, levsa, nbs), intent(inout) :: sw_ext_sa_row ! output
    real, dimension(ilg, levsa, nbs), intent(inout) :: sw_ssa_sa_row
    real, dimension(ilg, levsa, nbs), intent(inout) :: sw_g_sa_row
    real, dimension(ilg, levsa, nbl), intent(inout) :: lw_ext_sa_row
    real, dimension(ilg, levsa, nbl), intent(inout) :: lw_ssa_sa_row
    real, dimension(ilg, levsa),      intent(inout) :: w055_ext_sa_row
    real, dimension(ilg, levsa),      intent(inout) :: w110_ext_sa_row
    real, dimension(ilg, levsa),      intent(inout) :: pressure_sa_row
    real, dimension(ilg),             intent(inout) :: vtaurol !< Stratospheric aerosol optical depth at 0.55\f$\mu\f$m \f$[1]\f$
    real, dimension(ilg, levsa, nbs), intent(inout) :: sw_ext_sa_rol ! input
    real, dimension(ilg, levsa, nbl), intent(inout) :: lw_ext_sa_rol
    real, dimension(ilg, levsa),      intent(inout) :: w055_ext_sa_rol
    real, dimension(ilg, levsa),      intent(inout) :: w110_ext_sa_rol
    real, dimension(ilg),             intent(inout) :: w055_vtau_sa_rol
    real, dimension(ilg),             intent(inout) :: w110_vtau_sa_rol
    real, dimension(ilg, lay),        intent(inout) :: w055_ext_gcm_sa_rol
    real, dimension(ilg, lay),        intent(inout) :: w110_ext_gcm_sa_rol

    real, dimension(ilg, lay, nbs) :: sw_ext_sa !< Input solar stratospheric aerosol extinction coefficient \f$[m^2/gram]\f$
    real, dimension(ilg, lay, nbs) :: sw_ssa_sa !< Input solar stratospheric aerosol single scattering albedo \f$[1]\f$
    real, dimension(ilg, lay, nbs) :: sw_g_sa !< Input solar stratospheric aerosol asymmetry factor \f$[1]\f$
    real, dimension(ilg, lay, nbl) :: lw_abs_sa !< Input thermal stratospheric aerosol absorptance \f$[m^2/gram]\f$

    real, dimension(ilg) :: troprow_loc !< Height of "tropopause" that has been adjusted based on inputs \f$[m]\f$

    integer :: ib
    integer :: il
    integer :: jk
!
    real :: sa_decay_rate ! exponential decay rate for stratospheric aerosols

    if (ivtau == 1) then
       if (switch_decay_strat_aerosol) then
          sa_decay_rate = exp(-delt / pp_e_folding_strat_aerosol)
          ! Exponential decay of initial optical depth to a user specified background
          do il = il1, il2
             if (vtaurow(il) > 0.0) then
               vtaurol(il) = pp_vtau_background
               vtaurow(il) = max(sa_decay_rate * vtaurow(il), vtaurol(il))
             end if
          end do ! il
       end if

    else if ((ivtau == 2) .OR. (ivtau == 3)) then

       if (switch_decay_strat_aerosol) then
          ! Exponential decay of initial extinction to a user specified background.
          ! This will be done uniformly for each level, grid-point and band for the
          ! extinction only.  The single-scattering albedo and asymmetry parameter
          ! will be kept constant.
          sa_decay_rate = exp(-delt / pp_e_folding_strat_aerosol)
          do ib = 1, nbs
             do jk = 1, levsa
                do il = il1, il2
                   if (sw_ext_sa_row(il,jk,ib) > 0.0) then
                     sw_ext_sa_rol(il,jk,ib) = pp_ext_sa_background * &
                     sw_sa_weight(ib)
                     sw_ext_sa_row(il,jk,ib) = &
                        max(sa_decay_rate * sw_ext_sa_row(il,jk,ib), &
                            sw_ext_sa_rol(il,jk,ib))
                   end if ! sw_ext_sa_row
                end do ! il
             end do ! jk
          end do ! ib

          do ib = 1, nbl
             do jk = 1, levsa
                do il = il1, il2
                   if (lw_ext_sa_row(il,jk,ib) > 0.0) then
                     lw_ext_sa_rol(il,jk,ib) = pp_ext_sa_background * lw_sa_weight(ib)
                     lw_ext_sa_row(il,jk,ib) = max(sa_decay_rate * &
                                            lw_ext_sa_row(il,jk,ib), &
                                            lw_ext_sa_rol(il,jk,ib))
                   end if ! lw_ext_sa_row
                end do ! il
             end do ! jk
          end do ! ib

            ! Scale the extinction at 11 microns using value for band 6
          ib = 6

          do jk = 1, levsa
             do il = il1, il2
               w055_ext_sa_rol(il,jk) = pp_ext_sa_background
               w110_ext_sa_rol(il,jk) = pp_ext_sa_background * lw_sa_weight(ib)
               w055_ext_sa_row(il,jk) = max(sa_decay_rate * w055_ext_sa_row(il,jk), &
                                            w055_ext_sa_rol(il,jk))

                w110_ext_sa_row(il,jk) = max(sa_decay_rate * w110_ext_sa_row(il,jk), &
                                             w110_ext_sa_rol(il,jk))
             end do ! il
          end do ! jk
       endif
    end if
!
    if (lclw .or. lcsw) then
!
       if ((ivtau == 2) .OR. (ivtau == 3)) then

!=======================================================================
!     * interpolate ethz stratospheric aerosols to model levels every
!     * radiation step.
!
         ! If ivtau=2 we are using CMIP6 data and we need the location of the
         ! tropopause passed into the routine.  If ivtau=3 then we are using
         ! CMIP7 data and the protocol is to use the entire vertical extent of
         ! the data as is.  To do this we will just set the troprow_loc to the
         ! lowest CanAM layer.

          if (ivtau == 2) then
             troprow_loc(il1:il2) = troprow(il1:il2)
          elseif (ivtau == 3) then
             troprow_loc(il1:il2) = pressg(il1:il2)-1.0E-3 ! Make it just above the surface
          end if

          call int_vert_strat_aerosol_eth(sw_ext_sa, & ! output
                                          sw_ssa_sa, &
                                          sw_g_sa, &
                                          lw_abs_sa, &
                                          w055_vtau_sa_rol, &
                                          w110_vtau_sa_rol, &
                                          w055_ext_gcm_sa_rol, &
                                          w110_ext_gcm_sa_rol, &
                                          sw_ext_sa_row, & ! input
                                          sw_ssa_sa_row, &
                                          sw_g_sa_row, &
                                          lw_ext_sa_row, &
                                          lw_ssa_sa_row, &
                                          w055_ext_sa_row, &
                                          w110_ext_sa_row, &
                                          pressure_sa_row, &
                                          shtj, &
                                          shj, &
                                          dz, &
                                          troprow_loc, &
                                          pressg, &
                                          ilg, &
                                          il1, &
                                          il2, &
                                          lev, &
                                          lay, &
                                          levsa, &
                                          nbs, &
                                          nbl)
       end if
       ! *
       ! * Evaluate the stratospheric aerosols optical properties.
       ! *
       call calc_strat_aerosol_optics(vstau, vsssa, vsg, vsabs, shtj, dz, pressg, &
                                      vtaurow, troprow_loc,                       &
                                      sw_ext_sa, sw_ssa_sa, sw_g_sa, lw_abs_sa,   &
                                      ivtau, il1, il2, ilg, lay, lev)
    end if

    return
  end subroutine strat_aerosol_optics

  !************************************************************************
  ! *
  ! * calculations of  optical properties relating to explosive volcanoes.
  ! *
  !*************************************************************************
  subroutine calc_strat_aerosol_optics(vstau, vsssa, vsg, vsabs, shtj, dz, pressg, &
                                       vtaurow, troprow,                           &
                                       sw_ext_sa, sw_ssa_sa, sw_g_sa, lw_abs_sa,   &
                                       ivtau, il1, il2, ilg, lay, lev)
    implicit none
    integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
    integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
    integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
    integer, intent(in) :: ivtau  !< Switch for type of stratospheric aerosol \f$[unitless]\f$
    integer, intent(in) :: lay  !< Number of vertical layers \f$[unitless]\f$
    integer, intent(in) :: lev  !< Number of vertical levels plus 1 \f$[unitless]\f$
    real, dimension(ilg, lev),      intent(in)  :: shtj   !< Eta-level for top of thermodynamic layer,
                                                          !! plus eta-level for surface (base of lowest layer) \f$[1]\f$
    real, dimension(ilg, lay),      intent(in)  :: dz     !< Layer thickness for thermodynamic layers \f$[m]\f$
    real, dimension(ilg),           intent(in)  :: pressg !< Surface presure \f$[Pa]\f$

    real, dimension(ilg, lay, nbs), intent(out) :: vstau !< Output solar stratospheric aerosol optical depth \f$[1]\f$
    real, dimension(ilg, lay, nbs), intent(out) :: vsssa !< Output solar stratospheric aerosol single scattering albedo \f$[1]\f$
    real, dimension(ilg, lay, nbs), intent(out) :: vsg   !< Output solar stratospheric aerosol asymmetry factor \f$[1]\f$
    real, dimension(ilg, lay, nbl), intent(out) :: vsabs !< Output thermal stratospheric aerosol absorptance \f$[m^2/gram]\f$

    real, dimension(ilg),           intent(in)  :: vtaurow   !< Stratospheric aerosol optical depth at 0.55\f$\mu\f$m \f$[1]\f$
    real, dimension(ilg),           intent(in)  :: troprow   !< Height of tropopause \f$[m]\f$
    real, dimension(ilg, lay, nbs), intent(in)  :: sw_ext_sa !< Input solar stratospheric aerosol extinction coefficient \f$[m^2/gram]\f$
    real, dimension(ilg, lay, nbs), intent(in)  :: sw_ssa_sa !< Input solar stratospheric aerosol single scattering albedo \f$[1]\f$
    real, dimension(ilg, lay, nbs), intent(in)  :: sw_g_sa   !< Input solar stratospheric aerosol asymmetry factor \f$[1]\f$
    real, dimension(ilg, lay, nbl), intent(in)  :: lw_abs_sa !< Input thermal stratospheric aerosol absorptance \f$[m^2/gram]\f$

    integer :: ib
    integer :: ii
    integer :: jk
    real    :: vtaulev
    real, dimension(ilg, lev) :: pfull
    real, dimension(ilg) :: sumsig
    real, dimension(ilg) :: tropcrit
    real, parameter :: m2km = 0.001
    !
    if (ivtau == 1) then
        ! sato-like dataset providing vertically integrated optical thickness
        ! at visible wavelength.  total optical thickness is spread across
        ! each layer and optical properties at other wavelengths are
        ! determined.

       sumsig(il1:il2) = 0.
       tropcrit(il1:il2) = 0.01 * troprow(il1:il2)
       pfull(il1:il2, 1) = 0.01 * pressg(il1:il2) * shtj(il1:il2, 1)
       do jk = 1, lay
          do ii = il1, il2
             pfull(ii, jk + 1) = 0.01 * pressg(ii) * shtj(ii, jk + 1)
             if (pfull(ii, jk) >= 10. .and. pfull(ii, jk + 1) <= tropcrit(ii)) then
                sumsig(ii) =  sumsig(ii) + pfull(ii, jk + 1) - pfull(ii, jk)
             end if
          end do ! ii
       end do ! jk

       do jk = 1, lay
          do ii = il1, il2
             if (pfull(ii, jk) >= 10. .and. pfull(ii, jk + 1) <= tropcrit(ii)) then
                vtaulev = vtaurow(ii) * (pfull(ii, jk + 1) - pfull(ii, jk)) / &
                          max(sumsig(ii), 0.01)
               !
                do ib = 1, nbs
                   vstau(ii, jk, ib) = vtaulev * sw_sa_weight(ib)
                   vsssa(ii, jk, ib) = vsssca(ib)
                   vsg(ii, jk, ib)   = vscga(ib)
                end do ! ib
             !
                do ib = 1, nbl
                   vsabs(ii, jk, ib) = vtaulev * lw_sa_weight(ib)
                end do ! ib
             else
                vstau(ii, jk, :) = 0.0
                vsssa(ii, jk, :) = 0.0
                vsg(ii, jk, :)   = 0.0
                vsabs(ii, jk, :) = 0.0
             end if ! pfull
          end do ! ii
       end do ! jk
!
!
    else if ((ivtau == 2) .OR. (ivtau == 3)) then
        ! ethz dataset that provides vertically and wavelength resolved data.
       do ib = 1, nbs
          do jk = 1, lay
             do ii = il1, il2
                vstau(ii, jk, ib) = sw_ext_sa(ii, jk, ib) * dz(ii, jk) * m2km
                vsssa(ii, jk, ib) = sw_ssa_sa(ii, jk, ib)
                vsg(ii, jk, ib)   = sw_g_sa(ii, jk, ib)
             end do ! ii
          end do ! jk
       end do ! ib

       do ib = 1, nbl
          do jk = 1, lay
             do ii = il1, il2
                vsabs(ii, jk, ib) = lw_abs_sa(ii, jk, ib) * dz(ii, jk) * m2km
             end do ! ii
          end do ! jk
       end do ! ib

    end if

    return
  end subroutine calc_strat_aerosol_optics

 end module strat_aerosol_mod
