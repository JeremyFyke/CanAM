!> \file vrtdf.F90
!> \brief CanAM interface to the vertical diffusion schemes.
!!
!! @author Routine author name(s)
!
 module vrtdf_mod

 implicit none

 public :: vrtdf

 contains
 subroutine vrtdf(pa, xrow, qrow, throw, urow, vrow, tfrow, tsgb, utg, vtg,      &
                  pressg, shj, shtj, sgj, sgbj, shtxkj, shxkj, dsgj, dshj, dpog, &
                  utendcv, utendgw, vtendcv, vtendgw, zclf, wsub,                &
                  zspd, qgrot, cdmrot, qgrow, cdm, qfsrol, hfsrol,               &
                  iowat, iosic, saverad, savebeg, dtadv, il1, il2, ilg)
!
  use agcm_types_mod,   only: phys_arrays_type
  use agcm_types_mod,   only: phys_options
  use agcm_types_mod,   only: phys_diag
  use psizes_19,        only: ilev, klev, ntrac, im
  use times_mod,        only: delt
  use phys_consts,      only: grav

  implicit none

  real,    intent(in) :: dtadv   !< Advective timestep for atmospheric model \f$[seconds]\f$
  real,    intent(in) :: saverad !<
  real,    intent(in) :: savebeg !<
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: iowat !< Open water surface tile index \f$[unitless]\f$
  integer, intent(in) :: iosic !< Sea-ice tile index \f$[unitless]\f$

  type(phys_arrays_type), intent(inout)      :: pa

  real, intent(inout), dimension(ilg,ilev,ntrac) :: xrow !< Tracer mixing ratio\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev)   :: qrow  !< Physics internal field for specific humidity \f$[kg kg^{-1}]\f$
  real, intent(inout), dimension(ilg,ilev)   :: urow !< u-wind (real).
  real, intent(inout), dimension(ilg,ilev)   :: vrow !< v-wind (real).
  real, intent(inout), dimension(ilg,ilev)   :: throw !< Physics internal field for temperature \f$[K]\f$
  real, intent(inout), dimension(ilg,ilev)   :: utg !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev)   :: vtg !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg,ilev+1) :: tfrow  !< Temperature at interface. \f$[K]\f$
  real, intent(in),    dimension(ilg)        :: pressg !< Surface pressure \f$[Pa]\f$
  real, intent(in),    dimension(ilg,ilev)   :: sgj   !< Eta-level for mid-point of the momentum layer \f$[unitless]\f$
  real, intent(in),    dimension(ilg,ilev)   :: sgbj   !< Eta-level for base of momentum layers \f$[unitless]\f$
  real, intent(in),    dimension(ilg,ilev+1) :: shtj   !< Eta-level for top of thermodynamic layer, plus eta-level for surface (base of lowest layer) \f$[unitless]\f$
  real, intent(in),    dimension(ilg,ilev)   :: shj    !< Eta-level for mid-point of thermodynamic layer \f$[unitless]\f$
  real, intent(in),    dimension(ilg,ilev)   :: dshj   !< Thickness of thermodynamic layers in eta  coordinates \f$[unitless]\f$
  real, intent(in),    dimension(ilg,ilev)   :: dsgj   !< Thickness of momentum layers in eta coordinates \f$[unitless]\f$
  real, intent(in),    dimension(ilg,ilev)   :: dpog   !< Mass of air in grid cell area \f$[kg/m2]\f$
  real, intent(in),    dimension(ilg,ilev)   :: shtxkj !< sigma**(rgas/cpres) at layers tops \f$[unitless]\f$
  real, intent(in),    dimension(ilg,ilev)   :: shxkj !< sigma**(rgas/cpres) at layers centres \f$[unitless]\f$

  real, intent(out),   dimension(ilg,ilev)   :: wsub !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg,ilev)   :: utendgw !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg,ilev)   :: vtendgw !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg,ilev)   :: utendcv !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg,ilev)   :: vtendcv !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg,ilev)   :: tsgb   !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg,im)     :: qgrot  !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg,im)     :: cdmrot !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg,im)     :: zclf   !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)        :: qgrow  !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)        :: cdm    !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)        :: qfsrol !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)        :: hfsrol !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)        :: zspd   !< wind speed at lowest model level sqrt(u**2+v**2) \f$[m s-1]\f$


  real    :: dtodt
  real    :: dqodt
  real    :: duodt
  real    :: dvodt
  real    :: dxodt
  real    :: rcdt
  integer :: il
  integer :: jk
  integer :: nn
  real, dimension(ilg)            :: raus !<
  real, dimension(ilg)            :: ucvts !<
  real, dimension(ilg)            :: vcvts !<
  real, dimension(ilg)            :: ugwts !<
  real, dimension(ilg)            :: vgwts !<
  real, dimension(ilg,im)         :: uvdts !<
  real, dimension(ilg,im)         :: vvdts !<
  real, dimension(ilg,ilev)       :: rkhrol !<
  real, dimension(ilg,ilev)       :: rkmrol !<
  real, dimension(ilg,ilev)       :: rkqrol !<
  real, dimension(ilg,ilev)       :: txrow !<
  real, dimension(ilg,ilev)       :: qxrow !<
  real, dimension(ilg,ilev)       :: uxrow !<
  real, dimension(ilg,ilev)       :: vxrow !<
  real, dimension(ilg,ilev,ntrac) :: xxrow !<

!
! * internal workspace for condensation and deposition contributions from vertical diffusion:
!   (needed for xtrals and canam_mach phy_options)
  real, dimension(ilg,ilev) :: cndrox !<
  real, dimension(ilg,ilev) :: deprox !<
!   Instataneous fields needed for canam_mach phy_options
  real, dimension(ilg) :: uerox !<
  real, dimension(ilg) :: ilmorox !<
  !
  !     * switch to control tiling (general).
  !
  integer, parameter :: itilvrt = 1
  !
  ! TKE switch (diagnostic=0, prognostic=1)
  !     * Note:!! ! In order to consider using ITKEP=1 (prognostic TKE):
  !     *          1. must add prognostic tracer with name itke which must be tiled.
  !
  integer, parameter :: itkep = 0 !<
  real, dimension(ilg,ilev,im) :: tkemrox !<

  rcdt = 1.0 / dtadv
  !
  do jk = 1, ilev
    do il = il1, il2
       txrow(il,jk) = throw(il,jk)
       qxrow(il,jk) = qrow(il,jk)
    end do
  end do
  if (phys_diag%uprhsc) then
     uxrow(il1:il2,1:ilev) = urow(il1:il2,1:ilev)
  end if
  if (phys_diag%vprhsc) then
     vxrow(il1:il2,1:ilev) = vrow(il1:il2,1:ilev)
  end if
  !
  if (phys_diag%xprhsc) then
     xxrow(il1:il2,1:ilev,1:ntrac) = xrow(il1:il2,1:ilev,1:ntrac)
  end if
  !
  !     * calculate vertically-integrated gravity-wave drag effects.
  !     * initialize other fields.
  !
  do il = il1, il2
    ugwts(il)  = 0.
    vgwts(il)  = 0.
    ucvts(il)  = 0.
    vcvts(il)  = 0.
    raus (il)  = pressg(il) / grav
  end do
  !
  do jk = 1, ilev
    do il = il1, il2
      ugwts(il) = ugwts(il) + dsgj(il,jk) * utendgw(il,jk) * raus(il)
      vgwts(il) = vgwts(il) + dsgj(il,jk) * vtendgw(il,jk) * raus(il)
      ucvts(il) = ucvts(il) + dsgj(il,jk) * utendcv(il,jk) * raus(il)
      vcvts(il) = vcvts(il) + dsgj(il,jk) * vtendcv(il,jk) * raus(il)
      utg(il,jk) = utendgw(il,jk) + utendcv(il,jk)
      vtg(il,jk) = vtendgw(il,jk) + vtendcv(il,jk)
    end do
  end do
  !
  !     * initialize diagnosed stresses to that from gwd and convection above.
  !
  do il = il1, il2
    pa%ufsrow(il) = pa%ufsrow(il) + (ugwts(il) + ucvts(il)) * saverad
    pa%vfsrow(il) = pa%vfsrow(il) + (vgwts(il) + vcvts(il)) * saverad
    pa%ufsrol(il) = pa%ufsrol(il) + ucvts(il) * savebeg
    pa%vfsrol(il) = pa%vfsrol(il) + vcvts(il) * savebeg
!    pa%ufsinstrol(il) = ucvts(il)
!    pa%vfsinstrol(il) = vcvts(il)
  end do
  !
  if (phys_options%use_tke) then
  !
     if (itkep == 0) then
        tkemrox(il1:il2, 1:ilev,1:im) = 0.
!     else
!        tkemrox(il1:il2, 1:ilev,1:im) = pa%tkemrot(il1:il2, 1:ilev, 1:im)
     end if
     
  !  * Abort if "ITILVRT" is zero (no longer supported).
  !
     if (itilvrt /= 1) call xit('VRTDF', -1)
  !
     call vrtdftke(throw, qrow, urow, vrow, xrow, utg, vtg,    &
                   pa%pbltrow, uerox, ilmorox, cndrox,         &
                   deprox, wsub, rkmrol, rkhrol, rkqrol,       &
                   pa%xlmrow, pa%svarrow, tkemrox, pa%xlmrot,  &
                   uvdts,   vvdts,  &

      !-------- outputs or updated inputs are above this line,
      !-------- inputs are below.

                   pa%gtrot, qgrot, cdmrot, pa%qfsrot, pa%hfsrot, &
                   pa%gtrow, qgrow, cdm, qfsrol, hfsrol,          &
                   pa%farerot, pressg, zspd, pa%flndrow, tsgb,    &
                   tfrow, sgj, sgbj, shtxkj, shxkj, shtj, shj,    &
                   dsgj, dshj, pa%cvsgrow,                        &
                   dtadv, delt, ilg, il1, il2, im, ilev, klev, ntrac, &
                   itkep, phys_diag%xtrals, phys_diag%canam_mach)
!
     if (itkep == 0) then
        pa%tkemrow(il1:il2, 1:ilev) = tkemrox(il1:il2, 1:ilev,1)
!     else
!        pa%tkemrot(il1:il2, 1:ilev, 1:im) = tkemrox(il1:il2, 1:ilev,1:im)
     end if
!
  else
!
     if (trim(phys_options%scheme_deep_conv) /= "ZM") then
        write(6, *) "The Zhang-McFarlane (ZM) convection scheme is required "
        write(6, *) " for the non-TKE vertical diffusion scheme "
        call xit('VRTDF', -2)
     end if

     call vrtdf22(throw, qrow, urow, vrow, xrow, utg, vtg,            &
                  pa%almxrow, pa%almcrow, pa%pbltrow, uerox, ilmorox, &
                  cndrox, deprox, wsub, rkmrol, rkhrol, rkqrol,       &
                  uvdts,   vvdts, &

     !-------- outputs or updated inputs are above this line,
     !-------- inputs are below.

                  pa%gtrot, qgrot, cdmrot, pa%qfsrot, pa%hfsrot,      &
                  pa%gtrow, qgrow, cdm, qfsrol, hfsrol,       &
                  pa%farerot, pressg, zspd, pa%flndrow,       &
                  pa%cqfxrow, pa%chfxrow, tsgb, tfrow,        &
                  sgj, sgbj, shtxkj, shxkj, shtj, shj,        &
                  dsgj, dshj, pa%cvsgrow, zclf,               &
                  dtadv, ilg, il1, il2, im, ilev, klev,       &
                  ntrac, phys_options%pla, itilvrt,           &
                  phys_diag%xtrals, phys_diag%canam_mach)
  end if
!
  do nn = 1, im
    do il = il1, il2
      if (pa%farerot(il, nn) > 0.) then
        pa%ufsrow(il) = pa%ufsrow(il) + pa%farerot(il, nn) * uvdts(il, nn) * saverad
        pa%ufsrol(il) = pa%ufsrol(il) + pa%farerot(il, nn) * uvdts(il, nn) * savebeg
!        pa%ufsinstrol(il) = pa%ufsinstrol(il) + pa%farerot(il, nn) * uvdts(il, nn)

        pa%vfsrow(il) = pa%vfsrow(il) + pa%farerot(il, nn) * vvdts(il, nn) * saverad
        pa%vfsrol(il) = pa%vfsrol(il) + pa%farerot(il, nn) * vvdts(il, nn) * savebeg
!        pa%vfsinstrol(il) = pa%vfsinstrol(il) + pa%farerot(il, nn) * vvdts(il, nn)
      end if
    end do
  end do
  if (itilvrt == 1) then
    do il = il1, il2
      if (pa%farerot(il, iowat) > 0.) then
       pa%ufsorol(il) = pa%ufsorol(il) + (ucvts(il) + uvdts(il, iowat)) * savebeg
       pa%vfsorol(il) = pa%vfsorol(il) + (vcvts(il) + vvdts(il, iowat)) * savebeg
      end if
      if (pa%farerot(il, iosic) > 0.) then
       pa%ufsirol(il) = pa%ufsirol(il) + (ucvts(il) + uvdts(il, iosic)) * savebeg
       pa%vfsirol(il) = pa%vfsirol(il) + (vcvts(il) + vvdts(il, iosic)) * savebeg
      end if
    end do
  end if
!
  do il=il1,il2
     pa%uerow  (il)=pa%uerow  (il)+uerox  (il) * saverad
     pa%ilmorow(il)=pa%ilmorow(il)+ilmorox(il) * saverad
  end do
!
  if (phys_diag%canam_mach) then
     do il = il1,il2
        pa%ilmorol(il) = ilmorox(il)
        pa%uerol(il)   = uerox(il)
     end do
  end if


  if (phys_diag%canam_mach) then
!
!     * sum up sampled condensation and deposition contributions from microphysics and vertical diffusion.
!
     do jk = 1, ilev
        do il = il1, il2
           pa%cndrol(il,jk) = pa%cndrol(il,jk) + cndrox(il,jk)
           pa%deprol(il,jk) = pa%deprol(il,jk) + deprox(il,jk)
        end do
     end do
  end if
!
  if (phys_diag%xtrals) then
!     * accumulate condensation and deposition from mixing into diagnostic output arrays.
!
     do jk = 1, ilev
        do il = il1, il2
           pa%cndrow (il,jk) = pa%cndrow(il,jk) + cndrox(il,jk) * saverad
           pa%deprow (il,jk) = pa%deprow(il,jk) + deprox(il,jk) * saverad
           pa%vcndrow(il) = pa%vcndrow(il) + dpog(il,jk) * cndrox(il,jk) * saverad
           pa%vdeprow(il) = pa%vdeprow(il) + dpog(il,jk) * deprox(il,jk) * saverad
        end do
     end do
  end if

  do jk = 1, ilev
    do il = il1, il2
      pa%rkmrow(il,jk)  = pa%rkmrow(il,jk) + rkmrol(il,jk)*saverad
      pa%rkhrow(il,jk)  = pa%rkhrow(il,jk) + rkhrol(il,jk)*saverad
      pa%rkqrow(il,jk)  = pa%rkqrow(il,jk) + rkqrol(il,jk)*saverad
      if (phys_diag%tprhsc) then
         dtodt         = (throw(il,jk) - txrow(il,jk)) * rcdt
         pa%ttpvrow(il,jk) = pa%ttpvrow(il,jk) + dtodt * saverad
         pa%ttpvrol(il,jk) = dtodt
      end if
      if (phys_diag%qprhsc) then
         dqodt         = (qrow(il,jk) - qxrow(il,jk)) * rcdt
         pa%qtpvrow(il,jk) = pa%qtpvrow(il,jk) + dqodt * saverad
         pa%qtpvrol(il,jk) = dqodt
      end if
      if (phys_diag%uprhsc) then
         duodt         = (urow(il,jk) - uxrow(il,jk)) * rcdt
         pa%utpvrow(il,jk) = pa%utpvrow(il,jk) + duodt * saverad
      end if
      if (phys_diag%vprhsc) then
         dvodt         = (vrow(il,jk) - vxrow(il,jk)) * rcdt
         pa%vtpvrow(il,jk) = pa%vtpvrow(il,jk) + dvodt * saverad
      end if
    end do
  end do ! loop 520
  !
  if (phys_diag%xprhsc) then
     do nn = 1, ntrac
       do jk = 1, ilev
         do il = il1, il2
           dxodt = ( xrow(il,jk,nn) - xxrow(il,jk,nn))*rcdt
           pa%xtpvrow(il,jk,nn) = pa%xtpvrow(il,jk,nn) + dxodt*saverad
         end do
       end do
     end do ! loop 521
  end if
  !=======================================================================

  return
  end subroutine vrtdf

 end module vrtdf_mod
