!> \file vrtdf_mod.F90
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
 module vrtdf_mod

 implicit none

 public :: vrtdf

 contains
 subroutine vrtdf(phys_arrays, xrow, qrow, throw, urow, vrow, tfrow, tsgb, utg, vtg, &
                  pressg, shj, shtj, sgj, sgbj, shtxkj, shxkj, dsgj, dshj, dzth,     &
                  utendcv, utendgw, vtendcv, vtendgw, zclf, wsub,                    &
                  zspd, qgrot, cdmrot, qfsrot, hfsrot, qgrow, cdm, qfsrol, hfsrol,   &
                  iowat, iosic, ipam, saverad, savebeg, dtadv, il1, il2, ilg)
!
  use phys_arrays_mod,  only: phys_arrays_type
  use agcm_types_mod,   only: phys_options
  use psizes_19,        only: ilev, ntrac, im
  use times_mod,        only: delt
  use phys_consts,      only: grav
  use phys_parm_defs,   only: switch_use_tke
  implicit none

  real,    intent(in) :: dtadv   !< Advective timestep for atmospheric model \f$[seconds]\f$
  real,    intent(in) :: saverad !<
  real,    intent(in) :: savebeg !<
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: ipam  !<
  integer, intent(in) :: iowat !< Open water surface tile index \f$[unitless]\f$
  integer, intent(in) :: iosic !< Sea-ice tile index \f$[unitless]\f$

  class(phys_arrays_type), intent(inout) :: phys_arrays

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
  real, intent(in),    dimension(ilg,ilev)   :: dshj !< Thickness of thermodynamic layers in eta  coordinates \f$[unitless]\f$
  real, intent(in),    dimension(ilg,ilev)   :: dsgj   !< Thickness of momentum layers in eta coordinates \f$[unitless]\f$
  real, intent(in),    dimension(ilg,ilev)   :: dzth !< Thickness of thermodynamic layers in height coordinates \f$[m]\f$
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
  real, intent(in),    dimension(ilg,im)     :: qfsrot !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg,im)     :: hfsrot !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg,im)     :: zclf   !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)        :: qgrow  !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)        :: cdm    !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)        :: qfsrol !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)        :: hfsrol !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)        :: zspd   !< Variable description\f$[units]\f$


  real    :: dtodt
  real    :: dqodt
  real    :: duodt
  real    :: dvodt
  real    :: dxodt
  real    :: rcdt
  integer :: il
  integer :: jk
  integer :: nn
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

  rcdt = 1.0 / dtadv
  !
  do jk = 1, ilev
    do il = il1, il2
       txrow(il,jk) = throw(il,jk)
       qxrow(il,jk) = qrow(il,jk)
    end do
  end do
  if (phys_options%uprhsc) then
     uxrow(il1:il2,1:ilev) = urow(il1:il2,1:ilev)
  end if
  if (phys_options%vprhsc) then
     vxrow(il1:il2,1:ilev) = vrow(il1:il2,1:ilev)
  end if
  !
  if (phys_options%xprhsc) then
     xxrow(il1:il2,1:ilev,1:ntrac) = xrow(il1:il2,1:ilev,1:ntrac)
  end if
  !

  if (switch_use_tke) then
  !
     call vrtdftke(throw, qrow, urow, vrow, xrow, utg, vtg, &
                   phys_arrays%ufsirol,phys_arrays%vfsirol,phys_arrays%ufsorol,phys_arrays%vfsorol, &
                   phys_arrays%ufsrol, phys_arrays%vfsrol, phys_arrays%ufsrow, phys_arrays%vfsrow, &
                   phys_arrays%ufsinstrol, phys_arrays%vfsinstrol, &
                   phys_arrays%pbltrow, uerox, ilmorox,&
                   cndrox, deprox, wsub, phys_arrays%rkmrol, phys_arrays%rkhrol, phys_arrays%rkqrol, &
                   phys_arrays%xlmrow, phys_arrays%tkemrow, phys_arrays%svarrow, phys_arrays%xlmrot, &

      !-------- outputs or updated inputs are above this line,
      !-------- inputs are below.

                   phys_arrays%gtrot, qgrot, cdmrot, qfsrot, hfsrot, &
                   phys_arrays%gtrow,      qgrow,     cdm,       qfsrol,  hfsrol, &
                   phys_arrays%farerot,    pressg,    zspd,    phys_arrays%flndrow, &
                   phys_arrays%cqfxrow,    phys_arrays%chfxrow, tsgb,      tfrow,   &
                   utendcv,    vtendcv,    utendgw,   vtendgw, &
                   sgj,        sgbj,       shtxkj,    shxkj,     shtj, &
                   shj,        dsgj,      dshj,      phys_arrays%cvsgrow, &
                   iowat,      iosic, &
                   dtadv,      delt,      ilg,       il1,     il2, &
                   im,         ilev,      ilev+1,    ntrac, &
                   phys_options%xtrals,  phys_options%canam_mach, saverad, savebeg)
!
  else
!
     call vrtdf22(throw, qrow, urow, vrow, xrow, utg, vtg, &
                  phys_arrays%ufsirol,phys_arrays%vfsirol,phys_arrays%ufsorol,phys_arrays%vfsorol, &
                  phys_arrays%ufsrol, phys_arrays%vfsrol, phys_arrays%ufsrow, phys_arrays%vfsrow, &
                  phys_arrays%ufsinstrol, phys_arrays%vfsinstrol, &
                  phys_arrays%almxrow, phys_arrays%almcrow, phys_arrays%pbltrow, uerox, ilmorox, &
                  cndrox, deprox, wsub, phys_arrays%rkmrol, phys_arrays%rkhrol, phys_arrays%rkqrol, &

     !-------- outputs or updated inputs are above this line,
     !-------- inputs are below.

                  phys_arrays%gtrot, qgrot, cdmrot, qfsrot, hfsrot, &
                  phys_arrays%gtrow,     qgrow,     cdm,    qfsrol,  hfsrol, &
                  phys_arrays%farerot,   pressg,    zspd,   phys_arrays%flndrow, &
                  phys_arrays%cqfxrow,   phys_arrays%chfxrow, tsgb,      tfrow,  &
                  utendcv,    vtendcv,   utendgw,   vtendgw,   &
                  sgj,        sgbj,      shtxkj,    shxkj,     shtj, &
                  shj,        dsgj,      dshj,      phys_arrays%cvsgrow, zclf, &
                  iowat,      iosic, &
                  dtadv,      ilg,       il1,       il2,     im, &
                  ilev,       ilev+1,    ntrac,   ipam, &
                  phys_options%xtrals, phys_options%canam_mach, saverad,   savebeg)
  end if
!
  do il=il1,il2
     phys_arrays%uerow  (il)=phys_arrays%uerow  (il)+uerox  (il) * saverad
     phys_arrays%ilmorow(il)=phys_arrays%ilmorow(il)+ilmorox(il) * saverad
  end do
!
  if (phys_options%canam_mach) then
     do il = il1,il2
        phys_arrays%uerol(il)   = uerox(il)
        phys_arrays%ilmorol(il) = ilmorox(il)
     end do
!
!     * sum up sampled condensation and deposition contributions from microphysics and vertical diffusion.
!
     do jk = 1, ilev
        do il = il1, il2
           phys_arrays%cndrol(il,jk) = phys_arrays%cndrol(il,jk) + cndrox(il,jk)
           phys_arrays%deprol(il,jk) = phys_arrays%deprol(il,jk) + deprox(il,jk)
        end do
     end do
  end if
!
  if (phys_options%xtrals) then
!     * accumulate condensation and deposition from mixing into diagnostic output arrays.
!
     do jk = 1, ilev
        do il = il1, il2
           phys_arrays%cndrow (il,jk) = phys_arrays%cndrow(il,jk) + cndrox(il,jk) * saverad
           phys_arrays%deprow (il,jk) = phys_arrays%deprow(il,jk) + deprox(il,jk) * saverad
           phys_arrays%vcndrow(il) = phys_arrays%vcndrow(il) + dzth(il,jk) * cndrox(il,jk) * saverad
           phys_arrays%vdeprow(il) = phys_arrays%vdeprow(il) + dzth(il,jk) * deprox(il,jk) * saverad
        end do
     end do
  end if

  do jk = 1, ilev
    do il = il1, il2
      phys_arrays%rkmrow(il,jk)  = phys_arrays%rkmrow(il,jk) + phys_arrays%rkmrol(il,jk)*saverad
      phys_arrays%rkhrow(il,jk)  = phys_arrays%rkhrow(il,jk) + phys_arrays%rkhrol(il,jk)*saverad
      phys_arrays%rkqrow(il,jk)  = phys_arrays%rkqrow(il,jk) + phys_arrays%rkqrol(il,jk)*saverad
      dtodt         = (throw(il,jk) - txrow(il,jk)) * rcdt
      dqodt         = (qrow(il,jk) - qxrow(il,jk)) * rcdt
      if (phys_options%tprhsc) then
             phys_arrays%ttpvrow(il,jk) = phys_arrays%ttpvrow(il,jk) + dtodt * saverad
      end if
      if (phys_options%qprhsc) then
             phys_arrays%qtpvrow(il,jk) = phys_arrays%qtpvrow(il,jk) + dqodt * saverad
      end if
      if (phys_options%uprhsc) then
             duodt         = (urow(il,jk) - uxrow(il,jk)) * rcdt
             phys_arrays%utpvrow(il,jk) = phys_arrays%utpvrow(il,jk) + duodt * saverad
      end if
      if (phys_options%vprhsc) then
             dvodt         = (vrow(il,jk) - vxrow(il,jk)) * rcdt
             phys_arrays%vtpvrow(il,jk) = phys_arrays%vtpvrow(il,jk) + dvodt * saverad
      end if
      phys_arrays%ttpvrol(il,jk) = dtodt
      phys_arrays%qtpvrol(il,jk) = dqodt
    end do
  end do ! loop 520
  !
  if (phys_options%xprhsc) then
     do nn = 1, ntrac
       do jk = 1, ilev
         do il = il1, il2
           dxodt = ( xrow(il,jk,nn) - xxrow(il,jk,nn))*rcdt
           phys_arrays%xtpvrow(il,jk,nn) = phys_arrays%xtpvrow(il,jk,nn) + dxodt*saverad
         end do
       end do
     end do ! loop 521
  end if
  !=======================================================================

  return
  end subroutine vrtdf

 end module vrtdf_mod
