!> \file insemip_mod.F90
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
 module insemip_mod

 implicit none

 public :: insemip3

 contains
 subroutine insemip3(phys_arrays, xrow, throw, qrow, hrow, pressg, zf, dp, depbrol,  &
                     dshj, shj, shtj1, gtrowl, gtrowbs, ustarbs, snorowl, fcanrow,   &
                     docem1, docem2, docem3, docem4, dbcem1, dbcem2,                 &
                     dbcem3, dbcem4, dsuem1, dsuem2, dsuem3, dsuem4, ogpp,           &
                     prerow, bsfrac, smfrac, fwatrow, fnrol, zspdso, zspdsbs, zsnm,  &
                     iosic, iowat, irlic, iulak,                                     &
                     sicn_crt, saverad, isbeg, kount, dtadv, il1, il2, ilg)
!
!     * jul 30, 2018 - m.lazare.     remove non-transient cpp if blocks.
!     * aug 10, 2017 - m.lazare.     no maskrow passed in call to xtemiss10.
!     * aug 07, 2017 - m.lazare.     initial git version.
!     * feb 12, 2015 - k.vonsalzen/  new version for gcm18:
!     *                m.lazare.     - modified call to new subroutine
!     *                                xtemiss10.
!     * jun 03, 2013 - k.vonsalzen/  previous version insemip2 for gcm17:
!     *                m.lazare.     - clean-up and merging with pla code.
!     *                              - revised calls to new xtemiss9,
!     *                                xtevolc4,xteob4,xteant4,xteaero4,
!     *                                xtewf5,xteob4,xtesoa3.
!     *                              - add diagnostic calculation of "ALTI".
!     *                              - removed "HISTEMI" fields.
!     * apr 28, 2012 - k.vonsalzen/  previous version insemip for gcm16.
!     *                y.peng/       - revised calls to new xtemiss8,
!     *                m.lazare.       xtevolc3,xteob3,xteant3,xteaero3,
!     *                                xttemi2,xtewf4.
!     * apr 27, 2010 - k.vonsalzen.  previous version insemi for gcm15i.
!     * apply tracer emissions.
  use phys_arrays_mod,  only: phys_arrays_type
  use agcm_types_mod,   only: phys_options
  use psizes_19,        only: ilev, levair, levwf, ntrac, ican
  use phys_consts,      only: grav
  use tracers_info_mod, only: modl_tracers, ico2, iso2, ibco, ibcy,  ioco, iocy, co2_xsfxcorr
  use sdemi,            only: sue1, sue2, sue3, sue4
  implicit none

  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: isbeg  !< Timestep interval for coupling to ocean/sea-ice and to save fields related to that coupling \f$[unitless]\f$
  integer, intent(in) :: iosic
  integer, intent(in) :: iowat
  integer, intent(in) :: irlic
  integer, intent(in) :: iulak
  integer, intent(in) :: kount  !< Current model timestep \f$[unitless]\f$
  real, intent(in) :: saverad  !< Reciprocal of timestep interval to save radiative transfer output \f$[unitless]\f$
  real, intent(in) :: dtadv
  real, intent(in) :: sicn_crt

  class(phys_arrays_type), intent(inout)         :: phys_arrays

  real, intent(inout), dimension(ilg,ilev,ntrac) :: xrow !< Tracer mixing ratio\f$[units]\f$
  real, intent(in)   , dimension(ilg,ilev)   :: zf !<
  real, intent(in)   , dimension(ilg,ilev)   :: throw !< Physics internal field for temperature \f$[K]\f$
  real, intent(in)   , dimension(ilg,ilev)   :: qrow  !< Physics internal field for specific humidity \f$[kg kg^{-1}]\f$
  real, intent(in)   , dimension(ilg)        :: pressg !< Surface pressure \f$[Pa]\f$
  real, intent(in)   , dimension(ilg,ilev)   :: dp     !< Pressure thickness of thermodynamic layers \f$[Pa]\f$
  real, intent(in)   , dimension(ilg,ilev)   :: dshj   !< Thickness of thermodynamic layers in eta coordinates \f$[unitless]\f$
  real, intent(in)   , dimension(ilg,ilev)   :: shj    !< Eta-level for mid-point of thermodynamic layer \f$[unitless]\f$
  real, intent(in)   , dimension(ilg,ilev)   :: hrow !<
  real, intent(in)   , dimension(ilg,ican+1) :: fcanrow !<
  real, intent(in)   , dimension(ilg)        :: bsfrac !<
  real, intent(in)   , dimension(ilg)        :: gtrowl !<
  real, intent(in)   , dimension(ilg)        :: snorowl !<
  real, intent(in)   , dimension(ilg)        :: gtrowbs !<
  real, intent(in)   , dimension(ilg)        :: ustarbs !<
  real, intent(in)   , dimension(ilg)        :: fnrol !<
  real, intent(in)   , dimension(ilg)        :: fwatrow !<
  real, intent(in)   , dimension(ilg)        :: prerow !<
  real, intent(in)   , dimension(ilg)        :: zspdso !<
  real, intent(in)   , dimension(ilg)        :: zspdsbs !<
  real, intent(in)   , dimension(ilg)        :: zsnm !<
  real, intent(in)   , dimension(ilg)        :: smfrac !<
  real, intent(in)   , dimension(ilg)        :: shtj1   !< Eta-level for top of thermodynamic layer, plus eta-level for surface (base of lowest layer) \f$[unitless]\f$

  real, intent(inout), dimension(ilg)      :: depbrol !<
  real, intent(out)  , dimension(ilg,ilev) :: ogpp !<
  real, intent(out)  , dimension(ilg,ilev) :: docem1 !< Organic aerosol emission rate for open vegetation and biofuel burning \f$[kg/kg/sec]\f$
  real, intent(out)  , dimension(ilg,ilev) :: docem2 !< Organic aerosol emission rate for fossil fuel burning \f$[kg/kg/sec]\f$
  real, intent(out)  , dimension(ilg,ilev) :: docem3 !< Organic aerosol emission rate for aircraft \f$[kg/kg/sec]\f$
  real, intent(out)  , dimension(ilg,ilev) :: docem4 !< Organic aerosol emission rate for shipping \f$[kg/kg/sec]\f$
  real, intent(out)  , dimension(ilg,ilev) :: dbcem1 !< Black carbon emission rate for open vegetation and biofuel burning \f$[kg/kg/sec]\f$
  real, intent(out)  , dimension(ilg,ilev) :: dbcem2 !< Black carbon emission rate for fossil fuel burning \f$[kg/kg/sec]\f$
  real, intent(out)  , dimension(ilg,ilev) :: dbcem3 !< Black carbon emission rate for aircraft \f$[kg/kg/sec]\f$
  real, intent(out)  , dimension(ilg,ilev) :: dbcem4 !< Black carbon emission rate for shipping \f$[kg/kg/sec]\f$
  real, intent(out)  , dimension(ilg,ilev) :: dsuem1 !< Ammonium sulphate emission rate for open vegetation and biofuel burning \f$[kg/kg/sec]\f$
  real, intent(out)  , dimension(ilg,ilev) :: dsuem2 !<
  real, intent(out)  , dimension(ilg,ilev) :: dsuem3 !< Ammonium git sulphate emission rate for aircraft \f$[kg/kg/sec]\f$
  real, intent(out)  , dimension(ilg,ilev) :: dsuem4 !< Ammonium sulphate emission rate for shipping \f$[kg/kg/sec]\f$

  ! Extra chemistry diagnostic ('xtrachem') local arrays
  real, dimension(ilg) :: edslrox !< Variable description\f$[units]\f$
  real, dimension(ilg) :: edsorox !< Variable description\f$[units]\f$
  real, dimension(ilg) :: esvcrox !< Variable description\f$[units]\f$
  real, dimension(ilg) :: esverox !< Variable description\f$[units]\f$
  real, dimension(ilg) :: dd4rox !< Variable description\f$[units]\f$
  real, dimension(ilg) :: dd6rox !< Variable description\f$[units]\f$
  real, dimension(ilg) :: ddbrox !< Variable description\f$[units]\f$
  real, dimension(ilg) :: dddrox !< Variable description\f$[units]\f$
  real, dimension(ilg) :: ddorox !< Variable description\f$[units]\f$
  real, dimension(ilg) :: ddsrox !< Variable description\f$[units]\f$

  ! Extra dust aerosol diagnostic ('xtradust') local arrays
  real, dimension(ilg) :: esdrox !< Instantaneous Mineral dust emission\f$[g/s]\f$
  real, dimension(ilg) :: fallrox !< Variable description\f$[units]\f$
  real, dimension(ilg) :: fa10rox !< Variable description\f$[units]\f$
  real, dimension(ilg) :: fa2rox !< Variable description\f$[units]\f$
  real, dimension(ilg) :: fa1rox !< Variable description\f$[units]\f$
  real, dimension(ilg) :: duwdrox !< Variable description\f$[units]\f$
  real, dimension(ilg) :: dustrox !< Variable description\f$[units]\f$
  real, dimension(ilg) :: duthrox !< Variable description\f$[units]\f$
  real, dimension(ilg) :: usmkrox !< Variable description\f$[units]\f$

  real, dimension(ilg,ilev,ntrac) :: xemis !<
  real, dimension(ilg,ilev+1)     :: zfs !<
  real, dimension(ilg)            :: gtroww !<
  real, dimension(ilg)            :: ticn !<
  real, dimension(ilg)            :: gtrowi !<
  real, dimension(ilg)            :: zsoi !<
  real, dimension(ilg)            :: zfor !<
!
  real, dimension(ilg,ntrac) :: x2demisa !<
  real, dimension(ilg,ntrac) :: x2demiss !<
  real, dimension(ilg,ntrac) :: x2demisk !<
  real, dimension(ilg,ntrac) :: x2demisf !<

  !     * molecular weight of dry air for conversion between vmr and mmr.
  real, parameter :: air_mwg = 28.970
  !
  real :: facsf
  real :: psuef1
  real :: psuef2
  real :: psuef3
  real :: psuef4
  real :: rden
  real :: rnum
  real :: xmmr
  real :: xsfxinj
  integer :: il
  integer :: jk
  integer :: nn
  !
  !=======================================================================
  !     * inject general tracer.
  !
  facsf = dtadv * grav
  do nn = 1, ntrac
    xmmr = modl_tracers(nn)%bndc * modl_tracers(nn)%mw / air_mwg
    if (modl_tracers(nn)%srf >= 1) then
      do il = il1, il2
        xsfxinj = phys_arrays%xsfxrow(il,nn)
        if (nn == ico2 .and. phys_options%specified_co2) then
          xsfxinj = 0.
        end if
        xrow(il,ilev,nn) = xrow(il,ilev,nn) + xsfxinj * facsf / dp(il,ilev)
      end do

      if (phys_options%carbon) then
         if ((.not. phys_options%specified_co2) .and. &
             (.not. phys_options%specified_anncycle_co2_lowlev)) then
!
!     * apply correction every isbeg time step
!
            if (nn == ico2 .and. mod(kount, isbeg) == 0) then
              do il = il1,il2
                xrow(il,ilev,nn) = xrow(il,ilev,nn) + co2_xsfxcorr * facsf / dp(il,ilev)
              end do
            end if
         end if
      end if
    !
    else if (modl_tracers(nn)%srf == -1) then
      do il = il1, il2
        phys_arrays%xsfxrow(il,nn) = (xmmr - xrow(il,ilev,nn)) * dp(il,ilev) / facsf
        xrow(il,ilev,nn) = xmmr
      end do
    !
    else if (modl_tracers(nn)%srf == -2) then
      do il = il1, il2
        phys_arrays%xsfxrow(il,nn) = (xmmr - xrow(il,1,nn)) * dp(il,1) / facsf
        xrow(il,1,nn)  = xmmr
      end do
    end if
  end do
!
! Return if running PLA without PAM
  if (.not. ((phys_options%pla .and. phys_options%pam) .or. &
            (.not. phys_options%pla))) then
     return
  end if
!---------------------------------------------------------------------
!     * initialization.
!
  xemis(il1:il2,:,:)=0.
!
  if (phys_options%pla .and. phys_options%pam) then
!
!     * initializations of pam emission fields.
!
     docem1(il1:il2,:) = 0.
     docem2(il1:il2,:) = 0.
     docem3(il1:il2,:) = 0.
     docem4(il1:il2,:) = 0.
     dbcem1(il1:il2,:) = 0.
     dbcem2(il1:il2,:) = 0.
     dbcem3(il1:il2,:) = 0.
     dbcem4(il1:il2,:) = 0.
     dsuem1(il1:il2,:) = 0.
     dsuem2(il1:il2,:) = 0.
     dsuem3(il1:il2,:) = 0.
     dsuem4(il1:il2,:) = 0.
     ogpp  (il1:il2,:) = 0.

  !======================================================================
  !     * primary particle emission efficiencies.
  !
     psuef1 = sue1%cnveff
     psuef2 = sue2%cnveff
     psuef3 = sue3%cnveff
     psuef4 = sue4%cnveff
  else
     psuef1 = 0.
     psuef2 = 0.
     psuef3 = 0.
     psuef4 = 0.
  end if
!
  if (phys_options%emists) then
     if (.not. phys_options%pla) then
!
!     * initialize 2d tracer emission arrays.
!
        x2demisa(il1:il2,:)=0.
        x2demiss(il1:il2,:)=0.
        x2demisk(il1:il2,:)=0.
        x2demisf(il1:il2,:)=0.
!
!---------------------------------------------------------------------
!     * fill 2d tracer emisssion arrays with interpolated results.
!
        x2demisa(il1:il2,iso2) = phys_arrays%sairrow(il1:il2)
        x2demiss(il1:il2,iso2) = phys_arrays%ssfcrow(il1:il2)
        x2demisk(il1:il2,iso2) = phys_arrays%sstkrow(il1:il2)
        x2demisf(il1:il2,iso2) = phys_arrays%sfirrow(il1:il2)
!
        x2demisa(il1:il2,ioco) = .5 * phys_arrays%oairrow(il1:il2)
        x2demiss(il1:il2,ioco) = .5 * phys_arrays%osfcrow(il1:il2)
        x2demisk(il1:il2,ioco) = .5 * phys_arrays%ostkrow(il1:il2)
        x2demisf(il1:il2,ioco) = .5 * phys_arrays%ofirrow(il1:il2)
        x2demisa(il1:il2,iocy) = .5 * phys_arrays%oairrow(il1:il2)
        x2demiss(il1:il2,iocy) = .5 * phys_arrays%osfcrow(il1:il2)
        x2demisk(il1:il2,iocy) = .5 * phys_arrays%ostkrow(il1:il2)
        x2demisf(il1:il2,iocy) = .5 * phys_arrays%ofirrow(il1:il2)
!
        x2demisa(il1:il2,ibco) = .8 * phys_arrays%bairrow(il1:il2)
        x2demiss(il1:il2,ibco) = .8 * phys_arrays%bsfcrow(il1:il2)
        x2demisk(il1:il2,ibco) = .8 * phys_arrays%bstkrow(il1:il2)
        x2demisf(il1:il2,ibco) = .8 * phys_arrays%bfirrow(il1:il2)
        x2demisa(il1:il2,ibcy) = .2 * phys_arrays%bairrow(il1:il2)
        x2demiss(il1:il2,ibcy) = .2 * phys_arrays%bsfcrow(il1:il2)
        x2demisk(il1:il2,ibcy) = .2 * phys_arrays%bstkrow(il1:il2)
        x2demisf(il1:il2,ibcy) = .2 * phys_arrays%bfirrow(il1:il2)
     end if
  end if
!
  do il = il1, il2
    zsoi(il)=merge(1., 0., prerow(il)>0.)
    zfor(il)=fcanrow(il,1)+fcanrow(il,2)
  end do
  do jk = 1, ilev
     zfs(il1:il2, jk) = zf(il1:il2, jk) + phys_arrays%phisrow(il1:il2) / grav
  end do
  zfs(il1:il2,ilev+1)=0.
!
!     * save altitude.
!
  phys_arrays%altirow(il1:il2, 1) = phys_arrays%altirow(il1:il2, 1) + (zfs(il1:il2, 1) + &
                    0.5 * (zfs(il1:il2, 1) - zfs(il1:il2, 2))) * saverad
  do jk = 2, ilev
     phys_arrays%altirow(il1:il2, jk) = phys_arrays%altirow(il1:il2, jk) + &
                                        0.5 * (zfs(il1:il2, jk) + zfs(il1:il2, jk-1)) * saverad
  end do
!
!---------------------------------------------------------------------
!     * natural emissions.
!
  call xtevolc4(xemis, pressg, dshj, zf, &
                phys_arrays%escvrow, phys_arrays%ehcvrow, phys_arrays%esevrow, &
                phys_arrays%ehevrow, esvcrox, esverox, dsuem2, psuef2, &
                iso2, phys_options%xtrachem, phys_options%pla, &
                ilg, il1, il2, ilev, ntrac, dtadv)
  call xtesoa3(xemis, pressg, dshj, phys_arrays%eostrow, phys_options%pla, ogpp, &
               ioco, iocy, ilg, il1, il2, ilev, ntrac, dtadv)

  gtroww(il1:il2) = phys_arrays%gtrot(il1:il2, iowat)
  call xtemiss10(xemis, xrow, ilg, il1, il2, ilev, ntrac, dtadv, throw, gtrowbs, &
                 ustarbs, gtroww, pressg, dshj, phys_arrays%dmsorow, phys_arrays%edmsrow, &
                 shj, phys_arrays%sicnrow, phys_arrays%edsorow, phys_arrays%edslrow, zspdso, zspdsbs, &
                 phys_arrays%flndrow, fwatrow, fnrol, &
                 phys_arrays%spotrow, phys_arrays%st01row, &
                 phys_arrays%st02row, phys_arrays%st03row, phys_arrays%st04row, phys_arrays%st06row, &
                 phys_arrays%st13row, phys_arrays%st14row, phys_arrays%st15row, phys_arrays%st16row, &
                 phys_arrays%st17row, phys_arrays%suz0row, phys_arrays%pdsfrow, phys_options%xtradust, &
                 fallrox, fa10rox, fa2rox, fa1rox, duwdrox, dustrox, duthrox, usmkrox, esdrox, &
                 bsfrac, smfrac, phys_options%pla, sicn_crt, phys_options%xtrachem)

  if (phys_options%xtradust) then
     do il = il1, il2
        phys_arrays%fallrow(il) = phys_arrays%fallrow(il) + fallrox(il) * saverad
        phys_arrays%fa10row(il) = phys_arrays%fa10row(il) + fa10rox(il) * saverad
        phys_arrays%fa2row(il)  = phys_arrays%fa2row(il)  + fa2rox(il)  * saverad
        phys_arrays%fa1row(il)  = phys_arrays%fa1row(il)  + fa1rox(il)  * saverad
        phys_arrays%duwdrow(il) = phys_arrays%duwdrow(il) + duwdrox(il) * saverad
        phys_arrays%dustrow(il) = phys_arrays%dustrow(il) + dustrox(il) * saverad
        phys_arrays%duthrow(il) = phys_arrays%duthrow(il) + duthrox(il) * saverad
        phys_arrays%usmkrow(il) = phys_arrays%usmkrow(il) + usmkrox(il) * saverad
        phys_arrays%esdrow(il)  = phys_arrays%esdrow(il)  + esdrox(il)  * saverad
     end do
  end if

!
!     * anthropogenic and anthropogenically influenced emissions.
!
  if (phys_options%emists) then
     if (.not. phys_options%pla) then
        call xttemi2(xemis, x2demisa, x2demiss, x2demisk, x2demisf, &
                     phys_arrays%fbbcrow, phys_arrays%fairrow, pressg, dshj, zf, zfs, dtadv, &
                     levwf, levair, il1, il2, ilg, ilev, ntrac)
     else
        call xttemip(xemis,docem1,docem2,docem3,docem4,dbcem1, &
              dbcem2,dbcem3,dbcem4,dsuem1,dsuem2,dsuem3, &
              dsuem4,psuef1,psuef2,psuef3,psuef4, &
              phys_arrays%sairrow,phys_arrays%ssfcrow,phys_arrays%sbiorow,phys_arrays%sshirow, &
              phys_arrays%sstkrow,phys_arrays%sfirrow,phys_arrays%bairrow,phys_arrays%bsfcrow,phys_arrays%bbiorow, &
              phys_arrays%bshirow,phys_arrays%bstkrow,phys_arrays%bfirrow,phys_arrays%oairrow,phys_arrays%osfcrow, &
              phys_arrays%obiorow,phys_arrays%oshirow,phys_arrays%ostkrow,phys_arrays%ofirrow,phys_arrays%fbbcrow, &
              phys_arrays%fairrow,pressg,dshj,zf,zfs,dtadv,levwf, &
              levair,iso2,il1,il2,ilg,ilev,ntrac)
     end if
  end if
!
!     * adjust tracer mixing ratios to account for emissions.
!
  xrow(il1:il2,1:ilev,:)=xrow(il1:il2,1:ilev,:) + xemis(il1:il2,1:ilev,:)
!
!     * diagnose emissions.
!
  if (phys_options%xtrachem .and. phys_options%emists) then
     phys_arrays%eaisrow(il1:il2)=phys_arrays%eaisrow(il1:il2)+phys_arrays%sairrow(il1:il2)*saverad
     phys_arrays%esfsrow(il1:il2)=phys_arrays%esfsrow(il1:il2)+phys_arrays%ssfcrow(il1:il2)*saverad
     phys_arrays%estsrow(il1:il2)=phys_arrays%estsrow(il1:il2)+phys_arrays%sstkrow(il1:il2)*saverad
     phys_arrays%efisrow(il1:il2)=phys_arrays%efisrow(il1:il2)+phys_arrays%sfirrow(il1:il2)*saverad
     phys_arrays%eaibrow(il1:il2)=phys_arrays%eaibrow(il1:il2)+phys_arrays%bairrow(il1:il2)*saverad
     phys_arrays%esfbrow(il1:il2)=phys_arrays%esfbrow(il1:il2)+phys_arrays%bsfcrow(il1:il2)*saverad
     phys_arrays%estbrow(il1:il2)=phys_arrays%estbrow(il1:il2)+phys_arrays%bstkrow(il1:il2)*saverad
     phys_arrays%efibrow(il1:il2)=phys_arrays%efibrow(il1:il2)+phys_arrays%bfirrow(il1:il2)*saverad
     phys_arrays%eaiorow(il1:il2)=phys_arrays%eaiorow(il1:il2)+phys_arrays%oairrow(il1:il2)*saverad
     phys_arrays%esforow(il1:il2)=phys_arrays%esforow(il1:il2)+phys_arrays%osfcrow(il1:il2)*saverad
     phys_arrays%estorow(il1:il2)=phys_arrays%estorow(il1:il2)+phys_arrays%ostkrow(il1:il2)*saverad
     phys_arrays%efiorow(il1:il2)=phys_arrays%efiorow(il1:il2)+phys_arrays%ofirrow(il1:il2)*saverad
  end if

!=======================================================================
! * tracer sinks.
!
  if (.not. phys_options%pla) then
     call xtsink3(xrow, pressg, dshj, shj, throw, hrow, shtj1, &
                  ilg, il1, il2, ilev, ntrac, dtadv)
  end if
!
! * total ice concentration and average gt over ice now passed in to drydep6.
!
  do il = il1, il2
    ticn(il) = 0.
    gtrowi(il) = 273.16  ! dummy value not used in drydep6.
    if (phys_arrays%flndrow(il) < 1.) then
      rnum = phys_arrays%farerot(il,iosic) * phys_arrays%gtrot(il,iosic)
      rden = phys_arrays%farerot(il,iosic)
      if (iulak > 0) then
        rnum = rnum + phys_arrays%farerot(il,iulak)*phys_arrays%luinrow(il)*phys_arrays%gtrot(il,iulak)
        rden = rden + phys_arrays%farerot(il,iulak)*phys_arrays%luinrow(il)
      end if
      if (irlic > 0) then
        rnum = rnum + phys_arrays%farerot(il,irlic)*phys_arrays%gtrot(il,irlic)
        rden = rden + phys_arrays%farerot(il,irlic)
      end if
      ticn(il) = rden / (1. - phys_arrays%flndrow(il))
!
      if (rden > 0.) then
        gtrowi(il) = rnum / rden
      end if
    end if
  end do
!
  call drydep6(xrow, phys_arrays%flndrow, gtrowl, gtrowi, pressg, dshj, throw, &
               shj, ticn, snorowl, zsoi, qrow, zsnm, &
               zfor, depbrol, dd4rox, dd6rox, dddrox, ddbrox, ddorox, ddsrox, &
               phys_options%xtrachem, phys_options%pla, dtadv, ilg, il1, il2, ilev, ntrac)
!
  if (phys_options%xtrachem) then
     do il = il1, il2
        ! Emissions
        phys_arrays%esvcrow(il) = phys_arrays%esvcrow(il) + esvcrox(il) * saverad
        phys_arrays%esverow(il) = phys_arrays%esverow(il) + esverox(il) * saverad

        phys_arrays%edslrow(il) = phys_arrays%edslrow(il) + edslrox(il) * saverad
        phys_arrays%edsorow(il) = phys_arrays%edsorow(il) + edsorox(il) * saverad

        ! Dry deposition
        phys_arrays%dd4row(il) = phys_arrays%dd4row(il) + dd4rox(il) * saverad
     end do
     if (.not. phys_options%pla) then
        ! Dry deposition
        do il = il1, il2
           phys_arrays%dd6row(il) = phys_arrays%dd6row(il) + dd6rox(il) * saverad
           phys_arrays%ddbrow(il) = phys_arrays%ddbrow(il) + ddbrox(il) * saverad
           phys_arrays%dddrow(il) = phys_arrays%dddrow(il) + dddrox(il) * saverad
           phys_arrays%ddorow(il) = phys_arrays%ddorow(il) + ddorox(il) * saverad
           phys_arrays%ddsrow(il) = phys_arrays%ddsrow(il) + ddsrox(il) * saverad
        end do
     end if
  end if

  return
 end subroutine insemip3

 end module insemip_mod
!> \file
!> This is an example of adding text at the end of the routine.
!! Your detailed description of the routine can be put here, including scientific
!! numerics, and another other important information.
!! Doxygen should be able to translate LaTeX and it is possible to include
!! references using "\cite", for example, \cite vonSalzen2013.
!! Equations can be included as well, as inline equations \f$ F=ma \f$,
!! or in the equation environment \n
!! (NOTE that HTML will not number the equation but it will in LaTeX),
!! \f{equation}{
!!  F_1=ma_1
!! \f}
