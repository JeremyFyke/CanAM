!> \file insemip.F90
!> \brief CanAM Physics interface for emissions input and dry deposition routines.
!!
!! @author Routine author name(s)
!
 module insemip_mod

 implicit none

 public :: insemip3

 contains
 subroutine insemip3(pa, xrow, throw, qrow, hrow, pressg, zf, dp, depbrol,  &
                     dshj, shj, shtj1, gtrowl, gtrowbs, ustarbs, snorowl, fcanrow, &
                     docem1, docem2, docem3, docem4, dbcem1, dbcem2,               &
                     dbcem3, dbcem4, dsuem1, dsuem2, dsuem3, dsuem4, ogpp,         &
                     bsfrac, smfrac, fwatrow, fnrol, zspdso, zspdsbs, zsnm,        &
                     iosic, iowat, irlic, iulak, radj, zh, ph,                     &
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
  use agcm_types_mod,   only: phys_arrays_type
  use agcm_types_mod,   only: phys_options
  use agcm_types_mod,   only: phys_diag
  use psizes_19,        only: ilev, levair, levwf, ntrac, ican, ntld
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
  real, intent(in) :: dtadv  !< advective time step for atmospheric model \f$[seconds]\f$
  real, intent(in) :: sicn_crt
  real, intent(in), dimension(ilg) :: radj   !< Latitude \f$[radians]\f$

  type(phys_arrays_type), intent(inout)      :: pa

  real, intent(inout), dimension(ilg,ilev,ntrac) :: xrow !< Tracer mixing ratio\f$[units]\f$
  real, intent(in)   , dimension(ilg,ilev)   :: zf !< height above ground at grid cell interface \f$[m]\f$ 
  real, intent(in)   , dimension(ilg,ilev)   :: throw !< Physics internal field for temperature \f$[K]\f$
  real, intent(in)   , dimension(ilg,ilev)   :: qrow  !< Physics internal field for specific humidity \f$[kg kg^{-1}]\f$
  real, intent(in)   , dimension(ilg)        :: pressg !< Surface pressure \f$[Pa]\f$
  real, intent(in)   , dimension(ilg,ilev)   :: dp     !< Pressure thickness of thermodynamic layers \f$[Pa]\f$
  real, intent(in)   , dimension(ilg,ilev)   :: zh     !< height above ground \f$[m]\f$
  real, intent(in)   , dimension(ilg,ilev)   :: ph     !< Pressure \f$[hPa]\f$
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
  real, dimension(ilg) :: ddarox !< Variable description\f$[units]\f$
  real, dimension(ilg) :: ddcrox !< Variable description\f$[units]\f$
  real, dimension(ilg) :: ddorox !< Variable description\f$[units]\f$
  real, dimension(ilg) :: ddsrox !< Variable description\f$[units]\f$

  ! Extra dust aerosol diagnostic ('xtradust') local arrays
  real, dimension(ilg) :: esdrox  !< Instantaneous Mineral dust emission (total) \f$[g/s]\f$
  real, dimension(ilg) :: esdarox !< Instantaneous Mineral dust emission (fine) \f$[g/s]\f$
  real, dimension(ilg) :: esdcrox !< Instantaneous Mineral dust emission (coarse) \f$[g/s]\f$
  real, dimension(ilg) :: fallrox !< Variable description\f$[units]\f$
  real, dimension(ilg) :: fa10rox !< Variable description\f$[units]\f$
  real, dimension(ilg) :: fa2rox  !< Variable description\f$[units]\f$
  real, dimension(ilg) :: fa1rox  !< Variable description\f$[units]\f$
  real, dimension(ilg) :: duwdrox !< Variable description\f$[units]\f$
  real, dimension(ilg) :: dustrox !< Variable description\f$[units]\f$
  real, dimension(ilg) :: duthrox !< Variable description\f$[units]\f$
  real, dimension(ilg) :: usmkrox !< Variable description\f$[units]\f$

  real, dimension(ilg,ilev,ntrac) :: xemis !< 3D emissions for each tracer \f$[kgC/m^2/sec]\f$
  real, dimension(ilg,ilev+1)     :: zfs !<
  real, dimension(ilg)            :: gtroww !<
  real, dimension(ilg)            :: ticn !<
  real, dimension(ilg)            :: gtrowi !<
  real, dimension(ilg)            :: zsoi !<
  real, dimension(ilg)            :: zfor !<
  real, dimension(ilg)            :: pltop !< fire plume height \f$[m]\f$
!
  real, dimension(ilg,ntrac) :: x2demisa !<
  real, dimension(ilg,ntrac) :: x2demiss !<
  real, dimension(ilg,ntrac) :: x2demisk !<
  real, dimension(ilg,ntrac) :: x2demisf !< 2D fire emissions \f$[kgC/m^2/sec]\f$

  ! Local variables for gas-phase chemistry, when it is turned on.
  real :: prx1, xmmrf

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
  integer :: il
  integer :: jk
  integer :: nn
  !
  real, dimension(levair), target :: zair_old = &
           [ 610., 1220., 1830., 2440., 3050., 3660., 4270., &
            4880., 5490., 6100., 6710., 7320., 7930., 8540., &
            9150., 9760.,10370.,10980.,11590.,12200.,12810., &
           13420.,14030.,14640.,15250. ]
  real, dimension(levair), target :: zair_new = &
           [ 1000.,  2000.,  3000.,  4000.,  5000.,  6000.,  7000., &
             8000.,  9000., 10000., 11000., 12000., 13000., 14000., &
            15000., 16000., 17000., 18000., 19000., 20000., 21000., &
            22000., 23000., 24000., 25000.]
  real, pointer, dimension(:) :: zair
  !
  !=======================================================================
  !     * inject general tracer.
  !
  pa%xsfxrow = 0.0
  if (phys_options%carbon .and. (.not. phys_options%specified_co2) .and. &
      mod(kount, isbeg) == 0) then
     pa%xsfxrow(il1:il2, ico2) = pa%xsfxrow(il1:il2, ico2) + pa%eco2row(il1:il2)
     !       
     !* Add CO2 flux from coupler over non-land (fcoorow > 0.0 only if the coupler's
     !  biogemchemistry option is set).      
     pa%xsfxrow(il1:il2, ico2) = pa%xsfxrow(il1:il2, ico2) + pa%fcoorow(il1:il2) * &
                                (1. - pa%flndrow(il1:il2) - pa%flkurow(il1:il2))
     !       
     ! * Add co2 flux from CTEM to that (passed from the coupler) for the ocean.
     !       
     do nn = 1, ntld
        pa%xsfxrow(il1:il2, ico2) = pa%xsfxrow(il1:il2, ico2) + &
                               (pa%fcolrot(il1:il2, nn) * 0.044011) * pa%farerot(il1:il2, nn)
     end do
  end if
  
  facsf = dtadv * grav
  do nn = 1, ntrac
    xmmr = modl_tracers(nn)%bndc * modl_tracers(nn)%mw / air_mwg
    if (modl_tracers(nn)%srf >= 1) then
      do il = il1, il2
         xrow(il,ilev,nn) = xrow(il,ilev,nn) + pa%xsfxrow(il,nn) * facsf / dp(il,ilev)
      end do
    !
    else if (modl_tracers(nn)%srf == -1) then
      do il = il1, il2
        pa%xsfxrow(il,nn) = (xmmr - xrow(il,ilev,nn)) * dp(il,ilev) / facsf
        xrow(il,ilev,nn) = xmmr
      end do
    !
    else if (modl_tracers(nn)%srf == -2) then
      do il = il1, il2
        pa%xsfxrow(il,nn) = (xmmr - xrow(il,1,nn)) * dp(il,1) / facsf
        xrow(il,1,nn)  = xmmr
      end do
    !
    elseif (phys_options%gas_chem .and. modl_tracers(nn)%srf==-3) then
      ! TO DO: tie Dave to his chair until he says what these magic numbers are
      do il = il1, il2
        if (abs(radj(il)) < 0.34907) then
          xmmrf = xmmr
        else if (radj(il) > 0.0) then
          prx1 = min(radj(il), 0.785398)
          xmmrf = (xmmr-4.0E-13) *0.5 * (1.0 + cos(36.0*(prx1-0.34907)/5.0)) &
                + 4.0e-13
        else if (radj(il) < 0.0) then
          prx1 = min(-1.0*radj(il), 0.785398)
          xmmrf = (xmmr-6.0e-13) * 0.5 * (1.0 + cos(36.0*(prx1-0.34907)/5.0)) &
                + 6.0e-13
        end if
        pa%xsfxrow(il,nn) = (xmmrf-xrow(il,ilev,nn)) &
                          * (dshj(il,ilev)*pressg(il)) / facsf
        xrow(il,ilev,nn) = xmmrf
      end do
    end if
  end do  ! end loop NN over NTRAC tracers
  
  if (phys_options%carbon .and. &
      (.not. phys_options%specified_co2) .and. &
      (.not. phys_options%specified_anncycle_co2_lowlev)) then
!
!    * apply correction every isbeg time step
!
     if (mod(kount, isbeg) == 0) then
        do il = il1,il2
           xrow(il,ilev,ico2) = xrow(il,ilev,ico2) + co2_xsfxcorr * facsf / dp(il,ilev)
        end do
     end if
  end if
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
        x2demisa(il1:il2,iso2) = pa%sairrow(il1:il2)
        x2demiss(il1:il2,iso2) = pa%ssfcrow(il1:il2)
        x2demisk(il1:il2,iso2) = pa%sstkrow(il1:il2)
        x2demisf(il1:il2,iso2) = pa%sfirrow(il1:il2) ! f for wildfire emissions (CTEM doesn't have SO2 fire emis, but Ruth will add)
!
        x2demisa(il1:il2,ioco) = .5 * pa%oairrow(il1:il2)
        x2demiss(il1:il2,ioco) = .5 * pa%osfcrow(il1:il2)
        x2demisk(il1:il2,ioco) = .5 * pa%ostkrow(il1:il2)
        x2demisa(il1:il2,iocy) = .5 * pa%oairrow(il1:il2)
        x2demiss(il1:il2,iocy) = .5 * pa%osfcrow(il1:il2)
        x2demisk(il1:il2,iocy) = .5 * pa%ostkrow(il1:il2)
!
        x2demisa(il1:il2,ibco) = .8 * pa%bairrow(il1:il2)
        x2demiss(il1:il2,ibco) = .8 * pa%bsfcrow(il1:il2) ! this includes grass fires too (+ anthro)
        x2demisk(il1:il2,ibco) = .8 * pa%bstkrow(il1:il2)
        x2demisa(il1:il2,ibcy) = .2 * pa%bairrow(il1:il2)
        x2demiss(il1:il2,ibcy) = .2 * pa%bsfcrow(il1:il2) ! this includes grass fires too (+ anthro)
        x2demisk(il1:il2,ibcy) = .2 * pa%bstkrow(il1:il2)
	
	if(phys_options%ctem_fire) then
	   if (phys_options%agcm_classic) then 
	      x2demisf(il1:il2,ibco) = .8 * pa%embcrow(il1:il2) ! CLASSIC comes in kgC/m2/sec 
	      x2demisf(il1:il2,ibcy) = .2 * pa%embcrow(il1:il2)   
	      x2demisf(il1:il2,ioco) = .5 * pa%emocrow(il1:il2)  
	      x2demisf(il1:il2,iocy) = .5 * pa%emocrow(il1:il2)  
	    else
	      x2demisf(il1:il2,ibco) = .8 * pa%embcrow(il1:il2)/1000. / 86400. ! CTEM comes in g/m2/day 
	      x2demisf(il1:il2,ibcy) = .2 * pa%embcrow(il1:il2)/1000. / 86400.  
	      x2demisf(il1:il2,ioco) = .5 * pa%emocrow(il1:il2)/1000. / 86400. 
	      x2demisf(il1:il2,iocy) = .5 * pa%emocrow(il1:il2)/1000. / 86400. 
	    end if	    	   
	else   
           x2demisf(il1:il2,ibco) = .8 * pa%bfirrow(il1:il2) ! f for wildfire emissions (doesn't include bsfc - for savana fires)
           x2demisf(il1:il2,ibcy) = .2 * pa%bfirrow(il1:il2) ! f for wildfire emissions
           x2demisf(il1:il2,ioco) = .5 * pa%ofirrow(il1:il2) ! f for wildfire emissions
           x2demisf(il1:il2,iocy) = .5 * pa%ofirrow(il1:il2) ! f for wildfire emissions
        end if
     end if
  end if
!
  do il = il1, il2
    zsoi(il)=merge(1., 0., pa%pcprol(il) > 0.)
    zfor(il)=fcanrow(il,1)+fcanrow(il,2)
  end do
  do jk = 1, ilev
     zfs(il1:il2, jk) = zf(il1:il2, jk) + pa%phisrow(il1:il2) / grav
  end do
  zfs(il1:il2,ilev+1)=0.
!
!     * save altitude.
!
  pa%altirow(il1:il2, 1) = pa%altirow(il1:il2, 1) + (zfs(il1:il2, 1) + &
                    0.5 * (zfs(il1:il2, 1) - zfs(il1:il2, 2))) * saverad
  do jk = 2, ilev
     pa%altirow(il1:il2, jk) = pa%altirow(il1:il2, jk) + &
                    0.5 * (zfs(il1:il2, jk) + zfs(il1:il2, jk-1)) * saverad
  end do
!
!---------------------------------------------------------------------
!     * natural emissions.
!
  call xtevolc4(xemis, pressg, dshj, zf,                       &
                pa%escvrow, pa%ehcvrow, pa%esevrow,            &
                pa%ehevrow, esvcrox, esverox, dsuem2, psuef2,  &
                iso2, phys_diag%xtrachem, phys_options%pla,    &
                ilg, il1, il2, ilev, ntrac, dtadv)
  call xtesoa3(xemis, pressg, dshj, pa%eostrow, phys_options%pla, ogpp, &
               ioco, iocy, ilg, il1, il2, ilev, ntrac, dtadv)

  gtroww(il1:il2) = pa%gtrot(il1:il2, iowat)
  call xtemiss10(xemis, xrow, ilg, il1, il2, ilev, ntrac, dtadv, throw, gtrowbs, &
                 ustarbs, gtroww, pressg, dshj, pa%dmsorow, pa%edmsrow,          &
                 shj, pa%sicnrow, edsorox, edslrox, zspdso, zspdsbs,             &
                 pa%flndrow, fwatrow, fnrol, pa%spotrow, pa%st01row,             &
                 pa%st02row, pa%st03row, pa%st04row, pa%st06row,                 &
                 pa%st13row, pa%st14row, pa%st15row, pa%st16row,                 &
                 pa%st17row, pa%suz0row, pa%pdsfrow, phys_diag%xtradust,         &
                 fallrox, fa10rox, fa2rox, fa1rox, duwdrox, dustrox, duthrox,    &
                 usmkrox, esdrox, esdarox, esdcrox, bsfrac, smfrac,              &
                 phys_options%pla, sicn_crt, phys_diag%xtrachem)

  if (phys_diag%xtradust .and. (.not. phys_options%pla)) then
     do il = il1, il2
        pa%fallrow(il) = pa%fallrow(il) + fallrox(il) * saverad
        pa%fa10row(il) = pa%fa10row(il) + fa10rox(il) * saverad
        pa%fa2row(il)  = pa%fa2row(il)  + fa2rox(il)  * saverad
        pa%fa1row(il)  = pa%fa1row(il)  + fa1rox(il)  * saverad
        pa%duwdrow(il) = pa%duwdrow(il) + duwdrox(il) * saverad
        pa%dustrow(il) = pa%dustrow(il) + dustrox(il) * saverad
        pa%duthrow(il) = pa%duthrow(il) + duthrox(il) * saverad
        pa%usmkrow(il) = pa%usmkrow(il) + usmkrox(il) * saverad
        pa%esdrow(il)  = pa%esdrow(il)  + esdrox(il)  * saverad
        pa%esdarow(il) = pa%esdarow(il) + esdarox(il) * saverad
        pa%esdcrow(il) = pa%esdcrow(il) + esdcrox(il) * saverad
     end do
  end if

!
!     * anthropogenic and anthropogenically influenced emissions.
!
  if (phys_options%emists) then
     if (phys_options%with_2022_emissions) then
        zair => zair_new
     else
        zair => zair_old
     end if
     if (phys_options%pla) then
        call xttemip(xemis, docem1, docem2, docem3, docem4, dbcem1,       &
              dbcem2, dbcem3, dbcem4, dsuem1, dsuem2, dsuem3,             &
              dsuem4, psuef1, psuef2, psuef3, psuef4,                     &
              pa%sairrow, pa%ssfcrow, pa%sbiorow, pa%sshirow,             &
              pa%sstkrow, pa%sfirrow, pa%bairrow, pa%bsfcrow, pa%bbiorow, &
              pa%bshirow, pa%bstkrow, pa%bfirrow, pa%oairrow, pa%osfcrow, &
              pa%obiorow, pa%oshirow, pa%ostkrow, pa%ofirrow, pa%fbbcrow, &
              pa%fairrow, pressg, dshj, zf, zfs, dtadv, zair,             &
              levwf, levair, iso2, il1, il2, ilg, ilev, ntrac)     
     else
        call xttemi2(xemis, x2demisa, x2demiss, x2demisk, x2demisf,        &
                     pa%fbbcrow, pa%fairrow, pressg, dshj, zf, zfs, dtadv, &
                     zair, levwf, levair, il1, il2, ilg, ilev, ntrac,      &
		     phys_options%cffeps_plume, throw, pa%zgrol,   &
		     pa%fienrow, pa%fabrow,zh,ph,shj,pltop)
     
        if(phys_options%cffeps_plume) then
	   ! save fire plume top output for diagnostics
           pa%plhrow(:) = 0.0 ! initialize
           do il = il1, il2
	      pa%plhrow(il) = pa%plhrow(il) + pltop(il) ! * saverad
	   end do
	end if
              
        ! Half of the terpene emissions forms new particles near emission 
        ! sources, the other half can condense onto existing aerosol.
        docem2(il1:il2,:) = docem2(il1:il2,:) + ogpp(il1:il2,:)*0.5
        ogpp(il1:il2,:) = ogpp(il1:il2,:)*0.5
              
     end if
  end if
!
!     * adjust tracer mixing ratios to account for emissions.
!
  xrow(il1:il2,1:ilev,:) = xrow(il1:il2,1:ilev,:) + xemis(il1:il2,1:ilev,:)
  pa%xsfxrow(il1:il2,:)  = pa%xsfxrow(il1:il2,:) + xemis(il1:il2,ilev,:)
!
!     * diagnose emissions.
!
  if (phys_diag%xtrachem .and. phys_options%emists) then
     pa%eaisrow(il1:il2)=pa%eaisrow(il1:il2)+pa%sairrow(il1:il2)*saverad
     pa%esfsrow(il1:il2)=pa%esfsrow(il1:il2)+pa%ssfcrow(il1:il2)*saverad
     pa%estsrow(il1:il2)=pa%estsrow(il1:il2)+pa%sstkrow(il1:il2)*saverad
     pa%efisrow(il1:il2)=pa%efisrow(il1:il2)+pa%sfirrow(il1:il2)*saverad
     pa%eaibrow(il1:il2)=pa%eaibrow(il1:il2)+pa%bairrow(il1:il2)*saverad
     pa%esfbrow(il1:il2)=pa%esfbrow(il1:il2)+pa%bsfcrow(il1:il2)*saverad
     pa%estbrow(il1:il2)=pa%estbrow(il1:il2)+pa%bstkrow(il1:il2)*saverad
     pa%efibrow(il1:il2)=pa%efibrow(il1:il2)+pa%bfirrow(il1:il2)*saverad
     pa%eaiorow(il1:il2)=pa%eaiorow(il1:il2)+pa%oairrow(il1:il2)*saverad
     pa%esforow(il1:il2)=pa%esforow(il1:il2)+pa%osfcrow(il1:il2)*saverad
     pa%estorow(il1:il2)=pa%estorow(il1:il2)+pa%ostkrow(il1:il2)*saverad
     pa%efiorow(il1:il2)=pa%efiorow(il1:il2)+pa%ofirrow(il1:il2)*saverad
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
    if (pa%flndrow(il) < 1.) then
      rnum = pa%farerot(il,iosic) * pa%gtrot(il,iosic)
      rden = pa%farerot(il,iosic)
      if (iulak > 0) then
        rnum = rnum + pa%farerot(il,iulak)*pa%luinrow(il)*pa%gtrot(il,iulak)
        rden = rden + pa%farerot(il,iulak)*pa%luinrow(il)
      end if
      if (irlic > 0) then
        rnum = rnum + pa%farerot(il,irlic)*pa%gtrot(il,irlic)
        rden = rden + pa%farerot(il,irlic)
      end if
      ticn(il) = rden / (1. - pa%flndrow(il))
!
      if (rden > 0.) then
        gtrowi(il) = rnum / rden
      end if
    end if
  end do
!
  call drydep6(xrow, pa%flndrow, gtrowl, gtrowi, pressg, dshj, throw,          &
               shj, ticn, snorowl, zsoi, qrow, zsnm, zfor, depbrol,            &
               dd4rox, dd6rox, dddrox, ddarox, ddcrox, ddbrox, ddorox, ddsrox, &
               phys_diag%xtrachem, phys_options%pla, dtadv, ilg, il1, il2, ilev, ntrac)
!
  if (phys_diag%xtrachem) then
     do il = il1, il2
        ! Emissions
        pa%esvcrow(il) = pa%esvcrow(il) + esvcrox(il) * saverad
        pa%esverow(il) = pa%esverow(il) + esverox(il) * saverad

        pa%edslrow(il) = pa%edslrow(il) + edslrox(il) * saverad
        pa%edsorow(il) = pa%edsorow(il) + edsorox(il) * saverad

        ! Dry deposition
        pa%dd4row(il) = pa%dd4row(il) + dd4rox(il) * saverad
     end do
     if (.not. phys_options%pla) then
        ! Dry deposition
        do il = il1, il2
           pa%dd6row(il) = pa%dd6row(il) + dd6rox(il) * saverad
           pa%ddbrow(il) = pa%ddbrow(il) + ddbrox(il) * saverad
           pa%dddrow(il) = pa%dddrow(il) + dddrox(il) * saverad
           pa%ddarow(il) = pa%ddarow(il) + ddarox(il) * saverad
           pa%ddcrow(il) = pa%ddcrow(il) + ddcrox(il) * saverad
           pa%ddorow(il) = pa%ddorow(il) + ddorox(il) * saverad
           pa%ddsrow(il) = pa%ddsrow(il) + ddsrox(il) * saverad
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
