!> \file insemip.F90
!> \brief CanAM Physics interface for emissions input and dry deposition routines.
!!
!! @author Routine author name(s)
!
 module insemip_mod

 implicit none

 public :: insemip3

 contains
 subroutine insemip3(pa, xrow, throw, qrow, hrow, pressg, zf, dp, depbrol,           &
                     dshj, shj, shtj1, gtrowl, gtrowbs, ustarbs, snorowl, fcanrow,   &
                     dbcem1, dbcem2, dbcem3, dbcem4, docem1, docem2, docem3, docem4, &
                     dsuem1, dsuem2, dsuem3, dsuem4, ogpp, fluxdist,                 &
                     bsfrac, smfrac, fwatrow, fnrol, zspdso, zspdsbs, zsnm,          &
                     iosic, iowat, irlic, iulak, radj,   zh, ph,                     &
                     saverad, kount, dtadv, il1, il2, ilg)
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
!
  use agcm_types_mod,   only: phys_arrays_type, phys_options, phys_diag
  use psizes_19,        only: ilev, levair, levwf, ntrac, ican, ntld
  use phys_consts,      only: grav, t1s
  use tracers_info_mod, only: modl_tracers, ico2, iso2, ibco, ibcy, ioco, iocy, itrn, &
                              co2_xsfxcorr
  use times_mod,        only: iday, delt, gmt
  use radcons_mod,      only: rmch4
  use duparm,           only: nbins
  use intervals,        only: lsbeg
  !
  use tracers_info_mod, only: modl_tracers, ico2, iso2, ibco, ibcy,  ioco, iocy, co2_xsfxcorr, ich4!, indxa
  ! use sdemi,            only: sue1, sue2, sue3, sue4
  implicit none
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: iosic
  integer, intent(in) :: iowat
  integer, intent(in) :: irlic
  integer, intent(in) :: iulak
  integer, intent(in) :: kount  !< Current model timestep \f$[unitless]\f$
  real, intent(in) :: saverad  !< Reciprocal of timestep interval to save radiative transfer output \f$[unitless]\f$
  real, intent(in) :: dtadv  !< advective time step for atmospheric model \f$[seconds]\f$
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
  real, intent(out)  , dimension(ilg,ilev) :: ogpp !<  secondary organic aerosol precursor gas chemical production or emission rate \f$[kg/kg/sec]\f$
  real, intent(out)  , dimension(ilg,nbins) :: fluxdist !< size-resolved dust flux \f$[g/cm2/s]\f$

  ! PAM emission arrays
  real, intent(out)  , dimension(ilg,ilev) :: dbcem1 !< Black carbon emission rate for open vegetation and biofuel burning \f$[kg/kg/sec]\f$
  real, intent(out)  , dimension(ilg,ilev) :: dbcem2 !< Black carbon emission rate for fossil fuel burning \f$[kg/kg/sec]\f$
  real, intent(out)  , dimension(ilg,ilev) :: dbcem3 !< Black carbon emission rate for aircraft \f$[kg/kg/sec]\f$
  real, intent(out)  , dimension(ilg,ilev) :: dbcem4 !< Black carbon emission rate for shipping \f$[kg/kg/sec]\f$
  real, intent(out)  , dimension(ilg,ilev) :: docem1 !< Organic aerosol emission rate for open vegetation and biofuel burning \f$[kg/kg/sec]\f$
  real, intent(out)  , dimension(ilg,ilev) :: docem2 !< Organic aerosol emission rate for fossil fuel burning \f$[kg/kg/sec]\f$
  real, intent(out)  , dimension(ilg,ilev) :: docem3 !< Organic aerosol emission rate for aircraft \f$[kg/kg/sec]\f$
  real, intent(out)  , dimension(ilg,ilev) :: docem4 !< Organic aerosol emission rate for shipping \f$[kg/kg/sec]\f$
  real, intent(out)  , dimension(ilg,ilev) :: dsuem1 !< Ammonium sulphate emission rate for open vegetation and biofuel burning \f$[kg/kg/sec]\f$
  real, intent(out)  , dimension(ilg,ilev) :: dsuem2 !< Ammonium sulphate emission rate for fossil fuel burning \f$[kg/kg/sec]\f$
  real, intent(out)  , dimension(ilg,ilev) :: dsuem3 !< Ammonium sulphate emission rate for aircraft \f$[kg/kg/sec]\f$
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
  real, dimension(ilg) :: ddprox !< {210-PB} dry deposition \f$[Kg/{m2-sec}]\f$

  ! Extra dust aerosol diagnostic ('xtradust') local arrays
  real, dimension(ilg) :: esdrox  !< Instantaneous Mineral dust emission (total) \f$[g/s]\f$
  real, dimension(ilg) :: esdarox !< Instantaneous Mineral dust emission (fine) \f$[g/s]\f$
  real, dimension(ilg) :: esdcrox !< Instantaneous Mineral dust emission (coarse) \f$[g/s]\f$
  real, dimension(ilg) :: esdxrox !< Instantaneous Mineral dust emission (ultracoarse nonadvected) \f$[g/s]\f$
  real, dimension(ilg) :: dmskrox !< Dust emissions mask (is this gridcell a potential source?) \f$[dimensionless]\f$

  real, dimension(ilg,ilev,ntrac) :: xemis !< 3D emissions for each tracer \f$[kgC/m^2/sec]\f$
  real, dimension(ilg,ilev+1)     :: zfs !<
  real, dimension(ilg,ilev)       :: fact3d !<
  real, dimension(ilg)            :: gtroww !<
  real, dimension(ilg)            :: ticn !<
  real, dimension(ilg)            :: gtrowi !<
  real, dimension(ilg)            :: zsoi !<
  real, dimension(ilg)            :: zfor !<
  real, dimension(ilg)            :: pltop !< fire plume height \f$[m]\f$

  ! Local variables for gas-phase chemistry, when it is turned on.
  real :: prx1, xmmrf

  !     * molecular weight of dry air for conversion between vmr and mmr.
  real, parameter :: air_mwg = 28.970
  !
  real :: facsf
  real :: rden
  real :: rnum
  real :: xmmr
  integer :: il
  integer :: jk
  integer :: nn
  !
  real, dimension(levair) :: zair = &
           [ 1000.,  2000.,  3000.,  4000.,  5000.,  6000.,  7000., &
             8000.,  9000., 10000., 11000., 12000., 13000., 14000., &
            15000., 16000., 17000., 18000., 19000., 20000., 21000., &
            22000., 23000., 24000., 25000.]
  real, dimension(levwf), parameter :: zwf = &
           [100., 500., 1000., 2000., 3000., 6000.]
  real :: seconds_in_day

  !
  !=======================================================================
  !     * inject general tracer.
  !
  pa%xsfxrow(il1:il2, 1:ntrac) = 0.0
  if ((.not. phys_options%specified_co2) .and. lsbeg) then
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

  ! connect surface fluxes from land and emissions to atmosphere
  if ( phys_options%prognostic_ch4==1) then
    ! copy land fluxes in the timepstep before the end of the day
    seconds_in_day = 60.0 * 60 * 24
    if ( gmt == (seconds_in_day - delt) ) then
      !  write(6,*) 'Copying values ...'
      pa%ch4wrol(:) = pa%cw1drow(il1:il2)
      pa%ch4frol(:) = pa%ch4frow(il1:il2)
      pa%ch4srol(:) = pa%ch4srow(il1:il2)
    end if

    pa%xsfxrow(il1:il2, ich4) = 0.0
    ! add ch4 flux from wetlands. Flux is in units of u-mol CH4-C/m^s/s
    ! convert to kg CH4/m^2/s multiplying by 1.6e-8
    pa%xsfxrow(il1:il2, ich4) = pa%xsfxrow(il1:il2, ich4) + pa%ch4wrol(il1:il2) * 1.6e-8

    ! add other natural sources and sinks
    pa%xsfxrow(il1:il2, ich4) = pa%xsfxrow(il1:il2, ich4) +&
      ! termite emissions from Ulas 2025
      pa%cterrow(il1:il2) + &
      ! other natural emissions (oceanic, geological, lakes) from Ulas 2025
      pa%cothrow(il1:il2) 

    !  Soil uptake (convert to kg CH4/m^2/s multiplying by 1.6e-8)
    pa%xsfxrow(il1:il2, ich4) = pa%xsfxrow(il1:il2, ich4) - pa%ch4srol(il1:il2) * 1.6e-8
  endif
  
  facsf = dtadv * grav
  do nn = 1, ntrac
  ! calculate mixing ratio. bndc: background cpncentration, mw: molecular weight, air_mwg:air molecular weight
    xmmr = modl_tracers(nn)%bndc * modl_tracers(nn)%mw / air_mwg
    if (modl_tracers(nn)%srf >= 1) then
    ! convert flux to mixing ratio
    ! mixing ratio += flux * dt * grav / dp
    ! the flux seems to be in kg/m^2s units. Is the 0.044011 factor used to convert from mol C to kg CO2?
      do il = il1, il2
         xrow(il,ilev,nn) = xrow(il,ilev,nn) + pa%xsfxrow(il,nn) * facsf / dp(il,ilev)
      end do
    ! in these case the flux is calculates as flux = df * dp / (dt g)
    else if (modl_tracers(nn)%srf == -1) then
      do il = il1, il2
        pa%xsfxrow(il,nn) = (xmmr - xrow(il,ilev,nn)) * dp(il,ilev) / facsf
        xrow(il,ilev,nn) = xmmr
      end do
    ! this is just for the first layer?
    else if (modl_tracers(nn)%srf == -2) then
      do il = il1, il2
        pa%xsfxrow(il,nn) = (xmmr - xrow(il,1,nn)) * dp(il,1) / facsf
        xrow(il,1,nn)  = xmmr
      end do
    !
    else if (phys_options%gas_chem .and. modl_tracers(nn)%srf == -3) then
      ! TO DO: tie Dave to his chair until he says what these magic numbers are
      ! Here the mixing ratio is adjusted based on the latitude. I guess this is to tune the concentrations
      ! of some species?
      do il = il1, il2
        if (abs(radj(il)) < 0.34907) then
          xmmrf = xmmr
        else if (radj(il) > 0.0) then
          prx1 = min(radj(il), 0.785398)
          xmmrf = (xmmr-4.0E-13) *0.5 * (1.0 + cos(36.0*(prx1-0.34907)/5.0)) + 4.0e-13
        else if (radj(il) < 0.0) then
          prx1 = min(-1.0*radj(il), 0.785398)
          xmmrf = (xmmr-6.0e-13) * 0.5 * (1.0 + cos(36.0*(prx1-0.34907)/5.0)) + 6.0e-13
        end if
        pa%xsfxrow(il,nn) = (xmmrf - xrow(il,ilev,nn)) * dp(il,ilev) / facsf
        xrow(il,ilev,nn) = xmmrf
      end do
    end if
  end do  ! end loop NN over NTRAC tracers
  
  if ((.not. phys_options%specified_co2) .and. &
      (.not. phys_options%specified_anncycle_co2_lowlev)) then
!
!    * apply correction every isbeg time step
!
     if (lsbeg) then
        do il = il1,il2
           xrow(il,ilev,ico2) = xrow(il,ilev,ico2) + co2_xsfxcorr * facsf / dp(il,ilev)
        end do
     end if
  end if

  ! update prognostic CH4 tracer converting from mass to volume mixing ratio
  if ( phys_options%prognostic_ch4==1 ) then
    pa%ch4prow(il1:il2, 1:ilev) = xrow(il1:il2,1:ilev,ich4) * 28.9647/16.04
    pa%ch4prol(il1:il2, 1:ilev) = pa%ch4prow(il1:il2, 1:ilev) 
  endif

  ! if CH4 control exp, just keep ch4 constant
  if ( phys_options%prognostic_ch4==2 ) then
    pa%ch4prow(il1:il2, 1:ilev) = rmch4 * 28.9647/16.04
  endif

! Return if running PLA without PAM
  if (.not. ((phys_options%pla .and. phys_options%pam) .or. &
            (.not. phys_options%pla))) then
     return
  end if
!---------------------------------------------------------------------
!     * initialization.
!
!  xemis (emissions) is mainly just used by the bulk scheme, 
!  but with PAM we do use it to hold so2 emissions 
!  (gas-phase SO2, the emissions that did not go into primary particles)
! 
  xemis(:,:,:)=0.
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
  end if
!
!  The intialization of bulk- and PAM-specific emission fields 
!  have been moved to the bulk- and PAM-specific emission modules
!  xttemi2 and xttemip respectively
!
! zsoi is related to soil (used in drydep6)
  do il = il1, il2
    zsoi(il)=merge(1., 0., pa%pcprol(il) > 0.)
    zfor(il)=fcanrow(il,1)+fcanrow(il,2)
  end do
!  
! zfs is related to aviation (used in xttemi2, xttemip)
  do jk = 1, ilev
     zfs(il1:il2, jk) = zf(il1:il2, jk) + pa%phisrow(il1:il2) / grav
  end do
  zfs(il1:il2,ilev+1)=0.
!
! save altitude.
!
  pa%altirow(il1:il2, 1) = pa%altirow(il1:il2, 1) + (zfs(il1:il2, 1) + &
                    0.5 * (zfs(il1:il2, 1) - zfs(il1:il2, 2))) * saverad
  do jk = 2, ilev
     pa%altirow(il1:il2, jk) = pa%altirow(il1:il2, jk) + &
                    0.5 * (zfs(il1:il2, jk) + zfs(il1:il2, jk-1)) * saverad
  end do
  !
  ! scale factor to convert units
  do jk = 1,ilev
     do il = il1,il2
        fact3d(il, jk) = dtadv * grav / (dshj(il,jk) * pressg(il))
     end do
  end do
!
!---------------------------------------------------------------------
!     * natural emissions.
!
  call xtevolc4(xemis, fact3d, zf,                       &
                pa%escvrow, pa%ehcvrow, pa%esevrow,            &
                pa%ehevrow, esvcrox, esverox, dsuem2,          &
                iso2, phys_diag%xtrachem, phys_options%pla,    &
                ilg, il1, il2, ilev, ntrac, dtadv)
  call xtesoa3(xemis, fact3d, pa%eostrow, phys_options%pla, ogpp, &
               ioco, iocy, ilg, il1, il2, ilev, ntrac, dtadv)

  gtroww(il1:il2) = pa%gtrot(il1:il2, iowat)

  call xtemiss10(xemis, xrow, esdrox, esdarox, esdcrox, esdxrox,                         &
                 throw, gtrowbs, gtroww, smfrac, bsfrac, pa%pdsfrow,                     &
                 pa%flndrow, fwatrow, fnrol, ustarbs, zspdso, zspdsbs,                   &
                 pa%dmsorow, pa%edmsrow, edsorox, edslrox, dmskrox,                      &
                 pa%spotrow, pa%st01row, pa%st02row, pa%st03row, pa%st04row, pa%st06row, &
                 pa%st13row, pa%st14row, pa%st15row, pa%st16row, pa%st17row, pa%suz0row, & 
                 ilg, il1, il2, ilev, ntrac, fact3d, ph,  fluxdist,                      &
                 phys_options%pla, phys_diag%xtradust, phys_diag%xtrachem)

  if (phys_diag%xtradust) then
     pa%dmskrow(il1:il2) = pa%dmskrow(il1:il2) + dmskrox(il1:il2) * saverad
  end if

  if (phys_diag%xtradust .and. (.not. phys_options%pla)) then
     do il = il1, il2
        pa%esdrow(il)  = pa%esdrow(il)  + esdrox(il)  * saverad
        pa%esdarow(il) = pa%esdarow(il) + esdarox(il) * saverad
        pa%esdcrow(il) = pa%esdcrow(il) + esdcrox(il) * saverad
        pa%esdxrow(il) = pa%esdxrow(il) + esdxrox(il) * saverad
     end do
  end if
!
!     * Radon emissions
!
  if (phys_options%enable_radon_lead) then
     ! Calculate the instantaneous emission rate for Radon-222;
     ! set to 1 molecules/cm^2/sec for unfrozen, snow-free ground
     ! set to 0.3 molecules/cm^2/sec for frozen ground
     ! zero emissions for glaciers and oceans/lakes
     !
     ! ----- emission of 1 atom/cm^2/sec as kg-Rn/m^2/sec
     prx1 = 2220.0 / 6.022141e+23

     do il = il1, il2
        !  - land and snow-free -
        if (pa%flndrow(il) > 0. .and. snorowl(il) <= 0.0) then
           ! - not frozen soil -
           if (gtrowl(il) <= t1s) then
              xemis(il, ilev, itrn) = 0.3 * prx1
           else
              xemis(il, ilev, itrn) = prx1
           end if
        end if
     end do
!
     pa%xsfxrow(il1:il2, itrn) = xemis(il1:il2, ilev, itrn)
!
     xemis(il1:il2, ilev, itrn) = facsf * xemis(il1:il2,ilev,itrn) / dp(il1:il2, ilev)
  end if
!
!     * anthropogenic and anthropogenically influenced emissions.
!
  if (phys_options%emists) then
    !
    if (phys_options%pla) then
      call xttemip(pa, xemis, pltop,               &
                   dbcem1, dbcem2, dbcem3, dbcem4, &
                   docem1, docem2, docem3, docem4, &
                   dsuem1, dsuem2, dsuem3, dsuem4, &
                   zair, zwf, levair, levwf, zf, zfs, &
                   dtadv, throw, pressg, zh, ph, shj, fact3d, &
                   il1, il2, ilg, ilev, ntrac)
      ! Half of the terpene emissions forms new particles near emission 
      ! sources, the other half can condense onto existing aerosol.
      ogpp(il1:il2,:) = ogpp(il1:il2,:) * 0.5
      docem2(il1:il2,:) = docem2(il1:il2,:) + ogpp(il1:il2,:)

    else

      call xttemi2(pa, xemis, pltop, pressg, throw, zf, zfs,      &
                   zair, zwf, levair, levwf, zh, ph, shj, fact3d, &
                   il1, il2, ilg, ilev, ntrac)
    end if
    ! save fire plume top output for diagnostics
    if (phys_options%cffeps_plume) then
       do il = il1, il2
          pa%plherol(il) = pltop(il)

          ! also save the clear-sky/daytime PLH for diagnostics
          if (pa%cszrol(il) > 0.001 .and. pa%cldtrol(il) < 0.5) then
            pa%plmrol(il) = pltop(il)
          end if
       end do
    end if
  end if
!
!     * adjust tracer mixing ratios to account for emissions.
!
  ! CH4 atropogenic emissions are injected here
  xrow(il1:il2,1:ilev,:) = xrow(il1:il2,1:ilev,:) + xemis(il1:il2,1:ilev,:)
  pa%xsfxrow(il1:il2,:)  = pa%xsfxrow(il1:il2,:) + xemis(il1:il2,ilev,:)

  ! save CH4 anthropogenic emissions
  if ( phys_options%prognostic_ch4==1 ) then
    pa%ch4arow(:) = 0.0
    do nn = 1, ilev
    !  pa%ch4arow(il1:il2) = pa%ch4arow(il1:il2) + xemis(il1:il2, nn, ich4) * dp(:, ilev) / (dtadv * grav)
      pa%ch4arow(il1:il2) = pa%ch4arow(il1:il2) + (pa%cabbrow(il1:il2) + pa%csffrow(il1:il2) + pa%cshirow(il1:il2)) ! I believe these are 2D only
    end do 
  endif
!
!     * diagnose total emissions
!      The sectors used depend on switch_new_lltrans and whether
!      biomass burning is prescribed or prognistic 
!      (see xttemi{2/p} for details).
!
  if (phys_diag%xtrachem .and. phys_options%emists) then

     ! first add up anthro sectors
     pa%eabbrow(il1:il2) = pa%eabbrow(il1:il2) + &
                           ( pa%bairrow(il1:il2) + pa%bstkrow(il1:il2) &
                           + pa%bshirow(il1:il2) + pa%bsffrow(il1:il2) &
                           + pa%babbrow(il1:il2)) * saverad 

     pa%eaborow(il1:il2) = pa%eaborow(il1:il2) + &
                           ( pa%oairrow(il1:il2) + pa%ostkrow(il1:il2) &
                           + pa%oshirow(il1:il2) + pa%osffrow(il1:il2) &
                           + pa%oabbrow(il1:il2)) * saverad 

     pa%eab4row(il1:il2) = pa%eab4row(il1:il2) + &
                           ( pa%sairrow(il1:il2) + pa%sstkrow(il1:il2) &
                           + pa%sshirow(il1:il2) + pa%ssffrow(il1:il2) &
                           + pa%sabbrow(il1:il2)) * saverad 
     
     ! then add the biomass burning emissions depending on experiment configuration
     if (phys_options%ctem_fire) then
        ! fire emissions from CLASSIC
        pa%eabbrow(il1:il2) = pa%eabbrow(il1:il2) + pa%embcrow(il1:il2) * saverad
        pa%eaborow(il1:il2) = pa%eaborow(il1:il2) + pa%emocrow(il1:il2) * saverad
        pa%eab4row(il1:il2) = pa%eab4row(il1:il2) + pa%emso2row(il1:il2) * saverad
     else 
        ! prescribed fire emissions
        pa%eabbrow(il1:il2) = pa%eabbrow(il1:il2) + ( pa%bsavrow(il1:il2) + pa%bfirrow(il1:il2) ) * saverad
        pa%eaborow(il1:il2) = pa%eaborow(il1:il2) + ( pa%osavrow(il1:il2) + pa%ofirrow(il1:il2) ) * saverad
        pa%eab4row(il1:il2) = pa%eab4row(il1:il2) + ( pa%ssavrow(il1:il2) + pa%sfirrow(il1:il2) ) * saverad
     end if 

  end if

!=======================================================================
! * tracer sinks.
!
  if (.not. phys_options%pla) then
     call xtsink3(xrow, ph, dshj, shj, throw, hrow, shtj1, &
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
  call drydep6(xrow, pa%flndrow, gtrowl, gtrowi, ph, throw, fact3d, &
               ticn, snorowl, zsoi, qrow, zsnm, zfor, depbrol,      &
               dd4rox, dd6rox, dddrox, ddarox, ddcrox, ddbrox,      &
               ddorox, ddsrox, ddprox, &
               phys_diag%xtrachem, phys_options%pla, ilg, il1, il2, ilev, ntrac)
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

     ! 210-Pb Dry deposition
     if (phys_options%enable_radon_lead) then
        pa%ddpbrow(il1:il2) = pa%ddpbrow(il1:il2) + ddprox(il1:il2) * saverad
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
