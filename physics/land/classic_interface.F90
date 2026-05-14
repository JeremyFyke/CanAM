!> \file
!> \brief Interface routine to CLASSIC
!!
!! @author E. Chan
!
subroutine classic_interface(pa, hfsrol, hflrol, qfsrol, cdmrot,              &
                             qgrot, qgrow, cdhrow, cdmrow,                    &
                             fcrol, fgrol, fcsrol, fgsrol,                    &
                             sfctrow, sfctdrow, sfcqrow, sfcurow, sfcvrow, sfchrow,     &
                             znrol, hmfnrol, ilmorow, uerow,                  &
                             ulrow, vlrow, vmodl, gustrol, co2row, ch4row,    &
                             dlonrow, bsfrac, smfrac, gtrowl, snorowl, fnrol, &
                             vmodsbs, gtrowbs, ustarbs, cdml,                 &
                             fcanrow, lnz0row, tarow, qarow,                  & 
                             zrfmrow, zrfhrow, smltrol, presrow,              & 
                             radj, arearow, depbrow, zdmrow, zdhrow, zbldrow, &
                             vpdrow, tadprow, padrrow, rhoarow, rhsirow,      &
                             rpcprow, trpcrow, spcprow, tspcrow,              &
                             lfsdbrot, lfsfbrot, lfssbrot,                    &
                             isndrot, igdrrot,                                &
                             kstart, kount, gmt, delt, iday, il1, il2, jlat,  &
                             savebeg, saverad, save3hr,                       &
                             asvdrot, asidrot)
                             ! For gas-phase chemistry, not supported yet.
                             !vddprox, vdsfrox, switch_gas_chem)

  !****************************************************************************
  ! Interface to call CLASSIC:
  !   Canadian Land Surface Scheme Including Biogeochemical Cycles
  !   by setting and/or mapping CLASSIC variables to CanAM equivalents.
  !****************************************************************************
  !
  ! FLAG: gas-phase chemistry routine (vdep2) NOT called/supported yet ...
  !
  use agcm_types_mod,  only: phys_arrays_type, phys_options

  use psizes_19
  use phys_parm_defs,  only : ap_drngat
  use phys_consts,     only : pi, daylnt
  use hydcon,          only : rhow, rhoice, clhmlt
  !use chem_params_mod, only : nvdep
  !use vdep_mod,        only : vdep2

  use mainCore,           only : main_core_driver
  use classicParams,      only : rsmn, qa50, vpda, vpdb, psga, psgb, c_switch, &
                                 switch_lightning, switch_ctem_fire, switch_cffeps_plume
  use ctemStateVars,      only : veg_rot, veg_gat, ctem_tile_level, tracersType, &
                                 initRowVarsBioGeoChem, resetMosaicAccum
  use classStateVars,     only : class_gather, class_rowtile !, initRowVarsPhysics
  use landuseChange,      only : initializeLandCover
  use classGatherScatter, only : classGatherPrep
  use generalUtils,       only : findDaylength
  use ctemUtilities,      only : ctemInit

  implicit none
   
  real,    intent(in) :: delt    !< Timestep for atmospheric model \f$[seconds]\f$
  real,    intent(in) :: gmt     !< Real value of number of elapsed seconds in current day \f$[seconds]\f$
  integer, intent(in) :: iday    !< Julian calendar day of year \f$[day]\f$
  integer, intent(in) :: il1     !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2     !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: jlat
  integer, intent(in) :: kount   !< Current model timestep \f$[unitless]\f$

  integer, intent(in) :: kstart  !< Timestep at start of model job \f$[unitless]\f$
  real,    intent(in) :: save3hr !< Reciprocal of timestep interval to save 3-hour output \f$[unitless]\f$
  real,    intent(in) :: savebeg !< Reciprocal of timestep interval to save fields for coupling \f$[unitless]\f$
  real,    intent(in) :: saverad !< Reciprocal of timestep interval to save radiative transfer output \f$[unitless]\f$

  real, intent(in), dimension(ilg,im) :: asvdrot !<
  real, intent(in), dimension(ilg,im) :: asidrot !<

  !===========================================================================
  !     * arrays to support 4-band solar for land surface.
  !
  real, intent(in), dimension(ilg,im,nbs) :: lfsdbrot !<
  real, intent(in), dimension(ilg,im,nbs) :: lfsfbrot !<
  real, intent(in), dimension(ilg,im,nbs) :: lfssbrot !<
  !
  !===========================================================================
  !
  !     * atmospheric and grid-constant input variables.
  !
  real, intent(in), dimension(ilg) :: radj    !< Latitude \f$[radians]\f$
  real, intent(in), dimension(ilg) :: arearow !< Variable description\f$[units]\f$

  real, intent(in), dimension(ilg) :: zrfmrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: zrfhrow !< Variable description\f$[units]\f$

  real, intent(in), dimension(ilg) :: ulrow   !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: vlrow   !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: tarow   !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: qarow   !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: presrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: dlonrow !< Variable description\f$[units]\f$

  real, intent(in), dimension(ilg) :: vmodl   !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: gustrol !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: co2row  !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: ch4row  !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: depbrow !< Variable description\f$[units]\f$
  
  real, intent(in), dimension(ilg) :: zdmrow  !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: zdhrow  !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: zbldrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: vpdrow  !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: tadprow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: padrrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: rhoarow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: rhsirow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: rpcprow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: trpcrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: spcprow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: tspcrow !< Variable description\f$[units]\f$
  !
  !=============================================================================
  !
  type(phys_arrays_type), intent(inout) :: pa
  !
  real, intent(inout), dimension(ilg,im) :: cdmrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,im) :: qgrot  !< Variable description\f$[units]\f$
  !
  !     * land surface diagnostic variables.
  !
  real, intent(inout), dimension(ilg) :: cdhrow  !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cdmrow  !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: hfsrol  !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: hflrol  !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: qfsrol  !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: qgrow   !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: sfctrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: sfctdrow !< Diagnosed screen-level dew point temperature \f$[K]\f$
  real, intent(inout), dimension(ilg) :: sfcurow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: sfcvrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: sfcqrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: sfchrow !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg)   :: fcrol   !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg)   :: fgrol   !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg)   :: fgsrol  !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg)   :: fcsrol  !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg)   :: ilmorow !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg)   :: uerow   !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: hmfnrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: znrol   !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: smltrol !< Variable description\f$[units]\f$
  !
  !     * arrays used for other purposes in physics.
  !
  real, intent(out), dimension(ilg,icanp1)  :: fcanrow !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg,icanp1)  :: lnz0row !< Variable description\f$[units]\f$

  real, intent(out), dimension(ilg) :: bsfrac    !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: smfrac    !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: gtrowl  !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: snorowl !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: fnrol   !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: vmodsbs   !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: gtrowbs   !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: ustarbs   !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: cdml      !< Variable description\f$[units]\f$
  !
  integer, intent(inout), dimension(ilg,ntld,ignd) :: isndrot !< Variable description\f$[units]\f$
  integer, intent(inout), dimension(ilg,ntld) :: igdrrot      !< Variable description\f$[units]\f$

  !=============================================================================
  !
  real :: bsf
  real :: factadd
  real :: farea
  integer :: ilk
  integer :: jlk
  integer :: i
  integer :: ib
  integer :: j
  integer :: k
  integer :: l
  integer :: m
  integer :: nml
  real :: savectm
  real :: smf
  real :: vmodsbsk
  !

  real, dimension(ilg, ntld) :: fare_land !<
  real, dimension(ilgl) :: fracland !<
  real, dimension(ilgm) :: smltgat !<
  !
  ! FLAG: needed for vdep2 (as well as other variables)?
  !real, dimension(ilgm) :: frainc !<
  !real, dimension(ilgm) :: fsnowc !<
  !
  real :: fcolgat(ilgm)
  
  ! =================================================================================
  !     * CLASSIC local variables
  ! =================================================================================

  integer :: nday         !< number of short (physics) timesteps in one day. e.g., if physics timestep is 15 min this is 48.
  integer :: ncount       !< counter for daily averaging
  integer :: lastDOY      !< Initialized to 365 days, can be overwritten later is leap = true and it is a leap year.
  logical :: leapnow      !< Leap year flag.
  logical :: ctem_step
  integer :: N            !< timestep counter

  real, dimension(ilg,ntld) :: veg_mask

  integer, dimension(13), parameter :: day1_of_month = [1,32,60,91,121,152,182,213,244,274,305,335,366]
  integer :: month
  integer :: month1
  integer :: ndays_total
  integer :: ndays_in_month
  real    :: fraction_month

  ! CLASSIC state variables
  type(class_gather(ilgl, ignd, nbs))       :: clg
  type(class_rowtile(ilg, ntld, ignd, nbs)) :: clr
  type(veg_rot(ilg, ntld, ignd))            :: vrot
  type(veg_gat(ilgl, ignd))                 :: vgat
  type(tracersType(ilg, ntld, ignd, ilgl))  :: tracer
  type(ctem_tile_level(ilg, ignd))          :: ctem_tile

  ! =================================================================================

  bsfrac=0.     ; smfrac=0.     ; gtrowbs=0.    ; vmodsbs=0.
  ustarbs=0.    ; cdml=0.       ; ilmorow=0.    ; uerow=0.
  fcanrow=0.    ; lnz0row=0.
  fcrol=0.      ; fgrol=0.      ; fcsrol=0.     ; fgsrol=0.
  
  associate(ilmos => clg%ilmos, jlmos => clg%jlmos)

  do m=1, ntld
     do i=il1, il2
        fare_land(i,m) = pa%farerot(i,m)
     end do
  end do
  call classGatherPrep(ilmos,jlmos,fare_land,nml,1,ntld,ntld,ilg,ilgl,il1,il2)

  if (nml > 0) then 

    !> The CLASSIC timestep counter N is used in main_core_driver to execute code at N == 0.

    N = kount - kstart
  
    if ( kount == kstart ) then
      !> Initialize variables in preparation for the run
      call initRowVarsBioGeoChem(vrot, ilg, ntld, ignd)
!      call initRowVarsPhysics(clr,ntld,ilg,ignd,nbs) 
    end if
  
    !> The daily averaging counter NCOUNT is set to 1, and the total number of
    !! timesteps in the day NDAY is calculated as the number of seconds
    !! in a day (86400) divided by the timestep length DELT.
    !! For CanAM, it only matters when ncount == nday in main_core_driver so that CTEM
    !! runs at the end of a day. 
  
    nday = daylnt/nint(delt)

    ctem_step = (gmt == daylnt-delt)
    if (ctem_step) then
      ncount = nday
    else
      ncount = 1
    end if
  
    leapnow = .false.
    lastDOY = 365
  
    do k=1,nml
      if (pa%flndrow(ilmos(k)) > 0.) then
         fracland(k) = pa%farerot(ilmos(k),jlmos(k)) / pa%flndrow(ilmos(k))
      else
         fracland(k) = 0.
      end if
    end do
    ! FLAG: CLASS/CTEM sets prescribed wetland fractions to 0 and is gathered to wetfgat.
    !       CLASSIC offline reads in only a single value (for grid cell) and sets the gat version to the same value 
    !       for all tiles and then is scattered to the row version (2D - nlat,nmos).
    !       So wetfrot is passed in (set to 0 in getcteman2), but is not used for now.
    !       Instead, the equivalent gathered version for CLASSIC is set to -9999 here. Will need to revisit if input changes.
  
    vrot%wetfrac_pres = - 9999. !< If transientOBSWETF or fixedYearOBSWETF != -9999 this variable will be overwritten with
                                !! real wetland fractions. Otherwise the negative is used as a switch so the dynamic
                                !! wetland extent is used instead of the prescribed.
  
    ! =================================================================================
    ! Assign CLASSIC variables to equivalent CanAM variables.
    ! =================================================================================
  
    ! Variables set in this section are stored via derived types defined in modules, Although they are not used
    ! explicitly in this routine, they need to initialized before being used in other routines.

    do l=1,ican
       clr%rsmnrot(:,:,l) = rsmn(l)
       clr%qa50rot(:,:,l) = qa50(l)
       clr%vpdarot(:,:,l) = vpda(l)
       clr%vpdbrot(:,:,l) = vpdb(l)
       clr%psgarot(:,:,l) = psga(l)
       clr%psgbrot(:,:,l) = psgb(l)
    end do
  
    ! Not set in CLASSIC (or used due to typical setting of switches in job options).
    clr%paidrot = 1.0             !< real, dimension(ilg,ntld,ican) : 
    clr%hgtdrot = 1.0             !< real, dimension(ilg,ntld,ican) : 
    clr%acvdrot = 1.0             !< real, dimension(ilg,ntld,ican) : 
    clr%acidrot = 1.0             !< real, dimension(ilg,ntld,ican) : 
     
    clr%xslprot = 1.0             !< real, dimension(ilg,ntld) : 
    clr%grkfrot = 1.0             !< real, dimension(ilg,ntld) : 
    clr%wfsfrot = 1.0             !< real, dimension(ilg,ntld) : 
    clr%wfcirot = 1.0             !< real, dimension(ilg,ntld) : 
    clr%agvdrot = 1.0             !< real, dimension(ilg,ntld) : 
    clr%agidrot = 1.0             !< real, dimension(ilg,ntld) : 
    clr%zplgrot = 1.0             !< real, dimension(ilg,ntld) : 
    clr%zplsrot = 1.0             !< real, dimension(ilg,ntld) : 
  
    clr%dlonrow(il1:il2) = dlonrow(il1:il2)
    clr%dlatrow(il1:il2) = radj(il1:il2) * 180./pi
  
    do i = il1, il2
      clr%lonIndexRow(i) = i
      clr%latIndexRow(i) = jlat
    end do
    !> The grid-average height for the momentum diagnostic variables, ZDMROW, and for the
    !! energy diagnostic variables, ZDHROW, respectively.
    clr%zdmrow(il1:il2) = zdmrow(il1:il2)
    clr%zdhrow(il1:il2) = zdhrow(il1:il2)
  
    !> ZRFMROW and ZRFHROW, the reference heights at which the momentum variables (wind speed) and energy variables
    !! (temperature and specific humidity) are provided.  In a run using atmospheric model forcing data, these heights
    !! would vary by time step, but for offline, it is set up to use field data, ZRFMROW and ZRFHROW
    !! refer to the measurement height of these variables, which is fixed.
    clr%zrfmrow(il1:il2) = zrfmrow(il1:il2)
    clr%zrfhrow(il1:il2) = zrfhrow(il1:il2)
  
    !> ZBLDROW, the atmospheric blending height.  Technically this variable depends on the length scale of the
    !! patches of roughness elements on the land surface, but this is difficult to ascertain.  Usually it is assigned a value of 50 m.
    !! But note that for CanAM, it is set to 100m (and passed in from sfcproc_land).
    clr%zbldrow(il1:il2) = zbldrow(il1:il2)
  
    ! From psizes_19.
    clg%delz = delz
    clg%zbot = zbot

    ! NB: Variables dimensioned with "im" include tiles for land, lake, and ocean (in that order) whereas the equivalent ones in CLASSIC 
    !     are dimensioned "nmos", which is only for land and is the same as ntld. So we need to map the tiles that only contain land.
    !     E.g. For fsvrot(ilg,im), need to map fsvrot(:,1:ntld) to the equivalent CLASSIC variable clr%FSVHROW.
  
    clr%fsvhrow(il1:il2,:)   = pa%fsvrot(il1:il2,1:ntld)          !< real, dimension(:,:) : visible shortwave radiation incident on a horizontal surface \f$[w m^{-2} ]\f$
    clr%fsihrow(il1:il2,:)   = pa%fsirot(il1:il2,1:ntld)          !< real, dimension(:,:) : near infrared shortwave radiation incident on a horizontal surface \f$[w m^{-2} ]\f$
    clr%fdlrot(il1:il2,:)    = pa%fdlrot(il1:il2,1:ntld)          !< real, dimension(:,:) : downwelling longwave sky radiation \f$[w m^{-2} ]\f$
    clr%fsgrol(il1:il2,:)    = pa%fsgrot(il1:il2,1:ntld)          !< real, dimension(:,:) : total shortwave radiation absorbed by land surface \f$[w m^{-2} ]\f$
    clr%flgrol(il1:il2,:)    = pa%flgrot(il1:il2,1:ntld)          !< real, dimension(:,:) : total longwave radiation absorbed by land surface \f$[w m^{-2} ]\f$
    clr%fsdbrol(il1:il2,:,:) = lfsdbrot(il1:il2,1:ntld,:)         !< real, dimension(:,:,:) : direct solar radiation in each modelled wavelength band  [w m-2]
    clr%fsfbrol(il1:il2,:,:) = lfsfbrot(il1:il2,1:ntld,:)         !< real, dimension(:,:,:) : diffuse solar radiation in each modelled wavelength band  [w m-2]
    clr%fssbrol(il1:il2,:,:) = lfssbrot(il1:il2,1:ntld,:)         !< real, dimension(:,:,:) : total solar radiation in each modelled wavelength band  [w m-2]
  
    clr%cszrow(il1:il2)  = pa%cszrol(il1:il2)                     !< real, dimension(:) : cosine of solar zenith angle [ ] 
  
    clr%ulrow(il1:il2)   = ulrow(il1:il2)                         !< real, dimension(:) : 
    clr%vlrow(il1:il2)   = vlrow(il1:il2)                         !< real, dimension(:) : 
    clr%vmodrow(il1:il2) = vmodl(il1:il2)                         !< real, dimension(:) :
    clr%gustrol(il1:il2) = gustrol(il1:il2)                       !< real, dimension(:) : 
  
    clr%tarow(il1:il2)   = tarow(il1:il2)                         !< real, dimension(:) : 
    clr%qarow(il1:il2)   = qarow(il1:il2)                         !< real, dimension(:) : 
    clr%prerow(il1:il2)  = pa%pcprol(il1:il2)                     !< real, dimension(:) : total surface precipitation rate \f$[kg m^{-2} s^{-1} ]\f$ 
    clr%presrow(il1:il2) = presrow(il1:il2)                       !< real, dimension(:) : 
    clr%radjrow(il1:il2) = radj(il1:il2)                          !< real, dimension(:) : latitude of grid cell (positive north of equator) [rad] 
    
    ! FLAG: "classi" is called in "surface", with outputs passed into sfcproc_land and into this routine.
    !       It is the older version of "atmosphericVarsCalc", but the only difference is the computation of the saturated vapor pressure. 
    !       Note that some of the outputs are also passed into lakes/ocean routines, which is why it is called in "surface".
    !
    !       For now, and for consistency, continue to use "classi" in "surface" and pass in the "classi" outputs. 
    !       Note that "atmosphericVarsCalc" is called in "main_core_driver". This means that ipcp is set to 4 in "surface", 
    !       so the ipcp switch that is read in from CLASSIC_PARM namelist is not actually used. 
    !
    !       Consider: Using "phys_options%agcm_classic" to switch between the two routines in "surface" until "class_ctem" is no longer needed.
  
    clr%vpdrow(il1:il2)  = vpdrow(il1:il2)                        !< real, dimension(:) : 
    clr%tadprow(il1:il2) = tadprow(il1:il2)                       !< real, dimension(:) : 
    clr%padrrow(il1:il2) = padrrow(il1:il2)                       !< real, dimension(:) : 
    clr%rhoarow(il1:il2) = rhoarow(il1:il2)                       !< real, dimension(:) : 
    clr%rhsirow(il1:il2) = rhsirow(il1:il2)                       !< real, dimension(:) : 
    clr%rpcprow(il1:il2) = rpcprow(il1:il2)                       !< real, dimension(:) :
    clr%trpcrow(il1:il2) = trpcrow(il1:il2)                       !< real, dimension(:) : 
    clr%spcprow(il1:il2) = spcprow(il1:il2)                       !< real, dimension(:) :
    clr%tspcrow(il1:il2) = tspcrow(il1:il2)                       !< real, dimension(:) : 
    
    clr%fclorow(il1:il2) = pa%cldarol(il1:il2)                    !< real, dimension(:) : 
    clr%depbrow(il1:il2) = depbrow   (il1:il2)                    !< real, dimension(:) : 
    ! FLAG: CLASSIC does not have a tiled verson of bcsn.
    !       So just set it to the first land tile of bcsnrot.
    clr%bcsnrow(il1:il2) = pa%bcsnrot(il1:il2,1)                  !< real, dimension(:,:) : 

    clr%albsrot(il1:il2,1:ntld) = pa%anrot(il1:il2,1:ntld)        !< real, dimension(:,:) : 
    clr%cmairot = pa%mvrot                                        !< real, dimension(:,:) : 
    clr%grorot  = pa%ttrot                                        !< real, dimension(:,:) : 
    clr%qacrot  = pa%qavrot                                       !< real, dimension(:,:) : 
    clr%rcanrot = pa%wvlrot                                       !< real, dimension(:,:) : 
    clr%rhosrot(il1:il2,1:ntld) = pa%rhonrot(il1:il2,1:ntld)      !< real, dimension(:,:) : 
    clr%scanrot = pa%wvfrot                                       !< real, dimension(:,:) : 
    clr%snorot(il1:il2,1:ntld)  = pa%snorot(il1:il2,1:ntld)       !< real, dimension(:,:) : 
    clr%maxsnorot(il1:il2,1:ntld)  = pa%smmxrot(il1:il2,1:ntld)     !< real, dimension(:,:) :
    clr%tacrot  = pa%tavrot                                       !< real, dimension(:,:) : 
    clr%tbasrot = pa%tbasrot                                      !< real, dimension(:,:) : 
    clr%tcanrot = pa%tvrot                                        !< real, dimension(:,:) : 
    clr%tpndrot = pa%tpndrot                                      !< real, dimension(:,:) : 
    clr%tsnorot(il1:il2,1:ntld) = pa%tnrot(il1:il2,1:ntld)        !< real, dimension(:,:) : 
    clr%wsnorot(il1:il2,1:ntld) = pa%wsnorot(il1:il2,1:ntld)      !< real, dimension(:,:) : 
    clr%zpndrot = pa%zpndrot                                      !< real, dimension(:,:) : 
    clr%refrot(il1:il2,1:ntld)  = pa%refrot(il1:il2,1:ntld)       !< real, dimension(:,:) : snow grain size (for isnoalb=1 option)  [m] 
    clr%asidrot(il1:il2,1:ntld) = asidrot(il1:il2,1:ntld)         !< real, dimension(:,:) : 
    clr%asvdrot(il1:il2,1:ntld) = asvdrot(il1:il2,1:ntld)         !< real, dimension(:,:) : 
  
    ! Although drnrot is passed in, it isn't used. In class_ctem, drnrot is gathered
    ! to drngat but overwritten with ap_drngat (set in PHYS_PARM). 
    ! Here, drnrot is set to ap_drngat so that it will be gathered correctly by CLASSIC.
    clr%drnrot  = 1.0 !ap_drngat                                 !< real, dimension(:,:) :
  
    clr%farerot(il1:il2,1:ntld)  = pa%farerot(il1:il2,1:ntld)    !< real, dimension(:,:) : fractional coverage of mosaic tile on modelled area 
  
    clr%cdmrot(il1:il2,1:ntld)   = cdmrot(il1:il2,1:ntld)        !< real, dimension(:,:) : 
    clr%fsnorot(il1:il2,1:ntld)  = pa%fnrot(il1:il2,1:ntld)      !< real, dimension(:,:) : 
    clr%gtrot(il1:il2,1:ntld)    = pa%gtrot(il1:il2,1:ntld)      !< real, dimension(:,:) : diagnosed effective surface black-body temperature [k] 
    clr%qgrot(il1:il2,1:ntld)    = qgrot(il1:il2,1:ntld)         !< real, dimension(:,:) : 
  
    ! FLAG: To do - tgrot needs to be r8, even when code is compiled for 32-bit.
    !               This should be OK for now but needs to be done when running with deep soil layers (e.g. for permafrost).
    clr%TBARROT(il1:il2,1:ntld,:) = pa%tgrot(il1:il2,1:ntld,:)   !< real(r8), dimension(:,:,:) : 
    clr%thicrot = pa%thicrot                                     !< real, dimension(:,:,:) : 
    clr%thlqrot = pa%thlqrot                                     !< real, dimension(:,:,:) : 

    clr%sandrot = pa%sandrot                                     !< real, dimension(:,:,:) : percentage sand content of soil 
    clr%clayrot = pa%clayrot                                     !< real, dimension(:,:,:) : percentage clay content of soil 
    clr%orgmrot = pa%orgmrot                                     !< real, dimension(:,:,:) : percentage organic matter content of soil
    clr%socirot  = pa%socirot                                    !< real, dimension(:,:) : 
    clr%sdeprot(il1:il2,:)  = max(pa%dpthrot(il1:il2,:), 0.0)    !< real, dimension(:,:) : depth to bedrock in the soil profile 

    clr%cmasrot = pa%cmasrot                                     !< real, dimension(:,:,:) : 
    clr%pamnrot = pa%lamnrot                                     !< real, dimension(:,:,:) : 
    clr%pamxrot = pa%lamxrot                                     !< real, dimension(:,:,:) : 
    clr%rootrot = pa%rootrot                                     !< real, dimension(:,:,:) : 
    clr%alicrot = pa%alicrot                                     !< real, dimension(:,:,:) : 
    clr%alvcrot = pa%alvcrot                                     !< real, dimension(:,:,:) : 
    clr%lnz0rot = pa%lnz0rot                                     !< real, dimension(:,:,:) : 
    clr%tsfsrot = pa%tsfsrot                                     !< real, dimension(:,:,:) : 
  
    ! Convert arearow in m2 to km2.
    vrot%grclarearow(il1:il2)  = arearow(il1:il2) * 1.0e-06      !< real, dimension(:) : 
  
    vrot%lfstatus(il1:il2,:,:) = nint(pa%leafsrot(il1:il2,:,:))  !< integer, dimension(:,:,:) : 
    vrot%pandays(il1:il2,:,:)  = nint(pa%posphrot(il1:il2,:,:))  !< integer, dimension(:,:,:) : 
    vrot%bleafmas = pa%bleafcrot                      !< real, dimension(:,:,:) :
  
    vrot%zolnc    = pa%zolncrot                       !< real, dimension(:,:,:) : 
    vrot%ailc     = pa%ailcrot                        !< real, dimension(:,:,:) : 
    vrot%ailcg    = pa%ailcgrot                       !< real, dimension(:,:,:) : 
    vrot%ailcb    = pa%ailcbrot                       !< real, dimension(:,:,:) :

    vrot%co2i1cg  = pa%co2cg1rot                      !< real, dimension(:,:,:) : 
    vrot%co2i1cs  = pa%co2cs1rot                      !< real, dimension(:,:,:) : 
    vrot%co2i2cg  = pa%co2cg2rot                      !< real, dimension(:,:,:) : 
    vrot%co2i2cs  = pa%co2cs2rot                      !< real, dimension(:,:,:) : 
  
    vrot%grwtheff = pa%growtrot                       !< real, dimension(:,:,:) : 
    vrot%lystmmas = pa%lastsrot                       !< real, dimension(:,:,:) : 
    vrot%lyrotmas = pa%lastrrot                       !< real, dimension(:,:,:) :    
  
    vrot%tymaxlai = pa%thisylrot                      !< real, dimension(:,:,:) : 
    vrot%stmhrlos = pa%stemhrot                       !< real, dimension(:,:,:) : 
   
    vrot%rmatc    = pa%rmatcrot                       !< real, dimension(:,:,:,:) : 
    vrot%rmatctem = pa%rtctmrot                       !< real, dimension(:,:,:,:) : 
   
    vrot%bmasveg  = pa%bmasvrot                       !< real, dimension(:,:,:) : 
    vrot%cmasvegc = pa%cmascrot                       !< real, dimension(:,:,:) : 
    vrot%veghght  = pa%veghrot                        !< real, dimension(:,:,:) : 
    vrot%rootdpth = pa%rootdrot                       !< real, dimension(:,:,:) : 
   
    ! wetfrot is not used ...
    !vrot%wetfrac_pres = pa%wetfrot                   !< real, dimension(:,:) : 
    vrot%slopefrac    = pa%wetsrot                    !< real, dimension(:,:,:) : 
   
    vrot%rothrlos = pa%roothrot                       !< real, dimension(:,:,:) : 
   
    vrot%alvsctm(il1:il2,:,:) = pa%calvcrot(il1:il2,:,:)          !< real, dimension(:,:,:) : 
    vrot%paic   (il1:il2,:,:) = pa%paicrot (il1:il2,:,:)          !< real, dimension(:,:,:) : 
    vrot%slaic  (il1:il2,:,:) = pa%slaicrot(il1:il2,:,:)          !< real, dimension(:,:,:) : 
    vrot%alirctm(il1:il2,:,:) = pa%calicrot(il1:il2,:,:)          !< real, dimension(:,:,:) :

    vrot%cfluxcg(il1:il2,:)   = pa%cfluxcgrot(il1:il2,:)          !< real, dimension(:,:) : 
    vrot%cfluxcs(il1:il2,:)   = pa%cfluxcsrot(il1:il2,:)          !< real, dimension(:,:) : 
   
    ! New input variables for CLASSIC.
    ! FLAG: Should isolate variables needed for Ncycle into if-block.
  
    clr%maxAnnualActLyrROT = pa%maxAnnActLyrrot       !< real, dimension(:,:) : Active layer depth maximum over the e-folding period specified by parameter eftime (m). 
    vrot%bnf_ant           = pa%bnf_antrot            !< real, dimension(:,:) :
    vrot%bnf_nat           = pa%bnf_natrot            !< real, dimension(:,:) :
    vrot%gleafmas_ns       = pa%gleafmas_nsrot        !< real, dimension(:,:,:) :
    vrot%gleafmas_s        = pa%gleafmas_srot         !< real, dimension(:,:,:) : 
    vrot%litrmsmoss        = pa%litrmsmossrot         !< real, dimension(:,:) : 
    vrot%litrmass          = pa%litrmassrot           !< real, dimension(:,:,:,:) : 
    vrot%Cmossmas          = pa%Cmossmasrot           !< real, dimension(:,:) : 
    vrot%peatSoilC         = pa%peatSoilCrot          !< real, dimension(:,:) : 
    vrot%rootmass_ns       = pa%rootmass_nsrot        !< real, dimension(:,:,:) :! 
    vrot%rootmass_s        = pa%rootmass_srot         !< real, dimension(:,:,:) :
    vrot%soilcmas          = pa%soilcmasrot           !< real, dimension(:,:,:,:) : 
    vrot%stemmass_ns       = pa%stemmass_nsrot        !< real, dimension(:,:,:) :
    vrot%stemmass_s        = pa%stemmass_srot         !< real, dimension(:,:,:) :
    vrot%dmoss             = pa%dmossrot              !< real, dimension(:,:) : 
    vrot%colddays_harvest (il1:il2,:) = nint(pa%colddays_harvrot(il1:il2,:))!< integer, dimension(:,:) :
    vrot%colddays_leaffall(il1:il2,:) = nint(pa%colddays_lfalrot(il1:il2,:))!< integer, dimension(:,:) :
    vrot%flhrloss_ns       = pa%flhrloss_nsrot        !< real, dimension(:,:,:) :
    vrot%flhrloss_s        = pa%flhrloss_srot         !< real, dimension(:,:,:) :
    vrot%lygleafmasmax     = pa%lygleafmasmaxrot      !< real, dimension(:,:,:) :
    vrot%lyrootmassmax     = pa%lyrootmassmaxrot      !< real, dimension(:,:,:) :
    vrot%lystemmassmax     = pa%lystemmassmaxrot      !< real, dimension(:,:,:) :
    vrot%nbleafmas         = pa%nbleafmasrot          !< real, dimension(:,:,:) :
    vrot%ngleafmas_ns      = pa%ngleafmas_nsrot       !< real, dimension(:,:,:) :
    vrot%ngleafmas_s       = pa%ngleafmas_srot        !< real, dimension(:,:,:) :
    vrot%nlitrmass         = pa%nlitrmassrot          !< real, dimension(:,:,:) :
    vrot%nh4_mass(il1:il2,:,:) = pa%nh4_massrot(il1:il2,:,:)   !< real, dimension(:,:,:) 
    vrot%no3_mass(il1:il2,:,:) = pa%no3_massrot(il1:il2,:,:)   !< real, dimension(:,:,:)
    vrot%nrootmass_ns      = pa%nrootmass_nsrot       !< real, dimension(:,:,:) :! 
    vrot%nrootmass_s       = pa%nrootmass_srot        !< real, dimension(:,:,:) :
    vrot%soilnmas          = pa%soilnmasrot           !< real, dimension(:,:,:) :
    vrot%nstemmass_ns      = pa%nstemmass_nsrot       !< real, dimension(:,:,:) :
    vrot%nstemmass_s       = pa%nstemmass_srot        !< real, dimension(:,:,:) :
    if (c_switch%PFTCompetition) then
       vrot%anndefct          = pa%anndefctrow           !< real, dimension(:) :
       vrot%annpcp            = pa%annpcprow             !< real, dimension(:) :
       vrot%aridity           = pa%aridityrow            !< real, dimension(:) :
       vrot%annsrpls          = pa%annsrplsrow           !< real, dimension(:) :
       vrot%defctmon          = pa%defctmonrow           !< real, dimension(:) :
       vrot%dry_season_length = pa%dryseason_lenrow      !< real, dimension(:) :
       vrot%gdd5              = pa%gdd5row               !< real, dimension(:) :
       vrot%srplsmon          = pa%srplsmonrow           !< real, dimension(:) :
       vrot%tcoldm            = pa%tcoldmrow             !< real, dimension(:) :
       vrot%twarmm            = pa%twarmmrow             !< real, dimension(:) :
    else
       vrot%anndefct          = 0.0
       vrot%annpcp            = 0.0
       vrot%aridity           = 0.0
       vrot%annsrpls          = 0.0
       vrot%defctmon          = 0.0
       vrot%dry_season_length = 0.0
       vrot%gdd5              = 0.0
       vrot%srplsmon          = 0.0
       vrot%tcoldm            = 0.0
       vrot%twarmm            = 0.0
    end if
    ! Set ipeatland to "0" for online CLASSIC
!    vrot%ipeatland(il1:il2,:) = nint(pa%ipeatlandrot(il1:il2,:))    !< integer, dimension(:,:) :
    vrot%ipeatland(il1:il2,:) = 0
    vrot%peatdep = 0.0
    vrot%peatSoilC = 0.0
  
    tracer%BLeafMassrot    = pa%tracBLeafMassrot      !< real, dimension(:,:,:) :   Tracer mass in the brown leaf pool for each of the CTEM pfts, \f$kg c/m^2\f$
    tracer%GLeafMassrot    = pa%tracGLeafMassrot      !< real, dimension(:,:,:) :   Tracer mass in the green leaf pool for each of the CTEM pfts, \f$kg c/m^2\f$
    tracer%LitrMassrot     = pa%tracLitrMassrot       !< real, dimension(:,:,:,:) : Tracer mass in the litter pool for each of the CTEM pfts + bareground and LUC products, \f$kg c/m^2\f$
    tracer%MossLitrMassrot = pa%tracMosLtrMasrot      !< real, dimension(:,:) :     Tracer mass in moss litter, \f$kg C/m^2\f$
    tracer%MossCMassrot    = pa%tracMossCMassrot      !< real, dimension(:,:) :     Tracer mass in moss biomass, \f$kg C/m^2\f$
    tracer%RootMassrot     = pa%tracRootMassrot       !< real, dimension(:,:,:) :   Tracer mass in the roots for each of the CTEM pfts, \f$kg c/m^2\f$
    tracer%SoilCMassrot    = pa%tracSoilCMassrot      !< real, dimension(:,:,:,:) : Tracer mass in the soil carbon pool for each of the CTEM pfts + bareground and LUC products, \f$kg c/m^2\f$
    tracer%StemMassrot     = pa%tracStemMassrot       !< real, dimension(:,:,:) :   Tracer mass in the stem for each of the CTEM pfts, \f$kg c/m^2\f$

    ! The following sums are normally done in modelStateDrivers, which is only called when running CLASSIC offline.

    vrot%gleafmas(il1:il2,:,:) = vrot%gleafmas_ns(il1:il2,:,:) + vrot%gleafmas_s(il1:il2,:,:)
    vrot%stemmass(il1:il2,:,:) = vrot%stemmass_ns(il1:il2,:,:) + vrot%stemmass_s(il1:il2,:,:)
    vrot%rootmass(il1:il2,:,:) = vrot%rootmass_ns(il1:il2,:,:) + vrot%rootmass_s(il1:il2,:,:)
    vrot%flhrloss(il1:il2,:,:) = vrot%flhrloss_ns(il1:il2,:,:) + vrot%flhrloss_s(il1:il2,:,:)

    !if (c_switch%Ncycle_on) then
    ! Remove the  "Ncycle_on" conditional for now, since the related *_ns and *_s fields are
    ! already been read from restart, and also these fields are used in CTEM without the 
    ! "Ncycle_on" conditional.
      vrot%ngleafmas(il1:il2,:,:) = vrot%ngleafmas_ns(il1:il2,:,:) + vrot%ngleafmas_s(il1:il2,:,:)
      vrot%nstemmass(il1:il2,:,:) = vrot%nstemmass_ns(il1:il2,:,:) + vrot%nstemmass_s(il1:il2,:,:)
      vrot%nrootmass(il1:il2,:,:) = vrot%nrootmass_ns(il1:il2,:,:) + vrot%nrootmass_s(il1:il2,:,:)
    !end if

    ! NB: Lightning is read in as monthly fields whereas CLASSIC expects daily input,
    !     Also, only the gathered version is available in CLASSIC offline.
    !     Do the gather operation and the interpolation to daily here. 

    ndays_total = 1

    do i=1,12
      ndays_in_month  = day1_of_month(i+1) - day1_of_month(i)
      if (iday >= day1_of_month(i) .and. iday < day1_of_month(i+1)) then
        month=i
        exit
      end if
      ndays_total = ndays_total + ndays_in_month
    end do

    if (month == 12) then
      month1=1
    else
      month1=month+1
    end if

    fraction_month = float(iday - ndays_total) / float(ndays_in_month)

    do k=1,nml
      ilk = ilmos(k)
      vgat%lightng(k) = (1-fraction_month)*pa%lightrow(ilk,month) + fraction_month*pa%lightrow(ilk,month1)
    end do

    !< Here we read in soil ph for classic if N cycle is active
    if (c_switch%Ncycle_on) then
      if (kount == kstart) then
        !> check over soil ph
        do i = il1,il2
           if (pa%soilpHrow(i) < 4.0 .or. pa%soilpHrow(i) > 8.5) then
              write(6,*)'warning: soil ph=',pa%soilpHrow(i),' and is outside normal range at i=',i,' setting to 6.3'
              pa%soilpHrow(i) = 6.3
           end if
        end do
      end if

      do m=1,ntld
        vrot%soilpH  (il1:il2,m) = pa%soilpHrow(il1:il2)
        vrot%nfertil (il1:il2,m) = pa%nferrow(il1:il2) !< nitrogen fertilizer \f$(g N m^{-2} cropland yr^{-1}\f$
        vrot%ndeposit(il1:il2,m) = pa%ndeprow(il1:il2) !< nitrogen deposition \f$(g N m^{-2} yr^{-1}\f$
        vrot%redcoeff_vcmax(il1:il2,m,:) = pa%redcoeff_vcmaxrow(il1:il2,m,:)
      end do
    else
      vrot%soilpH  (:, :) = 0.0
      vrot%nfertil (:, :) = 0.0
      vrot%ndeposit(:, :) = 0.0
      vrot%redcoeff_vcmax(:, :, :) = 0.0
    end if

    !-----------------------------------------------------------------------

    clr%z0orrow = 0.   !< real, dimension(ilg) : Orographic roughness length \f$[m]\f$
    clr%zsnlrot = 0.10 !< real, dimension(ilg,ntld) : Limiting snow depth \f$[m]\f$ 
    clr%ggeorow = 0.   !< real, dimension(ilg) : Geothermal heat flux \f$[W/m2]\f$

    ! Tiled versions are required by CLASSIC.
    do m=1,ntld
      vrot%popdin (il1:il2,m) = pa%popdrow(il1:il2)  !< population density \f$(people / km^2)\f$
      vrot%co2conc(il1:il2,m) = co2row(il1:il2)      !< atmospheric CO2 concentration in ppm
      clr%stddevTopographyrot(il1:il2,m) = pa%envrow(il1:il2) !< standard deviation of subgrid topography
    end do

    ! Fraction of diffused radiation
    ! * find xdiffus that is used in the two-leaf photosynthesis
    ! * model based on diffused and total radiation.

    do m = 1, ntld
      do i = il1, il2
         factadd = pa%fsvrot(i,m) + pa%fsirot(i,m)
         if (factadd > 0.0) then
            clr%xdiffus(i,m) = pa%fsfrot(i,m) / factadd
         else
            clr%xdiffus(i,m) = 0.0
         end if
      end do
    end do

    ! * define surface emissivity over land.
    ! * this will be upgraded later !! !
    clg%emisgat=1.

    ! Find the daylength of this day. 
    do i=il1,il2
      vrot%dayl(i) = findDaylength(real(iday), radj(i))
      
    ! Since (or rather because) dayl_max is currently not defined on the phys_arrays structure,
    ! find the maximum daylength at this location for day 172 = June 21st - summer solstice.
      if (clr%radjrow(i) > 0.) then
        vrot%dayl_max(i) = findDaylength(172.0, radj(i)) ! following rest of code, radjrow is always given index of 1 offline.
      else ! S. Hemi so do N.Hemi winter solstice Dec 21
        vrot%dayl_max(i) = findDaylength(355.0, radj(i)) ! following rest of code, radjrow is always given index of 1 offline.
      end if
    end do

    ! Note: Input PFT fractions are now yearly instead of monthly.

    if ( kount == kstart ) then
      !Ensure in the first time step, fn > 0. where sno > 0. in the restart file
      where (clr%snorot(il1:il2,1:ntld) > 0.0 .and. &
             clr%fsnorot(il1:il2,1:ntld) < 1.E-5) &
        clr%fsnorot(il1:il2,1:ntld) = max(0., min(1., &
                                          tanh(0.1 * clr%snorot(il1:il2,1:ntld) / delt)))

      ! Ensure that all PFT fractions are zero for surface rock/glacier.
      veg_mask = 1.0
      where(pa%sandrot(il1:il2,:,1) < -2.5) veg_mask(il1:il2,:) = 0.0
      do i = 1,ictem
        pa%prefracrot(il1:il2,:,i) = pa%prefracrot(il1:il2,:,i) * veg_mask(il1:il2,:)
        pa%newfracrot(il1:il2,:,i) = pa%newfracrot(il1:il2,:,i) * veg_mask(il1:il2,:)
      end do
      vrot%fcancmx  = pa%prefracrot
      call initializeLandCover(vrot, clr, il1, il2)

      call ctemInit(clr, vrot, il2, ntld)
      call resetMosaicAccum(vgat, ctem_tile, ilg, ignd)
      !
      !> Assign soil thermal and hydraulic properties on the basis of the
      !! textural information read in for each of the soil layers.
      call soilProperties(pa%porgrot, pa%thrrot, pa%thmrot, pa%birot, pa%psisrot, & 
                          pa%grksrot, pa%thrarot, pa%hcpsrot, pa%tcsrot, pa%thfcrot, &
                          pa%thlwrot, pa%psiwrot, pa%dlzwrot, pa%zbtwrot, &
                          pa%algwvrot, pa%algwnrot, pa%algdvrot, pa%algdnrot, &
                          clr%sandrot, clr%clayrot, clr%orgmrot, clr%socirot,  &
                          clg%delz, clg%zbot, clr%sdeprot, isndrot, igdrrot, &
                          ilg, ntld, il1, il2, ntld, ignd, vrot%ipeatland, &
                          c_switch%KsatScalaron,pa%porfrot)
                          
      pa%nppvegrot(il1:il2,1:ntld,1:ictem) = 0.0 

      where(isndrot == -3) clr%thlqrot = 0.0

      clr%actLyrThisYrROT(il1:il2,1:ntld) = 0.0
      !
    else
      clr%fcanrot  = pa%fcanmxrot                  !< real, dimension(:,:,:) :
      vrot%fcancmx = pa%fcancrot                   !< real, dimension(:,:,:) :
      vrot%pdd(il1:il2, :) = pa%pddrow(il1:il2, :) !< real, dimension(:) :
      clr%actLyrThisYrROT(il1:il2, :) = pa%actLyrThisYrROT(il1:il2, :)

       vrot%slai     = pa%slairot                        !< real, dimension(:,:,:) :
       vrot%vgbiomas = pa%cvegrot                        !< real, dimension(:,:) :
       vrot%gavglai  = pa%clairot
       vrot%gavgltms = pa%cdebrot                        !< real, dimension(:,:) :
       vrot%gavgscms = pa%chumrot                        !< real, dimension(:,:) :
       vrot%lmaxt    = pa%lmaxtrow                       !< real, dimension(:,:) :
       vrot%smaxt    = pa%smaxtrow                       !< real, dimension(:,:) :
       vrot%rmaxt    = pa%rmaxtrow                       !< real, dimension(:,:) :

       ! Gather accumulated variables for CTEM. FLAG: these are not done in CLASSIC.
       ! FLAG: see equivalent scatter section below for old/new variables.
       do k=1,nml
         ilk = ilmos(k)
         jlk = jlmos(k)
         vgat%fsinacc_gat(k)          = pa%fsinacc(ilk,jlk)
         vgat%flinacc_gat(k)          = pa%flinacc(ilk,jlk)
         vgat%flutacc_gat(k)          = pa%flutacc(ilk,jlk)
         vgat%altotcount_ctm(k)       = nint(pa%altotcount(ilk,jlk))
         vgat%altotacc_gat(k)         = pa%altotacc(ilk,jlk)
         vgat%preacc_gat(k)           = pa%preacc(ilk,jlk)

         ctem_tile%vvaccgat_t(k)      = pa%vvacc(ilk,jlk)
         ctem_tile%uvaccgat_t(k)      = pa%uvacc(ilk,jlk)
         ctem_tile%taaccgat_t(k)      = pa%tartl(ilk,jlk)
         ctem_tile%fsnowacc_t(k)      = pa%fsnowrtl(ilk,jlk)
         ctem_tile%cflux_gaacc_t(k)   = pa%cflux_gaacc(ilk,jlk)
         ctem_tile%ustarbs_gaacc_t(k) = pa%ustarbs_gaacc(ilk,jlk)
         ctem_tile%rofbacc_t(k)       = pa%rofbacc(ilk,jlk)

         ! Peatland related.
         ctem_tile%anmossac_t(k)      = pa%anmossac(ilk,jlk)
         ctem_tile%rmlmossac_t(k)     = pa%rmlmossac(ilk,jlk)
         ctem_tile%gppmossac_t(k)     = pa%gppmossac(ilk,jlk)
       end do
       do l=1,ictem
         do k=1,nml
           ilk = ilmos(k)
           jlk = jlmos(k)
           ctem_tile%ancgvgac_t(k,l)  = pa%ancgvgac(ilk,jlk,l)
           ctem_tile%rmlcgvga_t(k,l)  = pa%rmlcgvga(ilk,jlk,l)
         end do
       end do

       do l=1,ignd
         do k=1,nml
           ilk = ilmos(k)
           jlk = jlmos(k)
           ctem_tile%thliqacc_t(k,l)   = pa%thliqacc(ilk,jlk,l)
           ctem_tile%thiceacc_t(k,l)   = pa%thiceacc(ilk,jlk,l)
           ctem_tile%tbaraccgat_t(k,l) = pa%tbarrtl(ilk,jlk,l)
           ctem_tile%qfcacc_t(k,l)     = pa%qfcacc(ilk,jlk,l)
         end do
       end do
    end if

    vrot%pfcancmx = pa%prefracrot                      !< real, dimension(:,:,:) :
    vrot%nfcancmx = pa%newfracrot                      !< real, dimension(:,:,:) :
    !
    clr%thprot   = pa%porgrot    
    clr%thporfrot   = pa%porfrot  
    clr%thrrot   = pa%thrrot    
    clr%thmrot   = pa%thmrot    
    clr%birot    = pa%birot      
    clr%psisrot  = pa%psisrot  
    clr%grksrot  = pa%grksrot  
    clr%thrarot  = pa%thrarot  
    clr%hcpsrot  = pa%hcpsrot  
    clr%tcsrot   = pa%tcsrot    
    clr%thfcrot  = pa%thfcrot  
    clr%thlwrot  = pa%thlwrot  
    clr%psiwrot  = pa%psiwrot  
    clr%dlzwrot  = pa%dlzwrot  
    clr%zbtwrot  = pa%zbtwrot  
    clr%algwvrot = pa%algwvrot
    clr%algwnrot = pa%algwnrot
    clr%algdvrot = pa%algdvrot
    clr%algdnrot = pa%algdnrot
    clr%isndrot(il1:il2, :, :) = isndrot(il1:il2, :, :)
    clr%igdrrot(il1:il2, :)    = igdrrot(il1:il2, :)

    ! Set atmospheric trace gas concentrations
    ! NOTE: ! [CW] central code doesn't have the *1e6
    do k = 1, ntld
       vrot%ch4conc(il1:il2, k) = ch4row(il1:il2) * 1e6
    end do

    ! For using online lightning:
    if(switch_lightning) then
       vrot%elcgrow = pa%elcgrow
    else
       vrot%elcgrow = 0.0
    end if    
  
    if (ncount == nday) then
       vrot%nppveg(il1:il2,1:ntld,:) = pa%nppvegrot(il1:il2,1:ntld,:)
    end if
    !***********************************************************************
    ! * Call CLASSIC.
    !***********************************************************************
  
    call main_core_driver(clg, clr, vrot, vgat, ctem_tile, tracer, &
                          il2,nml,nday,ncount,iday,lastDOY,leapnow,N) 

    ! =================================================================================
    ! Assign CanAM variables to equivalent CLASSIC variables.
    ! =================================================================================
  
    ! Variables passed back out from CLASS.
  
    pa%fcanmxrot = clr%fcanrot
    pa%tgrot(il1:il2,1:ntld,:) = clr%TBARROT(il1:il2,1:ntld,:) 
    pa%thlqrot = clr%thlqrot 
    pa%thicrot = clr%thicrot 
    pa%tsfsrot = clr%tsfsrot 
    pa%tpndrot = clr%tpndrot 
    pa%zpndrot = clr%zpndrot 
    pa%tbasrot = clr%tbasrot 
    pa%tvrot   = clr%tcanrot 
    pa%wvlrot  = clr%rcanrot 
    pa%wvfrot  = clr%scanrot 
    pa%ttrot   = clr%grorot  
    pa%mvrot   = clr%cmairot 
    pa%tavrot  = clr%tacrot  
    pa%qavrot  = clr%qacrot 

    pa%anrot(il1:il2,1:ntld)   = clr%albsrot(il1:il2,1:ntld) 
    pa%tnrot(il1:il2,1:ntld)   = clr%tsnorot(il1:il2,1:ntld) 
    pa%rhonrot(il1:il2,1:ntld) = clr%rhosrot(il1:il2,1:ntld) 
    pa%snorot(il1:il2,1:ntld)  = clr%snorot (il1:il2,1:ntld) 
    pa%smmxrot(il1:il2,1:ntld) = clr%maxsnorot(il1:il2,1:ntld)
    pa%gtrot(il1:il2,1:ntld)   = clr%gtrot  (il1:il2,1:ntld)
    pa%wsnorot(il1:il2,1:ntld) = clr%wsnorot(il1:il2,1:ntld) 
    pa%refrot(il1:il2,1:ntld)  = clr%refrot (il1:il2,1:ntld) 

    ! CLASSIC does not have a tiled version of bcsn.
    do m=1,ntld
      pa%bcsnrot(il1:il2,m) = clr%bcsnrow(il1:il2)
    end do

    cdmrot(il1:il2,1:ntld)     = clr%cdmrot (il1:il2,1:ntld)  
    qgrot(il1:il2,1:ntld)      = clr%qgrot  (il1:il2,1:ntld)  
    pa%hfsrot(il1:il2,1:ntld)  = clr%hfsrot (il1:il2,1:ntld)  
    pa%qfsrot(il1:il2,1:ntld)  = clr%qfsrot (il1:il2,1:ntld)  
    pa%hflrot(il1:il2,1:ntld)  = clr%qevprot (il1:il2,1:ntld)
    pa%fnrot(il1:il2,1:ntld)   = clr%fsnorot(il1:il2,1:ntld)
    pa%actLyrThisYrROT(il1:il2,:) = clr%actLyrThisYrROT(il1:il2, :)
    do k=1,nml
       ilk = ilmos(k)
       jlk = jlmos(k)
       pa%emisrot(ilk,jlk) = clg%emisgat(k)
    end do

    ! Variables scattered out from CTEM.
  
    pa%rmatcrot   = vrot%rmatc 
    pa%rtctmrot   = vrot%rmatctem 
    pa%ailcrot    = vrot%ailc     
    pa%paicrot    = vrot%paic 
    pa%slaicrot   = vrot%slaic  
    pa%ailcgrot   = vrot%ailcg  
    pa%slairot    = vrot%slai  
    pa%calvcrot   = vrot%alvsctm
    pa%calicrot   = vrot%alirctm
    pa%zolncrot   = vrot%zolnc  
    pa%cmascrot   = vrot%cmasvegc 
    pa%cfluxcgrot = vrot%cfluxcg
    pa%cfluxcsrot = vrot%cfluxcs  
    pa%co2cg1rot  = vrot%co2i1cg  
    pa%co2cs1rot  = vrot%co2i1cs  
    pa%co2cg2rot  = vrot%co2i2cg  
    pa%co2cs2rot  = vrot%co2i2cs  
    pa%posphrot   = vrot%pandays 
    pa%leafsrot   = vrot%lfstatus 
    pa%growtrot   = vrot%grwtheff 
    pa%lastrrot   = vrot%lyrotmas 
    pa%lastsrot   = vrot%lystmmas 
    pa%thisylrot  = vrot%tymaxlai 
    pa%stemhrot   = vrot%stmhrlos 
    pa%roothrot   = vrot%rothrlos 
    pa%ailcbrot   = vrot%ailcb    
    pa%bmasvrot   = vrot%bmasveg  
    pa%veghrot    = vrot%veghght
    pa%rootdrot   = vrot%rootdpth 
    pa%cvegrot    = vrot%vgbiomas 
    pa%clairot    = vrot%gavglai
    pa%cdebrot    = vrot%gavgltms
    pa%chumrot    = vrot%gavgscms 
    pa%fcancrot   = vrot%fcancmx
    pa%prefracrot = vrot%pfcancmx
    pa%newfracrot = vrot%nfcancmx
    pa%lmaxtrow   = vrot%lmaxt
    pa%smaxtrow   = vrot%smaxt
    pa%rmaxtrow   = vrot%rmaxt
    pa%pddrow(il1:il2, :)   = vrot%pdd(il1:il2, :)
    if (c_switch%Ncycle_on) then
       pa%nvgbiomas_vegrow = vrot%nvgbiomas_veg
       pa%redcoeff_vcmaxrow = vrot%redcoeff_vcmax
    end if

    ! Variables in CLASSIC restart file:
  
    pa%maxAnnActLyrrot      = clr%maxAnnualActLyrROT
    pa%bnf_antrot           = vrot%bnf_ant
    pa%bnf_natrot           = vrot%bnf_nat
    pa%gleafmas_nsrot       = vrot%gleafmas_ns
    pa%gleafmas_srot        = vrot%gleafmas_s
    pa%litrmsmossrot        = vrot%litrmsmoss
    pa%litrmassrot          = vrot%litrmass
    pa%Cmossmasrot          = vrot%Cmossmas
    pa%peatSoilCrot         = vrot%peatSoilC
    pa%rootmass_nsrot       = vrot%rootmass_ns
    pa%rootmass_srot        = vrot%rootmass_s
    pa%soilcmasrot          = vrot%soilcmas
    pa%stemmass_nsrot       = vrot%stemmass_ns
    pa%stemmass_srot        = vrot%stemmass_s
    pa%dmossrot             = vrot%dmoss
    pa%colddays_harvrot     = vrot%colddays_harvest
    pa%colddays_lfalrot     = vrot%colddays_leaffall
    pa%flhrloss_nsrot       = vrot%flhrloss_ns
    pa%flhrloss_srot        = vrot%flhrloss_s
    pa%lygleafmasmaxrot     = vrot%lygleafmasmax
    pa%lyrootmassmaxrot     = vrot%lyrootmassmax
    pa%lystemmassmaxrot     = vrot%lystemmassmax
    pa%nbleafmasrot         = vrot%nbleafmas
    pa%ngleafmas_nsrot      = vrot%ngleafmas_ns
    pa%ngleafmas_srot       = vrot%ngleafmas_s
    pa%nlitrmassrot         = vrot%nlitrmass
    pa%nh4_massrot          = vrot%nh4_mass
    pa%no3_massrot          = vrot%no3_mass
    pa%nrootmass_nsrot      = vrot%nrootmass_ns
    pa%nrootmass_srot       = vrot%nrootmass_s
    pa%soilnmasrot          = vrot%soilnmas
    pa%nstemmass_nsrot      = vrot%nstemmass_ns
    pa%nstemmass_srot       = vrot%nstemmass_s
    pa%tracBLeafMassrot     = tracer%BLeafMassrot
    pa%tracGLeafMassrot     = tracer%GLeafMassrot
    pa%tracLitrMassrot      = tracer%LitrMassrot
    pa%tracMosLtrMasrot     = tracer%MossLitrMassrot
    pa%tracMossCMassrot     = tracer%MossCMassrot
    pa%tracRootMassrot      = tracer%RootMassrot
    pa%tracSoilCMassrot     = tracer%SoilCMassrot
    pa%tracStemMassrot      = tracer%StemMassrot
    if (c_switch%PFTCompetition) then
       pa%anndefctrow          = vrot%anndefct
       pa%annpcprow            = vrot%annpcp
       pa%aridityrow           = vrot%aridity
       pa%annsrplsrow          = vrot%annsrpls
       pa%defctmonrow          = vrot%defctmon
       pa%dryseason_lenrow     = vrot%dry_season_length
       pa%gdd5row              = vrot%gdd5
       pa%srplsmonrow          = vrot%srplsmon
       pa%tcoldmrow            = vrot%tcoldm
       pa%twarmmrow            = vrot%twarmm
    end if

    ! Scatter out accumulated variables for CTEM. FLAG: these are not done in CLASSIC.
    ! FLAG: old variables commented out and new ones need to be defined in phys_arrays.
  
    do k=1,nml
      ilk = ilmos(k)
      jlk = jlmos(k)
      pa%fsinacc(ilk,jlk)       = vgat%fsinacc_gat(k)
      pa%flinacc(ilk,jlk)       = vgat%flinacc_gat(k)
      pa%flutacc(ilk,jlk)       = vgat%flutacc_gat(k)
      pa%altotcount(ilk,jlk)    = real(vgat%altotcount_ctm(k))
      pa%altotacc(ilk,jlk)      = vgat%altotacc_gat(k)
      pa%preacc(ilk,jlk)        = vgat%preacc_gat(k)
  
      pa%tartl(ilk,jlk)         = ctem_tile%taaccgat_t(k)
      pa%fsnowrtl(ilk,jlk)      = ctem_tile%fsnowacc_t(k)
      pa%vvacc(ilk,jlk)         = ctem_tile%vvaccgat_t(k)
      pa%uvacc(ilk,jlk)         = ctem_tile%uvaccgat_t(k)
      pa%cflux_gaacc(ilk,jlk)   = ctem_tile%cflux_gaacc_t(k)
      pa%ustarbs_gaacc(ilk,jlk) = ctem_tile%ustarbs_gaacc_t(k)
      pa%rofbacc(ilk,jlk)       = ctem_tile%rofbacc_t(k)
  
      ! Peatland related.
      pa%anmossac(ilk,jlk)      = ctem_tile%anmossac_t(k)
      pa%rmlmossac(ilk,jlk)     = ctem_tile%rmlmossac_t(k)
      pa%gppmossac(ilk,jlk)     = ctem_tile%gppmossac_t(k)
    end do
  
    do l=1,ictem
      do k=1,nml
        ilk = ilmos(k)
        jlk = jlmos(k)
        pa%ancgvgac(ilk,jlk,l) = ctem_tile%ancgvgac_t(k,l)
        pa%rmlcgvga(ilk,jlk,l) = ctem_tile%rmlcgvga_t(k,l)
      end do
    end do
  
    do l=1,ignd
      do k=1,nml
        ilk = ilmos(k)
        jlk = jlmos(k)
        pa%tbarrtl(ilk,jlk,l)  = ctem_tile%tbaraccgat_t(k,l)
        pa%thliqacc(ilk,jlk,l) = ctem_tile%thliqacc_t(k,l)
        pa%thiceacc(ilk,jlk,l) = ctem_tile%thiceacc_t(k,l)
        pa%qfcacc(ilk,jlk,l)   = ctem_tile%qfcacc_t(k,l)
      end do
    end do
    !
    !     * initialize sampled variables prior to averaging.
    !     * note !: this is only to be done for fields not accumulated
    !     *        over saverad or other saving intervals, since
    !     *        these are zeroed out after saving !
    !
    pa%wtabrow=0. ; pa%hblrow=0.  ; 
    pa%tgrow=0.   ; pa%zpndrow=0. ; pa%tbasrow=0.
    pa%tvrow=0.   ; pa%wvlrow=0.  ; pa%wvfrow=0.
    pa%ttrow=0.   ; pa%mvrow=0.   ; pa%wsnorow=0.
    pa%wgfrow=0.  ; pa%wglrow=0.  ; pa%dzgrow=0.  ; pa%porgrow=0.  ; pa%fcaprow=0. ; pa%porfrow=0. 
    !
    !-----------------------------------------------------------------------
    !  * Zero out gathered variables.
    !  * These are fields that exist for the water tile also.
    !
    smltgat=0. 
    !
    !  * These are the rest.
    !
    pa%qfnrol=0.0 ; pa%qfvfrol=0.0

    !--------------------------------------------------------------------
    !        * set clear-sky and all-sky albedoes to "ALTG".
    !        * this may also get upgraded later !! !
    !
    ! FLAG: not available from CLASSIC, adapted from classs/class_ctem.
    do ib=1,nbs
      do k=1,nml
        ilk = ilmos(k)
        jlk = jlmos(k)
        pa%salbrot(ilk,jlk,ib)=clg%altg(k,ib)
        pa%csalrot(ilk,jlk,ib)=clg%altg(k,ib)
      end do
    end do
    !
    !---------------------------------------------------------------
  
    if (ncount == nday) then

      pa%nppvegrot(il1:il2,1:ntld,:) = vrot%nppveg(il1:il2,1:ntld,:)
      !
      do k=1,nml
        fcolgat(k) = -1.0*vgat%nbp(k)*1.e-6
      end do
      ! ---------------------------------------------------/
      !
      !   * calculate the diagnostic output results.
      !   * first, determine the number of timesteps to normalize with.
      !   * for now, the ctem fields are only calculated once per
      !   * day, so savectm=1. if we change this later to calculate and
      !   * save every timestep, we need to change to savectm=savebeg.
      !
      !savectm=savebeg
      savectm=1.
      !
      pa%cvegrow=0.  ; pa%cdebrow=0.  ; pa%chumrow=0.
      pa%clairow=0.
      pa%cvglrow=0.  ; pa%cvgsrow=0.  ; pa%cvgrrow=0.
      pa%cfnlrow=0.  ; pa%cfnsrow=0.  ; pa%cfnrrow=0.
      pa%curfrow=0.
      !
      pa%cfnprow = 0.0 ; pa%cfnerow = 0.0 ; pa%cfrvrow = 0.0 ; pa%cfgprow = 0.0
      pa%cfnbrow = 0.0 ; pa%cffvrow = 0.0 ; pa%cffdrow = 0.0 ; pa%cflvrow = 0.0
      pa%cfldrow = 0.0 ; pa%cflhrow = 0.0 ; pa%cbrnrow = 0.0 ; pa%cfrhrow = 0.0
      pa%cfhtrow = 0.0 ; pa%cflfrow = 0.0 ; pa%cfrdrow = 0.0 ; pa%cfrgrow = 0.0
      pa%cfrmrow = 0.0 ; pa%ch4hrow = 0.0 ; pa%wfrarow = 0.0 ; pa%cw1drow = 0.0
      pa%fcolrow = 0.0
      !     additional cmip6 ctem output variables
      !     name in code        cmip6 name
      !
      pa%brfrrow=0.          ! baresoilfrac
      pa%c3crrow=0.          ! cropfracc3
      pa%c4crrow=0.          ! cropfracc4
      pa%crpfrow=0.          ! cropfrac
      pa%c3grrow=0.          ! grassfracc3
      pa%c4grrow=0.          ! grassfracc4
      pa%grsfrow=0.          ! grassfrac
      pa%bdtfrow=0.          ! treefracbdldcd
      pa%betfrow=0.          ! treefracbdlevg
      pa%ndtfrow=0.          ! treefracndldcd
      pa%netfrow=0.          ! treefracndlevg
      pa%treerow=0.          ! treefrac
      pa%vegfrow=0.          ! vegfrac
      pa%c3pfrow=0.          ! c3pftfrac
      pa%c4pfrow=0.          ! c4pftfrac
      pa%clndrow=0.          ! cland

      pa%cfgprol=0.0
      pa%cfrvrol=0.0
      pa%cfrhrol=0.0
      pa%cfrdrol=0.0

      pa%cvegtreerow = 0.0 ; pa%cveggrassrow = 0.0 ; pa%vghtreerow = 0.0 ; pa%vghtgrassrow = 0.0 ; pa%veghrow = 0.0

      !
      ! New vars added by Vivek/Luke after Ed's changes -- \
      pa%cprdrow=0.          !cProduct from LUC
      pa%cfpdrow=0.          !fProductDecomp from LUC
      if (c_switch%Ncycle_on) then
         pa%nprdrow=0.
         pa%nnh4row=0.
         pa%nno3row=0.
         pa%nvegrow=0.
         pa%ndebrow=0.
         pa%nhumrow=0.
         pa%nvlerow=0.
         pa%nvstrow=0.
         pa%nvrorow=0.
         pa%nfbnrow=0.
         pa%nfderow=0.
         pa%nfferow=0.
         pa%nfgnrow=0.
         pa%nfgfrow=0.
         pa%nfgarow=0.
         pa%nfnmrow=0.
         pa%nfoxrow=0.
         pa%nfuprow=0.
         pa%nfvsrow=0.
         pa%nf2orow=0.
         pa%nfleachrow=0.
         pa%nfvolrow=0.
      end if
      pa%maxAnnualActLyrrow=0.
      pa%vmaxrow=0.
      pa%smfcrow=0.
      if (phys_options%prognostic_ch4) then
        pa%ch4srow = 0.
        pa%ch4frow = 0.  ! total CH4 fire emissions
        pa%esc4row = 0.  ! surface CH4 fire emissions
      end if

      pa%nmfirow = 0.0 ! initialize

      pa%nppvegrot(il1:il2,1:ntld,:) = vrot%nppveg(il1:il2,1:ntld,:)
      !
      do k=1,nml
        fcolgat(k) = -1.0*vgat%nbp(k)*1.e-6
      end do
      !
      !   * calculate the diagnostic output results.
      !   * first, determine the number of timesteps to normalize with.
      !   * for now, the ctem fields are only calculated once per
      !   * day, so savectm=1. if we change this later to calculate and
      !   * save every timestep, we need to change to savectm=savebeg.
      !
      !savectm=savebeg
      savectm=1.
      !
      ! CH4 fire emissions
      if(phys_options%prognostic_ch4==1) then
         do m=1,ntld    ! mosaic tiles
           do i=il1,il2
             do l=1,ictem    ! pfts
	      if (pa%flndrow(i)>0.) then
                  farea=pa%farerot(i,m)/pa%flndrow(i)
              else
                  farea=0.
              end if
              pa%ch4frol(i) = pa%ch4frol(i)  + vrot%emit_ch4(i,m,l)  * farea * vrot%fcancmx(i,m,l)*savectm
            end do   ! end do over all pfts
            
	    ! Now just the surface fire emissions (grasses and crops)
	    do l = 6,9   ! pft #s for grasses and crops
              if (pa%flndrow(i)>0.) then
                  farea=pa%farerot(i,m)/pa%flndrow(i)
              else
                  farea=0.
              end if	    
	      pa%esc4row(i) = pa%esc4row(i)  + vrot%emit_ch4(i,m,l)  * farea * vrot%fcancmx(i,m,l)*savectm
            end do   ! end do over grass and crop pfts
          end do  ! end do over i
        end do    ! end do over m
      end if

      do k=1,nml
      !
        ilk = ilmos(k)
        pa%cvegrow(ilk)=pa%cvegrow(ilk)+vgat%vgbiomas(k)*fracland(k)
        pa%cdebrow(ilk)=pa%cdebrow(ilk)+vgat%gavgltms(k)*fracland(k)
        pa%chumrow(ilk)=pa%chumrow(ilk)+vgat%gavgscms(k)*fracland(k)
        pa%clairow(ilk)=pa%clairow(ilk)+vgat%gavglai(k)*fracland(k)
        pa%cfnprow(ilk)=pa%cfnprow(ilk)+vgat%npp(k)*fracland(k)*savectm
        pa%cfnerow(ilk)=pa%cfnerow(ilk)+vgat%nep(k)*fracland(k)*savectm
        pa%cfrvrow(ilk)=pa%cfrvrow(ilk)+vgat%autores(k)*fracland(k)*savectm
        pa%cfgprow(ilk)=pa%cfgprow(ilk)+vgat%gpp(k)*fracland(k)*savectm
        pa%cfnbrow(ilk)=pa%cfnbrow(ilk)+vgat%nbp(k)*fracland(k)*savectm
        pa%cffvrow(ilk)=pa%cffvrow(ilk)+vgat%dstcemls(k)*fracland(k)*savectm
        pa%cffdrow(ilk)=pa%cffdrow(ilk)+vgat%dstcemls3(k)*fracland(k)*savectm
        pa%cflvrow(ilk)=pa%cflvrow(ilk)+vgat%lucemcom(k)*fracland(k)*savectm
        pa%cfldrow(ilk)=pa%cfldrow(ilk)+vgat%lucltrin(k)*fracland(k)*savectm
        pa%cflhrow(ilk)=pa%cflhrow(ilk)+vgat%lucsocin(k)*fracland(k)*savectm
        pa%cbrnrow(ilk)=pa%cbrnrow(ilk)+vgat%burnfrac(k)*fracland(k)*savectm
        pa%cfrhrow(ilk)=pa%cfrhrow(ilk)+vgat%socres(k)*fracland(k)*savectm
        pa%cfhtrow(ilk)=pa%cfhtrow(ilk)+vgat%humiftrs(k)*fracland(k)*savectm
        pa%cflfrow(ilk)=pa%cflfrow(ilk)+vgat%litrfall(k)*fracland(k)*savectm
        pa%cfrdrow(ilk)=pa%cfrdrow(ilk)+vgat%litres(k)*fracland(k)*savectm
        pa%cfrgrow(ilk)=pa%cfrgrow(ilk)+vgat%rg(k)*fracland(k)*savectm
        pa%cfrmrow(ilk)=pa%cfrmrow(ilk)+vgat%rm(k)*fracland(k)*savectm
        !
        ! New vars added by Vivek/Luke/Sal after Ed's changes -- \
        pa%cprdrow(ilk)=pa%cprdrow(ilk)+vgat%cproduct(k)*fracland(k) ! cProduct pool from LUC
        pa%cfpdrow(ilk)=pa%cfpdrow(ilk)+vgat%fproductdecomp(k)*fracland(k)*savectm  !fProductDecomp flux from LUC 

        pa%cvglrow(ilk)=pa%cvglrow(ilk)+vgat%cleaf(k)*fracland(k) ! cLeaf grid-averaged pool
        pa%cvgsrow(ilk)=pa%cvgsrow(ilk)+vgat%cstem(k)*fracland(k) ! cStem grid-averaged pool
        pa%cvgrrow(ilk)=pa%cvgrrow(ilk)+vgat%croot(k)*fracland(k) ! cRoot grid-averaged pool

        pa%cfnlrow(ilk)=pa%cfnlrow(ilk)+vgat%nppleaf(k)*fracland(k)*savectm ! Leaf NPP flux
        pa%cfnsrow(ilk)=pa%cfnsrow(ilk)+vgat%nppstem(k)*fracland(k)*savectm ! Stem NPP flux
        pa%cfnrrow(ilk)=pa%cfnrrow(ilk)+vgat%npproot(k)*fracland(k)*savectm ! Root NPP flux

        pa%maxAnnualActLyrrow(ilk)=pa%maxAnnualActLyrrow(ilk)+clg%maxAnnualActLyrGAT(k)*fracland(k)*savectm

        if (vgat%fcancmx(k,1)+vgat%fcancmx(k,2)+vgat%fcancmx(k,3)+vgat%fcancmx(k,4)+vgat%fcancmx(k,5) /= 0.0) then
            pa%cvegtreerow(ilk) = pa%cvegtreerow(ilk) + &
                (((vgat%gleafmas(k,1)+vgat%stemmass(k,1)+vgat%rootmass(k,1)+vgat%bleafmas(k,1))* vgat%fcancmx(k,1) + &
                (vgat%gleafmas(k,2)+vgat%stemmass(k,2)+vgat%rootmass(k,2)+vgat%bleafmas(k,2))* vgat%fcancmx(k,2) + &
                (vgat%gleafmas(k,3)+vgat%stemmass(k,3)+vgat%rootmass(k,3)+vgat%bleafmas(k,3))* vgat%fcancmx(k,3) + &
                (vgat%gleafmas(k,4)+vgat%stemmass(k,4)+vgat%rootmass(k,4)+vgat%bleafmas(k,4))* vgat%fcancmx(k,4) + &
                (vgat%gleafmas(k,5)+vgat%stemmass(k,5)+vgat%rootmass(k,5)+vgat%bleafmas(k,5))* vgat%fcancmx(k,5)) / &
                (vgat%fcancmx(k,1)+vgat%fcancmx(k,2)+vgat%fcancmx(k,3)+vgat%fcancmx(k,4)+vgat%fcancmx(k,5)))*fracland(k)*savectm                ! cveg tree
        else
            pa%cvegtreerow(ilk) = 0.0
        end if

        if (vgat%fcancmx(k,8)+vgat%fcancmx(k,9) /= 0.0) then
            pa%cveggrassrow(ilk) = pa%cveggrassrow(ilk) +  &
                (((vgat%gleafmas(k,8)+vgat%stemmass(k,8)+vgat%rootmass(k,8)+vgat%bleafmas(k,8))*vgat%fcancmx(k,8) + &
                (vgat%gleafmas(k,9)+vgat%stemmass(k,9)+vgat%rootmass(k,9)+vgat%bleafmas(k,9))*vgat%fcancmx(k,9)) / &
                (vgat%fcancmx(k,8)+vgat%fcancmx(k,9)))*fracland(k)*savectm            ! cveg grass
        else
            pa%cveggrassrow(ilk) = 0.0
        end if

        if (vgat%fcancmx(k,1)+vgat%fcancmx(k,2)+vgat%fcancmx(k,3)+vgat%fcancmx(k,4)+vgat%fcancmx(k,5) /= 0.0) then
            pa%vghtreerow(ilk)= pa%vghtreerow(ilk) +  &
                (((vgat%veghght(k,1) * vgat%fcancmx(k,1)) + &
                (vgat%veghght(k,2) * vgat%fcancmx(k,2)) + &
                (vgat%veghght(k,3) * vgat%fcancmx(k,3)) + &
                (vgat%veghght(k,4) * vgat%fcancmx(k,4)) + &
                (vgat%veghght(k,5) * vgat%fcancmx(k,5))) / &
                (vgat%fcancmx(k,1)+vgat%fcancmx(k,2)+vgat%fcancmx(k,3)+vgat%fcancmx(k,4)+vgat%fcancmx(k,5)))*fracland(k)*savectm                ! veg height tree
        else
            pa%vghtreerow(ilk) = 0.0
        end if

        if (vgat%fcancmx(k,8)+vgat%fcancmx(k,9) /= 0.0) then
            pa%vghtgrassrow(ilk)= pa%vghtgrassrow(ilk) +  &
                (((vgat%veghght(k,8) * vgat%fcancmx(k,8)) + &
                (vgat%veghght(k,9) * vgat%fcancmx(k,9))) / &
                (vgat%fcancmx(k,8)+vgat%fcancmx(k,9)))*fracland(k)*savectm                ! veg height tree
        else
            pa%vghtgrassrow(ilk) = 0.0
        end if

          do l=1,ictem
            pa%veghrow(ilk)= pa%veghrow(ilk) + (vgat%veghght(k,l) * vgat%fcancmx(k,l) ) *fracland(k)*savectm ! veg height
          end do

        do l=1,ictem
          factadd = fracland(k) * savectm * vgat%fcancmx(k,l)
          pa%vmaxrow(ilk) = pa%vmaxrow(ilk) + vgat%vcmax0(k,l) * factadd
          pa%smfcrow(ilk) = pa%smfcrow(ilk) + vgat%avesmfunc(k,l) * factadd

          pa%nmfirow(ilk) = pa%nmfirow(ilk) + vgat%nmfigat(k,l) * factadd
        end do

        ! ---------------------------------------------------/

        pa%ch4hrow(ilk)=pa%ch4hrow(ilk)+vgat%ch4WetSpec(k)*fracland(k)*savectm
        pa%wfrarow(ilk)=pa%wfrarow(ilk)+vgat%wetfdyn(k)*fracland(k)*savectm
        pa%cw1drow(ilk)=pa%cw1drow(ilk)+vgat%ch4WetDyn(k)*fracland(k)*savectm
        ! CH4 sould uptake multiply by 1.6e-8 to convert to kg CH4/m^2/s
        if (phys_options%prognostic_ch4==1) then
          pa%ch4srow(ilk)=pa%ch4srow(ilk)+vgat%ch4_soills(k)*fracland(k)*savectm
        endif
      
        pa%fcolrow(ilk)=pa%fcolrow(ilk)+fcolgat(k)*fracland(k)*savectm
        !
        !     additional ctem related cmip6 output
        !
        pa%clndrow(ilk)=pa%clndrow(ilk) & ! cland
                         +(vgat%vgbiomas(k)+vgat%gavgltms(k)+vgat%gavgscms(k)+vgat%cproduct(k))*fracland(k)
        !
        ! sampled fields. this is to fulfill a request for cmip6 of 3-hourly data.
        ! Tricky since CTEM is performed once per day I'll just sample the fields.
        !
        pa%cfgprol(ilk)=pa%cfgprol(ilk)+vgat%gpp(k)*fracland(k)
        pa%cfrvrol(ilk)=pa%cfrvrol(ilk)+vgat%autores(k)*fracland(k)
        pa%cfrhrol(ilk)=pa%cfrhrol(ilk)+vgat%socres(k)*fracland(k)
        pa%cfrdrol(ilk)=pa%cfrdrol(ilk)+vgat%litres(k)*fracland(k)
      
        pa%fcolrot(ilk, jlmos(k)) = fcolgat(k)
      end do
      !
      if (c_switch%Ncycle_on) then
         do k=1,nml
           ilk = ilmos(k)
           pa%nprdrow(ilk)=pa%nprdrow(ilk)+vgat%nproduct(k)*fracland(k) ! NProduct pool from LUC
           pa%nnh4row(ilk)=pa%nnh4row(ilk)+vgat%nMineralNH4(k)*fracland(k)
           pa%nno3row(ilk)=pa%nno3row(ilk)+vgat%nMineralNO3(k)*fracland(k)
           pa%nvegrow(ilk)=pa%nvegrow(ilk)+vgat%nVeg(k)*fracland(k)
           pa%ndebrow(ilk)=pa%ndebrow(ilk)+vgat%nLitter(k)*fracland(k)
           pa%nhumrow(ilk)=pa%nhumrow(ilk)+vgat%nSoil(k)*fracland(k)
           pa%nvlerow(ilk)=pa%nvlerow(ilk)+vgat%nLeaf(k)*fracland(k)
           pa%nvstrow(ilk)=pa%nvstrow(ilk)+vgat%nStem(k)*fracland(k)
           pa%nvrorow(ilk)=pa%nvrorow(ilk)+vgat%nRoot(k)*fracland(k)

           pa%nfbnrow(ilk)=pa%nfbnrow(ilk)+vgat%fBNF(k)*fracland(k)*savectm
           pa%nfderow(ilk)=pa%nfderow(ilk)+vgat%fNdep(k)*fracland(k)*savectm
           pa%nfferow(ilk)=pa%nfferow(ilk)+vgat%fNfert(k)*fracland(k)*savectm
           pa%nfgnrow(ilk)=pa%nfgnrow(ilk)+vgat%fNgasNonFire(k)*fracland(k)*savectm
           pa%nfgfrow(ilk)=pa%nfgfrow(ilk)+vgat%fNgasFire(k)*fracland(k)*savectm
           pa%nfgarow(ilk)=pa%nfgarow(ilk)+vgat%fNgas(k)*fracland(k)*savectm
           pa%nfnmrow(ilk)=pa%nfnmrow(ilk)+vgat%fNnetmin(k)*fracland(k)*savectm
           pa%nfoxrow(ilk)=pa%nfoxrow(ilk)+vgat%fNOx(k)*fracland(k)*savectm
           pa%nfuprow(ilk)=pa%nfuprow(ilk)+vgat%fNup(k)*fracland(k)*savectm
           pa%nfvsrow(ilk)=pa%nfvsrow(ilk)+vgat%fNvegSoil(k)*fracland(k)*savectm
           pa%nf2orow(ilk)=pa%nf2orow(ilk)+vgat%fN2o(k)*fracland(k)*savectm
           pa%nfleachrow(ilk)=pa%nfleachrow(ilk)+vgat%fNleach(k)*fracland(k)*savectm
           pa%nfvolrow(ilk)=pa%nfvolrow(ilk)+vgat%fNVol(k)*fracland(k)*savectm
         end do
      end if
      !
      do l=1,ictem
        do k=1,nml
          !
          ilk = ilmos(k)
          pa%curfrow(ilk,l)=pa%curfrow(ilk,l) + vgat%fcancmx(k,l)*fracland(k)
      
          ! vegfrac - add over all pft fractions and all tiles
          pa%vegfrow(ilk)=pa%vegfrow(ilk)+ vgat%fcancmx(k,l)*fracland(k)
        end do
      end do
      !
      !   additional cmip6 output variables all different forms of land cover
      !
      !   THE FOLLOWING IS BASED ON CTEM'S 9 PFTS. IF # OF CTEM PFTS CHANGES
      !   the following will have to be changed too.
      !
      do k=1,nml
        !
        ilk = ilmos(k)
        pa%brfrrow(ilk)=1.-pa%vegfrow(ilk)                                                ! baresoilfrac
        pa%c3crrow(ilk)=pa%c3crrow(ilk) + vgat%fcancmx(k,6)*fracland(k)                   ! cropfracc3
        pa%c4crrow(ilk)=pa%c4crrow(ilk) + vgat%fcancmx(k,7)*fracland(k)                   ! cropfracc4
        pa%crpfrow(ilk)=pa%crpfrow(ilk) + (vgat%fcancmx(k,6) + vgat%fcancmx(k,7))*fracland(k) ! cropfrac
        pa%c3grrow(ilk)=pa%c3grrow(ilk) + vgat%fcancmx(k,8)*fracland(k)                   ! grassfracc3
        pa%c4grrow(ilk)=pa%c4grrow(ilk) + vgat%fcancmx(k,9)*fracland(k)                   ! grassfracc4
        pa%grsfrow(ilk)=pa%grsfrow(ilk) + (vgat%fcancmx(k,8) + vgat%fcancmx(k,9))*fracland(k) ! grassfrac
      
        pa%bdtfrow(ilk)=pa%bdtfrow(ilk) + (vgat%fcancmx(k,4) + vgat%fcancmx(k,5))*fracland(k) ! treefracbdldcd
        pa%betfrow(ilk)=pa%betfrow(ilk) + vgat%fcancmx(k,3)*fracland(k)                   ! treefracbdlevg
        pa%netfrow(ilk)=pa%netfrow(ilk) + vgat%fcancmx(k,1)*fracland(k)                   ! treefracndlevg
        pa%ndtfrow(ilk)=pa%ndtfrow(ilk) + vgat%fcancmx(k,2)*fracland(k)                   ! treefracndldcd
        pa%treerow(ilk)=pa%treerow(ilk) + &
                             (vgat%fcancmx(k,1)  &
                              +vgat%fcancmx(k,2) &
                              +vgat%fcancmx(k,3) &
                              +vgat%fcancmx(k,4) &
                              +vgat%fcancmx(k,5) &
                             )*fracland(k)                  ! treefrac
      
        pa%c3pfrow(ilk)=pa%c3pfrow(ilk) + &
                             (vgat%fcancmx(k,1)  &
                              +vgat%fcancmx(k,2) &
                              +vgat%fcancmx(k,3) &
                              +vgat%fcancmx(k,4) &
                              +vgat%fcancmx(k,5) &
                              +vgat%fcancmx(k,6) &
                              +vgat%fcancmx(k,8) &
                             )*fracland(k)                  ! c3pftfrac
        pa%c4pfrow(ilk)=pa%c4pfrow(ilk) + &
                             (vgat%fcancmx(k,7) &
                              +vgat%fcancmx(k,9) &
                             )*fracland(k)                  ! c4pftfrac
      end do

      ! CH4 fire emissions
      if (phys_options%prognostic_ch4) then
         do k = 1, nml
            ilk = ilmos(k)
            do l = 1, ictem    ! pfts
               pa%ch4frow(ilk) = pa%ch4frow(ilk) + vgat%emit_ch4(k,l) + vgat%fcancmx(k,l)*fracland(k) * savectm
            end do
            ! Now just the surface fire emissions (grasses and crops)
            do l = 6, 9   ! pft #s for grasses and crops
              pa%esc4row(ilk) = pa%esc4row(ilk)  + vgat%emit_ch4(k,l) + vgat%fcancmx(k,l)*fracland(k) * savectm
            end do   ! end do over grass and crop pfts

            ! CH4 soil uptake multiply by 1.6e-8 to convert to kg CH4/m^2/s
            pa%ch4srow(ilk) = pa%ch4srow(ilk) + vgat%ch4_soills(k)*fracland(k)*savectm
         end do
      end if

      ! For fire emissions and energy used in atmosphere:
      ! add up the emissions across all mosaic tiles and all PFTs
      if (switch_ctem_fire) then
         pa%embcrow = 0.0 ! initialize
         pa%emocrow = 0.0
         pa%emso2row = 0.0
         pa%esbcrow = 0.0
         pa%esocrow = 0.0
         pa%esso2row = 0.0

         do k = 1, nml
            ilk = ilmos(k)
            ! Total fire emissions: sum over all PFTs
            do l = 1, ictem
               factadd = fracland(k) * savectm * vgat%fcancmx(k,l)
               pa%embcrow(ilk)  = pa%embcrow(ilk)  + vgat%emit_bc(k,l)  * factadd
               pa%emocrow(ilk)  = pa%emocrow(ilk)  + vgat%emit_oc(k,l)  * factadd
               pa%emso2row(ilk) = pa%emso2row(ilk) + vgat%emit_so2(k,l) * factadd
            end do
            ! Surface fire emissions: sum over PFT #s for grasses and crops
            do l = 6,9 
               factadd = fracland(k) * savectm * vgat%fcancmx(k,l)
               pa%esbcrow(ilk)  = pa%esbcrow(ilk)  + vgat%emit_bc(k,l)  * factadd
               pa%esocrow(ilk)  = pa%esocrow(ilk)  + vgat%emit_oc(k,l)  * factadd
               pa%esso2row(ilk) = pa%esso2row(ilk) + vgat%emit_so2(k,l) * factadd
            end do
         end do
      end if

      if (switch_cffeps_plume) then
         pa%fienrow = 0.0 ! initialize
         pa%fabrow  = 0.0
         do k = 1, nml
            ilk = ilmos(k)
            pa%fabrow(ilk) = pa%fabrow(ilk) + vgat%fabgat(k) * fracland(k) * savectm
            do l = 1, ictem    ! pfts
            ! Add up across mosaic tiles and PFTs to get total fire energy for the grid cell
               pa%fienrow(ilk) = pa%fienrow(ilk) + vgat%fiengat(k,l) * fracland(k) * &
                                                   vgat%fcancmx(k,l) * savectm
            end do
         end do
      end if

    end if ! end condition ncount==nday

    !=================================================================
    !        * final post-processing section common to all land tiles.
    !
    !        * average over mosaic tiles.
    !
    !        * first, the fields that have contributions
    !        * coming from lakes and water/ice.
    !
    do ib=1,nbs
      do m=1,ntld
        do i=il1,il2
          pa%salbrol(i,ib) = pa%salbrol(i,ib) + pa%salbrot(i,m,ib)*pa%farerot(i,m)
          pa%csalrol(i,ib) = pa%csalrol(i,ib) + pa%csalrot(i,m,ib)*pa%farerot(i,m)
        end do
      end do
    end do
    !
    do k=1,nml
      ilk = ilmos(k)
      jlk = jlmos(k)
      pa%anrow  (ilk) = pa%anrow  (ilk) + pa%anrot  (ilk,jlk)*pa%farerot(ilk,jlk)
      pa%tnrow  (ilk) = pa%tnrow  (ilk) + pa%tnrot  (ilk,jlk)*pa%farerot(ilk,jlk)
      pa%rhonrow(ilk) = pa%rhonrow(ilk) + pa%rhonrot(ilk,jlk)*pa%farerot(ilk,jlk)
      pa%snorow (ilk) = pa%snorow (ilk) + pa%snorot (ilk,jlk)*pa%farerot(ilk,jlk)
      pa%gtrow  (ilk) = pa%gtrow  (ilk) + pa%gtrot  (ilk,jlk)*pa%farerot(ilk,jlk)
      pa%refrow (ilk) = pa%refrow (ilk) + pa%refrot (ilk,jlk)*pa%farerot(ilk,jlk)
      ! FLAG: Could probably just replace with: pa%bcsnrow = clr%bcsnrow (but only if pa%bcsnrow passed in is zero)
      pa%bcsnrow(ilk) = pa%bcsnrow(ilk) + pa%bcsnrot(ilk,jlk)*pa%farerot(ilk,jlk)
      pa%emisrow(ilk) = pa%emisrow(ilk) + pa%emisrot(ilk,jlk)*pa%farerot(ilk,jlk)
    end do
    !
    !        * these first two loops are done in "ROT" space because
    !        * the actual rot values are saved to the restart.
    !
    do l=1,ignd
      do m=1,ntld
        do i=il1,il2
          if (pa%flndrow(i)>0.) then
            farea=pa%farerot(i,m)/pa%flndrow(i)
          else
            farea=0.
          end if
          pa%tgrow  (i,l) = pa%tgrow  (i,l) + pa%tgrot  (i,m,l)*farea
        end do
      end do
    end do

    do m=1,ntld
      do i=il1,il2
        if (pa%flndrow(i)>0.) then
          farea=pa%farerot(i,m)/pa%flndrow(i)
        else
          farea=0.
        end if
        !
        pa%zpndrow(i) = pa%zpndrow(i) + pa%zpndrot(i,m)*farea
        pa%tbasrow(i) = pa%tbasrow(i) + pa%tbasrot(i,m)*farea
        pa%tvrow  (i) = pa%tvrow  (i) + pa%tvrot  (i,m)*farea
        pa%wvlrow (i) = pa%wvlrow (i) + pa%wvlrot (i,m)*farea
        pa%wvfrow (i) = pa%wvfrow (i) + pa%wvfrot (i,m)*farea
        pa%ttrow  (i) = pa%ttrow  (i) + pa%ttrot  (i,m)*farea
        pa%mvrow  (i) = pa%mvrow  (i) + pa%mvrot  (i,m)*farea
        pa%wsnorow(i) = pa%wsnorow(i) + pa%wsnorot(i,m)*farea
      end do
    end do

    !
    !        * calculate snow-melting rate over land. the corresponding
    !        * contribution for water/ice will be done in coiss routines.
    !
    do k=1,nml
      smltgat(k)=(max(clg%hmfngat(k),0.))/clhmlt
    end do ! loop 325

    !        * the remaining loops are done in "GAT" space because
    !        * they are output diagnostic fields and need no
    !        * associated rot arrays.
    !
    !        * first, the fields that will also have contributions
    !        * coming from lakes and water/ice:
    !
    do k=1,nml
      ilk = ilmos(k)
      jlk = jlmos(k)
      farea = pa%farerot(ilk,jlk)
      znrol  (ilk) = znrol  (ilk) + clg%zsnow(k)*farea
      smltrol(ilk) = smltrol(ilk) + smltgat(k)*farea
      cdhrow (ilk) = cdhrow (ilk) + clg%cdhgat (k)*farea
      cdmrow (ilk) = cdmrow (ilk) + clg%cdmgat (k)*farea
      hfsrol (ilk) = hfsrol (ilk) + clg%hfsgat (k)*farea
      pa%tfxrow (ilk) = pa%tfxrow (ilk) + clg%tfxgat (k)*farea
      hflrol (ilk) = hflrol (ilk) + clg%qevpgat(k)*farea
      qfsrol (ilk) = qfsrol (ilk) + clg%qfsgat (k)*farea
      pa%qfxrow (ilk) = pa%qfxrow (ilk) + clg%qfxgat (k)*farea
      qgrow  (ilk) = qgrow  (ilk) + clg%qggat  (k)*farea
      sfctrow(ilk) = sfctrow(ilk) + clg%sfctgat(k)*farea
      sfctdrow(ilk) = sfctdrow(ilk) + clg%sfctdgat(k)*farea
      sfcurow(ilk) = sfcurow(ilk) + clg%sfcugat(k)*farea
      sfcvrow(ilk) = sfcvrow(ilk) + clg%sfcvgat(k)*farea
      sfcqrow(ilk) = sfcqrow(ilk) + clg%sfcqgat(k)*farea
      sfchrow(ilk) = sfchrow(ilk) + clg%sfrhgat(k)*farea
      pa%fnrow(ilk) = pa%fnrow(ilk) + clg%fsnogat(k)*farea*saverad
      pa%drrow(ilk) = pa%drrow(ilk) + clg%drgat(k)*farea*saverad
      !
      !          * energy balance
      !
      factadd  = clg%fsggat(k) + clg%flggat(k) - clg%hfsgat(k) - clg%qevpgat(k)
      pa%begrol (ilk) = pa%begrol (ilk)+factadd  *farea*saverad
    end do
    !
    !        * now the land-specific ones.
    !
    ! * Now the land-specific balances and residual.
    !
    do l=1,ignd
      do k=1,nml
        !
        ilk = ilmos(k)
        pa%hmfgrow(ilk,l) = pa%hmfgrow(ilk,l) + clg%hmfggat(k,l)*fracland(k)*saverad
        pa%hfcgrow(ilk,l) = pa%hfcgrow(ilk,l) + clg%htcgat(k,l)*fracland(k)*saverad
        pa%qfvgrow(ilk,l) = pa%qfvgrow(ilk,l) + clg%qfcgat(k,l)*fracland(k)*saverad
        pa%gflxrow(ilk,l) = pa%gflxrow(ilk,l) + clg%gflxgat(k,l)*fracland(k)*saverad
      end do
    end do

    do k=1,nml
      factadd  = clg%fsggat(k) + clg%flggat(k) - clg%hfsgat(k) - clg%qevpgat(k)
      !
      ilk = ilmos(k)
      pa%fvgrow (ilk)=pa%fvgrow (ilk)+clg%fc     (k)*fracland(k)*saverad
      pa%fvnrow (ilk)=pa%fvnrow (ilk)+clg%fcs    (k)*fracland(k)*saverad
      pa%skygrow(ilk)=pa%skygrow(ilk)+clg%fsvf   (k)*fracland(k)*saverad
      pa%skynrow(ilk)=pa%skynrow(ilk)+clg%fsvfs  (k)*fracland(k)*saverad
      pa%petrow (ilk)=pa%petrow (ilk)+clg%petgat (k)*fracland(k)*saverad
      pa%garow  (ilk)=pa%garow  (ilk)+clg%gagat  (k)*fracland(k)*saverad
      pa%gsnorow(ilk)=pa%gsnorow(ilk)+clg%gsnow(k)*fracland(k)*saverad
      pa%fsgvrow(ilk)=pa%fsgvrow(ilk)+clg%fsgvgat(k)*fracland(k)*saverad
      pa%fsgnrow(ilk)=pa%fsgnrow(ilk)+clg%fsgsgat(k)*fracland(k)*saverad
      pa%fsggrow(ilk)=pa%fsggrow(ilk)+clg%fsgggat(k)*fracland(k)*saverad
      pa%flgvrow(ilk)=pa%flgvrow(ilk)+clg%flgvgat(k)*fracland(k)*saverad
      pa%flgnrow(ilk)=pa%flgnrow(ilk)+clg%flgsgat(k)*fracland(k)*saverad
      pa%flggrow(ilk)=pa%flggrow(ilk)+clg%flgggat(k)*fracland(k)*saverad
      pa%hfsvrow(ilk)=pa%hfsvrow(ilk)+clg%hfscgat(k)*fracland(k)*saverad
      pa%hfsnrow(ilk)=pa%hfsnrow(ilk)+clg%hfssgat(k)*fracland(k)*saverad
      pa%hfsgrow(ilk)=pa%hfsgrow(ilk)+clg%hfsggat(k)*fracland(k)*saverad
      pa%hflvrow(ilk)=pa%hflvrow(ilk)+clg%hevcgat(k)*fracland(k)*saverad
      pa%hflnrow(ilk)=pa%hflnrow(ilk)+clg%hevsgat(k)*fracland(k)*saverad
      pa%hflgrow(ilk)=pa%hflgrow(ilk)+clg%hevggat(k)*fracland(k)*saverad
      pa%hmfvrow(ilk)=pa%hmfvrow(ilk)+clg%hmfcgat(k)*fracland(k)*saverad
      pa%hmfnrow(ilk)=pa%hmfnrow(ilk)+clg%hmfngat(k)*fracland(k)*saverad
      hmfnrol(ilk)=hmfnrol(ilk)+clg%hmfngat(k)*fracland(k)
      pa%hfcnrow(ilk)=pa%hfcnrow(ilk)+clg%htcsgat(k)*fracland(k)*saverad
      pa%pivfrow(ilk)=pa%pivfrow(ilk)+clg%pcfcgat(k)*fracland(k)*saverad
      pa%pivlrow(ilk)=pa%pivlrow(ilk)+clg%pclcgat(k)*fracland(k)*saverad
      pa%pinrow (ilk)=pa%pinrow (ilk)+clg%pcpngat(k)*fracland(k)*saverad
      pa%pigrow (ilk)=pa%pigrow (ilk)+clg%pcpggat(k)*fracland(k)*saverad
      pa%qfgrow (ilk)=pa%qfgrow (ilk)+clg%qfggat(k)*fracland(k)*saverad
      pa%qfnrow (ilk)=pa%qfnrow (ilk)+clg%qfngat (k)*fracland(k)*saverad
      pa%qfvlrow(ilk)=pa%qfvlrow(ilk)+clg%qfclgat(k)*fracland(k)*saverad
      pa%qfvfrow(ilk)=pa%qfvfrow(ilk)+clg%qfcfgat(k)*fracland(k)*saverad
      pa%rofrow (ilk)=pa%rofrow (ilk)+clg%rofgat (k)*fracland(k)*saverad
      pa%rofrol (ilk)=pa%rofrol (ilk)+clg%rofgat (k)*fracland(k)*savebeg
      pa%roforow(ilk)=pa%roforow(ilk)+clg%rofogat(k)*fracland(k)*saverad
      pa%roforol(ilk)=pa%roforol(ilk)+clg%rofogat(k)*fracland(k)*savebeg
      pa%rofsrow(ilk)=pa%rofsrow(ilk)+clg%rofsgat(k)*fracland(k)*saverad
      pa%rofbrow(ilk)=pa%rofbrow(ilk)+vgat%rofb(k)*fracland(k)*saverad
      pa%rofvrow(ilk)=pa%rofvrow(ilk)+clg%rofcgat(k)*fracland(k)*saverad
      pa%rofnrow(ilk)=pa%rofnrow(ilk)+clg%rofngat(k)*fracland(k)*saverad
      pa%rovgrow(ilk)=pa%rovgrow(ilk)+clg%rovggat(k)*fracland(k)*saverad
      pa%wtrvrow(ilk)=pa%wtrvrow(ilk)+clg%wtrcgat(k)*fracland(k)*saverad
      pa%wtrnrow(ilk)=pa%wtrnrow(ilk)+clg%wtrsgat(k)*fracland(k)*saverad
      pa%wtrgrow(ilk)=pa%wtrgrow(ilk)+clg%wtrggat(k)*fracland(k)*saverad
      pa%wtabrow(ilk)=pa%wtabrow(ilk)+clg%wtableGAT(k)*fracland(k)
      ilmorow(ilk)=ilmorow(ilk)+clg%ilmogat(k)*fracland(k)
      uerow  (ilk)=uerow  (ilk)+clg%uegat  (k)*fracland(k)*saverad
      pa%hblrow (ilk)=pa%hblrow (ilk)+clg%hblgat (k)*fracland(k)
      pa%qfslrol(ilk)=pa%qfslrol(ilk)+clg%qfsgat (k)*fracland(k)*savebeg
      pa%beglrol(ilk)=pa%beglrol(ilk)+factadd   *fracland(k)*savebeg
      pa%bwglrol(ilk)=pa%bwglrol(ilk)+clg%rofgat(k) *fracland(k)*savebeg
      !
      pa%rof3hrol(ilk)=pa%rof3hrol(ilk)+clg%rofgat (k)*fracland(k)*save3hr

      pa%qfnrol (ilk)=pa%qfnrol (ilk)+clg%qfngat (k)*fracland(k)
      pa%qfvfrol(ilk)=pa%qfvfrol(ilk)+clg%qfcfgat(k)*fracland(k)
    end do
    !
    !        * calculate wgl/wgf and invariant ignd fields.
    !
    do l=1,ignd
      do k=1,nml
        !
        ilk = ilmos(k)
        pa%dzgrow (ilk,l) = pa%dzgrow (ilk,l)+clg%dlzwgat(k,l)*fracland(k)
        pa%porgrow(ilk,l) = pa%porgrow(ilk,l)+clg%thpgat(k,l)*fracland(k)
        pa%porfrow(ilk,l) = pa%porfrow(ilk,l)+clg%thporfgat(k,l)*fracland(k)
        pa%fcaprow(ilk,l) = pa%fcaprow(ilk,l)+clg%thfcgat(k,l)*fracland(k)
        pa%wgfrow (ilk,l) = pa%wgfrow (ilk,l)+clg%thicgat(k,l)*clg%dlzwgat(k,l)*rhoice*fracland(k)
        pa%wglrow (ilk,l) = pa%wglrow (ilk,l)+clg%thlqgat(k,l)*clg%dlzwgat(k,l)*rhow*fracland(k)
      end do
    end do ! loop 410
    !
    !        * calculate diagnostic ican+1 fields to be used else where in physics.
    !
    do l=1,icanp1
      do k=1,nml
        !
        ilk = ilmos(k)
        fcanrow(ilk,l) = fcanrow(ilk,l)+clg%fcangat(k,l)*fracland(k)
        lnz0row(ilk,l) = lnz0row(ilk,l)+clg%lnz0gat(k,l)*fracland(k)
      end do
    end do ! loop 412
    !
    !        * calculation of soil moisture and bare soil fraction for dust source.
    !        * for purposes of dust generation, snow-covered bare ground treated
    !        * as "VEGETATION", ie no generation.
    !        * bound soil moisture fraction to take into account additional
    !        * ponded water stored in thlq(1).
    !
    do k=1,nml
      bsf=clg%fg(k)
      if (clg%fcangat(k,1)+clg%fcangat(k,2)>0.75) then
        bsf=0.
      end if

      if (clg%thpgat(k,1)>0.) then
        smf=max(0.,min((clg%thlqgat(k,1)+clg%thicgat(k,1))/clg%thpgat(k,1),1.))
      else
        smf=0.
      end if
      ilk = ilmos(k)
      bsfrac (ilk)=bsfrac (ilk) + bsf       *fracland(k)
      smfrac (ilk)=smfrac (ilk) + smf       *fracland(k)
      gtrowl (ilk)=gtrowl (ilk) + clg%gtgat  (k)*fracland(k)
      snorowl(ilk)=snorowl(ilk) + clg%snogat (k)*fracland(k)
      cdml   (ilk)=cdml   (ilk) + clg%cdmgat (k)*fracland(k)
      fnrol  (ilk)=fnrol  (ilk) + clg%fsnogat(k)*fracland(k)
      fcrol  (ilk)=fcrol  (ilk) + clg%fc     (k)*fracland(k)
      fgrol  (ilk)=fgrol  (ilk) + clg%fg     (k)*fracland(k)
      fcsrol (ilk)=fcsrol (ilk) + clg%fcs    (k)*fracland(k)
      fgsrol (ilk)=fgsrol (ilk) + clg%fgs    (k)*fracland(k)
    end do ! loop 415
    !
    do k=1,nml
      bsf=clg%fg(k)
      ilk = ilmos(k)
      if (clg%fcangat(k,1)+clg%fcangat(k,2)>0.75) then
        bsf=0.
      end if
      !
      if (bsfrac(ilk)>0.) then
        farea=bsf/bsfrac(ilk)
      else
        farea=0.
      end if
      !
      gtrowbs(ilk) = gtrowbs(ilk) + clg%gtbs(k)*farea
      vmodsbsk     = sqrt(clg%sfcubs(k)**2 + clg%sfcvbs(k)**2 + gustrol(ilk)**2)
      vmodsbs(ilk) = vmodsbs(ilk) + vmodsbsk     *farea
      ustarbs(ilk) = ustarbs(ilk) + clg%ustarbs(k)*farea
    end do

  end if ! end conditional nml > 0

  end associate

end subroutine classic_interface
