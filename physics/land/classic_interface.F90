!> \file
!> \brief Interface routine to CLASSIC
!!
!! @author E. Chan
!

subroutine classic_interface(pa, hfsrol, hflrol, qfsrol, hfsrot, cdmrot,      &
                             qgrot, qfsrot, qgrow, cdhrow, cdmrow, efrow,     &
                             fcrol, fgrol, fcsrol, fgsrol,                    &
                             sfctrow, sfcqrow, sfcurow, sfcvrow, sfchrow,     &
                             znrol, hmfnrol, ilmorow, uerow,                  &
                             ulrow, vlrow, vmodl, gustrol, co2row,            &
                             dlonrow, bsfrac, smfrac, gtrowl, snorowl, fnrol, &
                             vmodsbs, gtrowbs, ustarbs, cdml,                 &
                             fcanrow, lnz0row, tarow, qarow,                  & 
                             zrfmrow, zrfhrow, prerow, smltrol, presrow,      & 
                             radj, arearow, depbrow, zdmrow, zdhrow, zbldrow, &
                             vpdrow, tadprow, padrrow, rhoarow, rhsirow,      &
                             rpcprow, trpcrow, spcprow, tspcrow,              &
                             lfsdbrot, lfsfbrot, lfssbrot,                    &
                             kstart, kount, gmt, delt, iday, il1, il2, jlat,  &
                             savebeg, saverad, save3hr,                       &
                             asvdrot, asidrot,                                &
                             pregat)                                          ! Used in lakes/oceans components ...
                             !vddprox, vdsfrox, switch_gas_chem)              ! For gas-phase chemistry, not supported yet.

  !****************************************************************************
  ! Interface to call CLASSIC:
  !   Canadian Land Surface Scheme Including Biogeochemical Cycles
  !   by setting and/or mapping CLASSIC variables to CanAM equivalents.
  !****************************************************************************
  !
  ! FLAG: gas-phase chemistry routine (vdep2) NOT called/supported yet ...
  !
  use agcm_types_mod,  only: phys_arrays_type

  use psizes_19
  use phys_parm_defs,  only : ap_drngat
  use phys_consts,     only : pi, daylnt
  use hydcon,          only : rhow, rhoice, clhmlt
  !use chem_params_mod, only : nvdep
  !use vdep_mod,        only : vdep2

  use mainCore,           only : main_core_driver
  use classicParams,      only : rsmn, qa50, vpda, vpdb, psga, psgb, delt_ => delt
  use ctemStateVars,      only : vrot, vgat, tracer, c_switch, ctem_tile, initRowVarsBioGeoChem, resetMosaicAccum
  use classStateVars,     only : class_gat, class_rot, initRowVarsPhysics
  use landuseChange,      only : initializeLandCover
  use classGatherScatter, only : classGatherPrep
  use generalUtils,       only : findDaylength, findPermafrostVars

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
  real, intent(in), dimension(ilg) :: radj       !< Latitude \f$[radians]\f$
  real, intent(in), dimension(ilg) :: arearow    !< Variable description\f$[units]\f$

  real, intent(in), dimension(ilg) :: zrfmrow    !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: zrfhrow    !< Variable description\f$[units]\f$

  real, intent(in), dimension(ilg) :: ulrow      !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: vlrow      !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: tarow      !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: qarow      !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: presrow    !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: prerow     !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: dlonrow    !< Variable description\f$[units]\f$

  real, intent(in), dimension(ilg) :: vmodl      !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: gustrol    !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: co2row     !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: depbrow      !< Variable description\f$[units]\f$
  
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
  real, intent(inout), dimension(ilg,im) :: hfsrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,im) :: qfsrot !< Variable description\f$[units]\f$
  !
  !     * land surface diagnostic variables.
  !
  real, intent(inout), dimension(ilg) :: cdhrow  !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cdmrow  !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: hfsrol  !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: hflrol  !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: qfsrol  !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: efrow   !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: qgrow   !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: sfctrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: sfcurow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: sfcvrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: sfcqrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: sfchrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: fcrol   !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: fgrol   !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: fgsrol  !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: fcsrol  !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: ilmorow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: uerow   !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: hmfnrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: znrol   !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: smltrol !< Variable description\f$[units]\f$
  !
  !     * arrays used for other purposes in physics.
  !
  real, intent(inout), dimension(ilg,icanp1)  :: fcanrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,icanp1)  :: lnz0row !< Variable description\f$[units]\f$

  real, intent(inout), dimension(ilg) :: bsfrac  !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: smfrac  !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: gtrowl  !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: snorowl !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: fnrol   !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: vmodsbs !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: gtrowbs !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: ustarbs !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cdml    !< Variable description\f$[units]\f$

  real, intent(inout), dimension(ilgm) :: pregat !<
  !
  !=============================================================================
  !
  real :: bsf
  real :: facg
  real :: factadd
  real :: farea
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
  real, dimension(ilg,ntld,ican) :: rsmnrot !<
  real, dimension(ilg,ntld,ican) :: qa50rot !<
  real, dimension(ilg,ntld,ican) :: vpdarot !<
  real, dimension(ilg,ntld,ican) :: vpdbrot !<
  real, dimension(ilg,ntld,ican) :: psgarot !<
  real, dimension(ilg,ntld,ican) :: psgbrot !<

  real, dimension(ilgm) :: smltgat !<
  !
  ! FLAG: needed for vdep2 (as well as other variables)?
  !real, dimension(ilgm) :: frainc !<
  !real, dimension(ilgm) :: fsnowc !<
  !
  !==================================================================
  !
  !     * CMIP output variables.
  !
  ! FLAG: need to map ...
  !real :: cvglgat(ilgm) !< Grid-averaged vegetation biomass in leaves
  !real :: cvgsgat(ilgm) !< Grid-averaged vegetation biomass in stem
  !real :: cvgrgat(ilgm) !< Grid-averaged vegetation in root
  !real :: cfnlgat(ilgm) !< Grid averaged leaf npp
  !real :: cfnsgat(ilgm) !< Grid averaged stem npp
  !real :: cfnrgat(ilgm) !< Grid averaged root npp
  !real :: ch4ngat(ilgm) !< Grid-averaged wetland methane emissions based on npp using specified wetlands
  !real :: cw2dgat(ilgm) !< Grid-averaged wetland methane emissions based on npp
  
  real :: fcolgat(ilgm)
  
  ! =================================================================================
  !     * CLASSIC local variables
  ! =================================================================================

  integer :: runyr        !< Year of the model run (counts up starting with readMetStartYear continously, even if metLoop > 1)
  integer :: nday         !< number of short (physics) timesteps in one day. e.g., if physics timestep is 15 min this is 48.
  integer :: ncount       !< counter for daily averaging
  integer :: lastDOY      !< Initialized to 365 days, can be overwritten later is leap = true and it is a leap year.
  logical :: leapnow      !< Leap year flag.
  integer :: N            !< timestep counter

  real, dimension(ilg,im)   :: xdiffusrot !<
  real, dimension(ilg,ntld) :: co2rot             !< Variable description\f$[units]\f$

  real, dimension(ilg,ntld) :: veg_mask

  ! =================================================================================

  ! FLAG: nml, ilmos, jlmos (needed below) are computed in gatprep/classGatherPrep  
  !       which has been moved here instead of in main_core_driver. 

  !call classGatherPrep(class_gat%ilmos,class_gat%jlmos,pa%farerot,nml,1,ntld,im,ilg,ilgm,il1,il2)
  call classGatherPrep(class_gat%ilmos,class_gat%jlmos,pa%farerot(:,1:ntld),nml,1,ntld,ntld,ilg,ilgl,il1,il2)

  if (nml > 0) then 

    !> FLAG: The CLASSIC timestep counter N is set to 0, which is used in main_core_driver to execute code
    !!       at the beginning of an offline run. 
  
    if ( kount == kstart ) then
      N = 0
      !> Initialize variables in preparation for the run
      call initRowVarsBioGeoChem
      call initRowVarsPhysics    ! FLAG: is this needed?
      call resetMosaicAccum
    else
      N = 1
    end if
  
    !> The daily averaging counter NCOUNT is set to 1, and the total number of
    !! timesteps in the day NDAY is calculated as the number of seconds
    !! in a day (86400) divided by the timestep length DELT.
    !! For CanAM, it only matters when ncount == nday in main_core_driver so that CTEM
    !! runs at the end of a day. 
  
    nday = daylnt/nint(delt)
  
    if (gmt==daylnt-delt) then
      ncount = nday
    else
      ncount = 1
    end if
  
    leapnow = .false.
    lastDOY = 365
  
    ! FLAG: CLASS/CTEM sets prescribed wetland fractions to 0 and is gathered to wetfgat.
    !       CLASSIC offline reads in only a single value (for grid cell) and sets the gat version to the same value 
    !       for all tiles and then is scattered to the row version (2D - nlat,nmos).
    !       So wetfrot is passed in (set to 0 in getcteman2), but is not used for now.
    !       Instead, the equivalent gathered version for CLASSIC is set to -9999 here. Will need to revisit if input changes.
  
    vgat%wetfrac_pres = - 9999. !< If transientOBSWETF or fixedYearOBSWETF != -9999 this variable will be overwritten with
                                !! real wetland fractions. Otherwise the negative is used as a switch so the dynamic
                                !! wetland extent is used instead of the prescribed.
  
    ! FLAG: The year of the model run for CanAM is available via the modl.dat namelist (iyear). 
    !       It is read in via ingcm12 and placed in the common block "keeptim". 
    !       Since common blocks are being replaced, perhaps wait until iyear is available via a module.
    !       Until then, the simplest is to set readMetStartYear (in CLASSIC_PARM) to the same as iyear in modl.dat.
    runyr = c_switch%readMetStartYear
  
    ! =================================================================================
    ! Assign CLASSIC variables to equivalent CanAM variables.
    ! =================================================================================
  
    ! Variables set in this section are stored via derived types defined in modules, Although they are not used
    ! explicitly in this routine, they need to initialized before being used in other routines.
  
    ! Set delt used in CLASSIC routines.
    delt_ = delt 

    do l=1,ican
      rsmnrot(:,:,l) = rsmn(l)
      qa50rot(:,:,l) = qa50(l)
      vpdarot(:,:,l) = vpda(l)
      vpdbrot(:,:,l) = vpdb(l)
      psgarot(:,:,l) = psga(l)
      psgbrot(:,:,l) = psgb(l)
    end do
  
    class_rot%rsmnrot = rsmnrot
    class_rot%qa50rot = qa50rot
    class_rot%vpdarot = vpdarot
    class_rot%vpdbrot = vpdbrot
    class_rot%psgarot = psgarot
    class_rot%psgbrot = psgbrot
  
    ! Not set in CLASSIC (or used due to typical setting of switches in job options).
    class_rot%paidrot = 1.0             !< real, dimension(ilg,ntld,ican) : 
    class_rot%hgtdrot = 1.0             !< real, dimension(ilg,ntld,ican) : 
    class_rot%acvdrot = 1.0             !< real, dimension(ilg,ntld,ican) : 
    class_rot%acidrot = 1.0             !< real, dimension(ilg,ntld,ican) : 
     
    class_rot%xslprot = 1.0             !< real, dimension(ilg,ntld) : 
    class_rot%grkfrot = 1.0             !< real, dimension(ilg,ntld) : 
    class_rot%wfsfrot = 1.0             !< real, dimension(ilg,ntld) : 
    class_rot%wfcirot = 1.0             !< real, dimension(ilg,ntld) : 
    class_rot%agvdrot = 1.0             !< real, dimension(ilg,ntld) : 
    class_rot%agidrot = 1.0             !< real, dimension(ilg,ntld) : 
    class_rot%zplgrot = 1.0             !< real, dimension(ilg,ntld) : 
    class_rot%zplsrot = 1.0             !< real, dimension(ilg,ntld) : 
  
    class_rot%dlonrow = dlonrow
    class_rot%dlatrow = radj * 180./pi
  
    !! Store the index of the cell so that it can be used for a more informative error message
    !! during projected grid simulations. It is much easier to find the problematic cells this way.
    !> FLAG: No equivalent of jlat for lons ... but CLASSIC/abandonCell needs something ...
    class_rot%latIndexROW = jlat        !< real, dimension(:) : Index of grid cell being run on the input files grid (latitude)
    class_rot%lonIndexROW = 0           !< real, dimension(:) : Index of grid cell being run on the input files grid (longitude)
  
    !> The grid-average height for the momentum diagnostic variables, ZDMROW, and for the
    !! energy diagnostic variables, ZDHROW, respectively.
    class_rot%zdmrow = zdmrow
    class_rot%zdhrow = zdhrow
  
    !> ZRFMROW and ZRFHROW, the reference heights at which the momentum variables (wind speed) and energy variables
    !! (temperature and specific humidity) are provided.  In a run using atmospheric model forcing data, these heights
    !! would vary by time step, but for offline, it is set up to use field data, ZRFMROW and ZRFHROW
    !! refer to the measurement height of these variables, which is fixed.
    class_rot%zrfmrow = zrfmrow
    class_rot%zrfhrow = zrfhrow
  
    !> ZBLDROW, the atmospheric blending height.  Technically this variable depends on the length scale of the
    !! patches of roughness elements on the land surface, but this is difficult to ascertain.  Usually it is assigned a value of 50 m.
    !! But note that for CanAM, it is set to 100m (and passed in from sfcproc_land).
    class_rot%zbldrow = zbldrow
  
    ! From psizes_19.
    class_gat%delz = delz
    class_gat%zbot = zbot
  
    ! NB: Variables dimensioned with "im" include tiles for land, lake, and ocean (in that order) whereas the equivalent ones in CLASSIC 
    !     are dimensioned "nmos", which is only for land and is the same as ntld. So we need to map the tiles that only contain land.
    !     E.g. For fsvrot(ilg,im), need to map fsvrot(:,1:ntld) to the equivalent CLASSIC variable class_rot%FSVHROW.
  
    class_rot%fsvhrow = pa%fsvrot(:,1:ntld)           !< real, dimension(:,:) : visible shortwave radiation incident on a horizontal surface \f$[w m^{-2} ]\f$
    class_rot%fsihrow = pa%fsirot(:,1:ntld)           !< real, dimension(:,:) : near infrared shortwave radiation incident on a horizontal surface \f$[w m^{-2} ]\f$
    class_rot%fdlrot  = pa%fdlrot(:,1:ntld)           !< real, dimension(:,:) : downwelling longwave sky radiation \f$[w m^{-2} ]\f$
    class_rot%fsgrol  = pa%fsgrot(:,1:ntld)           !< real, dimension(:,:) : total shortwave radiation absorbed by land surface \f$[w m^{-2} ]\f$
    class_rot%flgrol  = pa%flgrot(:,1:ntld)           !< real, dimension(:,:) : total longwave radiation absorbed by land surface \f$[w m^{-2} ]\f$
    class_rot%fsdbrol = lfsdbrot(:,1:ntld,:)          !< real, dimension(:,:,:) : direct solar radiation in each modelled wavelength band  [w m-2]
    class_rot%fsfbrol = lfsfbrot(:,1:ntld,:)          !< real, dimension(:,:,:) : diffuse solar radiation in each modelled wavelength band  [w m-2]
    class_rot%fssbrol = lfssbrot(:,1:ntld,:)          !< real, dimension(:,:,:) : total solar radiation in each modelled wavelength band  [w m-2]
  
    class_rot%cszrow  = pa%cszrol                     !< real, dimension(:) : cosine of solar zenith angle [ ] 
  
    class_rot%ulrow   = ulrow                         !< real, dimension(:) : 
    class_rot%vlrow   = vlrow                         !< real, dimension(:) : 
    class_rot%vmodrow = vmodl                         !< real, dimension(:) :
    class_rot%gustrol = gustrol                       !< real, dimension(:) : 
  
    class_rot%tarow   = tarow                         !< real, dimension(:) : 
    class_rot%qarow   = qarow                         !< real, dimension(:) : 
    class_rot%prerow  = prerow                        !< real, dimension(:) : surface precipitation rate \f$[kg m^{-2} s^{-1} ]\f$ 
    class_rot%presrow = presrow                       !< real, dimension(:) : 
    class_rot%radjrow = radj                          !< real, dimension(:) : latitude of grid cell (positive north of equator) [rad] 
    
    ! FLAG: "classi" is called in "surface", with outputs passed into sfcproc_land and into this routine.
    !       It is the older version of "atmosphericVarsCalc", but the only difference is the computation of the saturated vapor pressure. 
    !       Note that some of the outputs are also passed into lakes/ocean routines, which is why it is called in "surface".
    !
    !       For now, and for consistency, continue to use "classi" in "surface" and pass in the "classi" outputs. 
    !       Note that "atmosphericVarsCalc" is called in "main_core_driver". This means that ipcp is set to 4 in "surface", 
    !       so the ipcp switch that is read in from CLASSIC_PARM namelist is not actually used. 
    !
    !       Consider: Using "phys_options%agcm_classic" to switch between the two routines in "surface" until "class_ctem" is no longer needed.
  
    class_rot%vpdrow  = vpdrow                        !< real, dimension(:) : 
    class_rot%tadprow = tadprow                       !< real, dimension(:) : 
    class_rot%padrrow = padrrow                       !< real, dimension(:) : 
    class_rot%rhoarow = rhoarow                       !< real, dimension(:) : 
    class_rot%rhsirow = rhsirow                       !< real, dimension(:) : 
    class_rot%rpcprow = rpcprow                       !< real, dimension(:) :
    class_rot%trpcrow = trpcrow                       !< real, dimension(:) : 
    class_rot%spcprow = spcprow                       !< real, dimension(:) :
    class_rot%tspcrow = tspcrow                       !< real, dimension(:) : 
    
    class_rot%fclorow = pa%cldarol                    !< real, dimension(:) : 
    class_rot%depbrow = depbrow                       !< real, dimension(:) : 

    class_rot%albsrot = pa%anrot(:,1:ntld)            !< real, dimension(:,:) : 
    class_rot%cmairot = pa%mvrot                      !< real, dimension(:,:) : 
    class_rot%grorot  = pa%ttrot                      !< real, dimension(:,:) : 
    class_rot%qacrot  = pa%qavrot                     !< real, dimension(:,:) : 
    class_rot%rcanrot = pa%wvlrot                     !< real, dimension(:,:) : 
    class_rot%rhosrot = pa%rhonrot(:,1:ntld)          !< real, dimension(:,:) : 
    class_rot%scanrot = pa%wvfrot                     !< real, dimension(:,:) : 
    class_rot%snorot  = pa%snorot(:,1:ntld)           !< real, dimension(:,:) : 
    class_rot%tacrot  = pa%tavrot                     !< real, dimension(:,:) : 
    class_rot%tbasrot = pa%tbasrot                    !< real, dimension(:,:) : 
    class_rot%tcanrot = pa%tvrot                      !< real, dimension(:,:) : 
    class_rot%tpndrot = pa%tpndrot                    !< real, dimension(:,:) : 
    class_rot%tsnorot = pa%tnrot(:,1:ntld)            !< real, dimension(:,:) : 
    class_rot%wsnorot = pa%wsnorot(:,1:ntld)          !< real, dimension(:,:) : 
    class_rot%zpndrot = pa%zpndrot                    !< real, dimension(:,:) : 
    class_rot%refrot  = pa%refrot(:,1:ntld)           !< real, dimension(:,:) : snow grain size (for isnoalb=1 option)  [m] 
    class_rot%bcsnrot = pa%bcsnrot(:,1:ntld)          !< real, dimension(:,:) : 
    class_rot%asidrot = asidrot(:,1:ntld)             !< real, dimension(:,:) : 
    class_rot%asvdrot = asvdrot(:,1:ntld)             !< real, dimension(:,:) : 
  
    ! Although drnrot is passed in, it isn't used. In class_ctem, drnrot is gathered
    ! to drngat but overwritten with ap_drngat (set in PHYS_PARM). 
    ! Here, drnrot is set to ap_drngat so that it will be gathered correctly by CLASSIC.
    class_rot%drnrot  = ap_drngat                     !< real, dimension(:,:) : 
  
    class_rot%farerot  = pa%farerot(:,1:ntld)         !< real, dimension(:,:) : fractional coverage of mosaic tile on modelled area 
  
    !     * arrays to calculate soil albedo.
    class_rot%algwvrot = pa%algwvrot                  !< real, dimension(:,:) : 
    class_rot%algwnrot = pa%algwnrot                  !< real, dimension(:,:) : 
    class_rot%algdvrot = pa%algdvrot                  !< real, dimension(:,:) : 
    class_rot%algdnrot = pa%algdnrot                  !< real, dimension(:,:) : 
  
    class_rot%cdmrot   = cdmrot(:,1:ntld)             !< real, dimension(:,:) : 
    class_rot%fsnorot  = pa%fnrot(:,1:ntld)           !< real, dimension(:,:) : 
    class_rot%gtrot    = pa%gtrot(:,1:ntld)           !< real, dimension(:,:) : diagnosed effective surface black-body temperature [k] 
    class_rot%hfsrot   = hfsrot(:,1:ntld)             !< real, dimension(:,:) : 
    class_rot%sdeprot  = pa%dpthrot                   !< real, dimension(:,:) : depth to bedrock in the soil profile 
    class_rot%socirot  = pa%socirot                   !< real, dimension(:,:) : 
    class_rot%qfsrot   = qfsrot(:,1:ntld)             !< real, dimension(:,:) : 
    class_rot%qgrot    = qgrot(:,1:ntld)              !< real, dimension(:,:) : 
  
    ! FLAG: tgrot needs to be r8, even when code is compiled for 32-bit.
    class_rot%TBARROT = pa%tgrot                      !< real(r8), dimension(:,:,:) : 
  
    class_rot%igdrrot = nint(pa%igdrrot)              !< integer, dimension(:,:) : 
    class_rot%isndrot = nint(pa%isndrot)              !< integer, dimension(:,:,:) : 

    class_rot%thicrot = pa%thicrot                    !< real, dimension(:,:,:) : 
    class_rot%thlqrot = pa%thlqrot                    !< real, dimension(:,:,:) : 
    class_rot%birot   = pa%birot                      !< real, dimension(:,:,:) : 
    class_rot%dlzwrot = pa%dlzwrot                    !< real, dimension(:,:,:) : permeable thickness of soil layer [m] 
    class_rot%grksrot = pa%grksrot                    !< real, dimension(:,:,:) : 
    class_rot%hcpsrot = pa%hcpsrot                    !< real, dimension(:,:,:) : 
    class_rot%sandrot = pa%sandrot                    !< real, dimension(:,:,:) : percentage sand content of soil 
    class_rot%clayrot = pa%clayrot                    !< real, dimension(:,:,:) : percentage clay content of soil 
    class_rot%orgmrot = pa%orgmrot                    !< real, dimension(:,:,:) : percentage organic matter content of soil 
    class_rot%psisrot = pa%psisrot                    !< real, dimension(:,:,:) : 
    class_rot%psiwrot = pa%psiwrot                    !< real, dimension(:,:,:) : 
    class_rot%tcsrot  = pa%tcsrot                     !< real, dimension(:,:,:) : 
    class_rot%thfcrot = pa%thfcrot                    !< real, dimension(:,:,:) : 
    class_rot%thmrot  = pa%thmrot                     !< real, dimension(:,:,:) : residual soil liquid water content remaining after freezing or evaporation \f$[m^3 m^{-3} ]\f$ 
    class_rot%thprot  = pa%porgrot                    !< real, dimension(:,:,:) : 
    class_rot%thrrot  = pa%thrrot                     !< real, dimension(:,:,:) : 
    class_rot%thrarot = pa%thrarot                    !< real, dimension(:,:,:) : 
    class_rot%zbtwrot = pa%zbtwrot                    !< real, dimension(:,:,:) : 
    class_rot%thlwrot = pa%thlwrot                    !< real, dimension(:,:,:) : 
  
    class_rot%cmasrot = pa%cmasrot                    !< real, dimension(:,:,:) : 
    class_rot%pamnrot = pa%lamnrot                    !< real, dimension(:,:,:) : 
    class_rot%pamxrot = pa%lamxrot                    !< real, dimension(:,:,:) : 
    class_rot%rootrot = pa%rootrot                    !< real, dimension(:,:,:) : 
    class_rot%alicrot = pa%alicrot                    !< real, dimension(:,:,:) : 
    class_rot%alvcrot = pa%alvcrot                    !< real, dimension(:,:,:) : 
    class_rot%lnz0rot = pa%lnz0rot                    !< real, dimension(:,:,:) : 
    class_rot%tsfsrot = pa%tsfsrot                    !< real, dimension(:,:,:) : 
  
    ! Convert arearow in m2 to km2.
    vrot%grclarearow  = arearow * 1.0e-06             !< real, dimension(:) : 
  
    vrot%lfstatus = nint(pa%leafsrot)                 !< integer, dimension(:,:,:) : 
    vrot%pandays  = nint(pa%posphrot)                 !< integer, dimension(:,:,:) : 
    vrot%bleafmas = pa%bleafcrot                      !< real, dimension(:,:,:) :! 
  
    vrot%zolnc    = pa%zolncrot                       !< real, dimension(:,:,:) : 
    vrot%ailc     = pa%ailcrot                        !< real, dimension(:,:,:) : 
    vrot%ailcg    = pa%ailcgrot                       !< real, dimension(:,:,:) : 
   
    vrot%co2i1cg  = pa%co2cg1rot                      !< real, dimension(:,:,:) : 
    vrot%co2i1cs  = pa%co2cs1rot                      !< real, dimension(:,:,:) : 
    vrot%co2i2cg  = pa%co2cg2rot                      !< real, dimension(:,:,:) : 
    vrot%co2i2cs  = pa%co2cs2rot                      !< real, dimension(:,:,:) : 
  
    vrot%slai     = pa%slairot                        !< real, dimension(:,:,:) : 
    vrot%ailcb    = pa%ailcbrot                       !< real, dimension(:,:,:) : 
    vrot%grwtheff = pa%growtrot                       !< real, dimension(:,:,:) : 
    vrot%lystmmas = pa%lastsrot                       !< real, dimension(:,:,:) : 
    vrot%lyrotmas = pa%lastrrot                       !< real, dimension(:,:,:) : 
  
    vrot%tymaxlai = pa%thisylrot                      !< real, dimension(:,:,:) : 
    vrot%vgbiomas = pa%cvegrot                        !< real, dimension(:,:) : 
    vrot%gavgltms = pa%cdebrot                        !< real, dimension(:,:) : 
    vrot%gavgscms = pa%chumrot                        !< real, dimension(:,:) : 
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
   
    ! FLAG: is this needed -- CLASSIC doesn't appear to use it for input?
    vrot%nbp =     pa%fcolrot                         !< real, dimension(:,:) : 
   
    vrot%rothrlos = pa%roothrot                       !< real, dimension(:,:,:) : 
   
    vrot%alvsctm  = pa%calvcrot                       !< real, dimension(:,:,:) : 
    vrot%paic     = pa%paicrot                        !< real, dimension(:,:,:) : 
    vrot%slaic    = pa%slaicrot                       !< real, dimension(:,:,:) : 
    vrot%alirctm  = pa%calicrot                       !< real, dimension(:,:,:) : 
    vrot%cfluxcg  = pa%cfluxcgrot                     !< real, dimension(:,:) : 
    vrot%cfluxcs  = pa%cfluxcsrot                     !< real, dimension(:,:) : 
   
    ! New input variables for CLASSIC.
    ! FLAG: Should isolate variables needed for Ncycle into if-block.
  
    class_rot%maxAnnualActLyrROT = pa%maxAnnActLyrrot !< real, dimension(:,:) : Active layer depth maximum over the e-folding period specified by parameter eftime (m). 
    vrot%anndefct          = pa%anndefctrot           !< real, dimension(:,:) : 
    vrot%annpcp            = pa%annpcprot             !< real, dimension(:,:) : 
    vrot%aridity           = pa%aridityrot            !< real, dimension(:,:) : 
    vrot%annsrpls          = pa%annsrplsrot           !< real, dimension(:,:) : 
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
    vrot%defctmon          = pa%defctmonrot           !< real, dimension(:,:) : 
    vrot%dmoss             = pa%dmossrot              !< real, dimension(:,:) : 
    vrot%dry_season_length = pa%dryseason_lenrot      !< real, dimension(:,:) : 
    vrot%gdd5              = pa%gdd5rot               !< real, dimension(:,:) : 
    vrot%colddays_harvest  = nint(pa%colddays_harvrot)!< integer, dimension(:,:) :
    vrot%colddays_leaffall = nint(pa%colddays_lfalrot)!< integer, dimension(:,:) :
    vrot%flhrloss_ns       = pa%flhrloss_nsrot        !< real, dimension(:,:,:) :
    vrot%flhrloss_s        = pa%flhrloss_srot         !< real, dimension(:,:,:) :
    vrot%lygleafmasmax     = pa%lygleafmasmaxrot      !< real, dimension(:,:,:) :
    vrot%lyrootmassmax     = pa%lyrootmassmaxrot      !< real, dimension(:,:,:) :
    vrot%lystemmassmax     = pa%lystemmassmaxrot      !< real, dimension(:,:,:) :
    vrot%ipeatland         = nint(pa%ipeatlandrot)    !< integer, dimension(:,:) :
    vrot%nbleafmas         = pa%nbleafmasrot          !< real, dimension(:,:,:) :
    vrot%ngleafmas_ns      = pa%ngleafmas_nsrot       !< real, dimension(:,:,:) :
    vrot%ngleafmas_s       = pa%ngleafmas_srot        !< real, dimension(:,:,:) :
    vrot%nlitrmass         = pa%nlitrmassrot          !< real, dimension(:,:,:) :
    vrot%nh4_mass          = pa%nh4_massrot           !< real, dimension(:,:,:) :
    vrot%no3_mass          = pa%no3_massrot           !< real, dimension(:,:,:) :
    vrot%nrootmass_ns      = pa%nrootmass_nsrot       !< real, dimension(:,:,:) :! 
    vrot%nrootmass_s       = pa%nrootmass_srot        !< real, dimension(:,:,:) :
    vrot%soilnmas          = pa%soilnmasrot           !< real, dimension(:,:,:) :
    vrot%nstemmass_ns      = pa%nstemmass_nsrot       !< real, dimension(:,:,:) :
    vrot%nstemmass_s       = pa%nstemmass_srot        !< real, dimension(:,:,:) :
    vrot%srplsmon          = pa%srplsmonrot           !< real, dimension(:,:) : 
    vrot%tcoldm            = pa%tcoldmrot             !< real, dimension(:,:) : 
    vrot%twarmm            = pa%twarmmrot             !< real, dimension(:,:) : 
  
    tracer%BLeafMassrot    = pa%tracBLeafMassrot      !< real, dimension(:,:,:) :   Tracer mass in the brown leaf pool for each of the CTEM pfts, \f$kg c/m^2\f$
    tracer%GLeafMassrot    = pa%tracGLeafMassrot      !< real, dimension(:,:,:) :   Tracer mass in the green leaf pool for each of the CTEM pfts, \f$kg c/m^2\f$
    tracer%LitrMassrot     = pa%tracLitrMassrot       !< real, dimension(:,:,:,:) : Tracer mass in the litter pool for each of the CTEM pfts + bareground and LUC products, \f$kg c/m^2\f$
    tracer%MossLitrMassrot = pa%tracMosLtrMasrot      !< real, dimension(:,:) :     Tracer mass in moss litter, \f$kg C/m^2\f$
    tracer%MossCMassrot    = pa%tracMossCMassrot      !< real, dimension(:,:) :     Tracer mass in moss biomass, \f$kg C/m^2\f$
    tracer%RootMassrot     = pa%tracRootMassrot       !< real, dimension(:,:,:) :   Tracer mass in the roots for each of the CTEM pfts, \f$kg c/m^2\f$
    tracer%SoilCMassrot    = pa%tracSoilCMassrot      !< real, dimension(:,:,:,:) : Tracer mass in the soil carbon pool for each of the CTEM pfts + bareground and LUC products, \f$kg c/m^2\f$
    tracer%StemMassrot     = pa%tracStemMassrot       !< real, dimension(:,:,:) :   Tracer mass in the stem for each of the CTEM pfts, \f$kg c/m^2\f$

    ! The following sums are normally done in modelStateDrivers, which is only called when running CLASSIC offline.

    vrot%gleafmas = vrot%gleafmas_ns + vrot%gleafmas_s
    vrot%stemmass = vrot%stemmass_ns + vrot%stemmass_s
    vrot%rootmass = vrot%rootmass_ns + vrot%rootmass_s
    vrot%flhrloss = vrot%flhrloss_ns + vrot%flhrloss_s

    if (c_switch%Ncycle_on) then
      vrot%ngleafmas = vrot%ngleafmas_ns + vrot%ngleafmas_s
      vrot%nstemmass = vrot%nstemmass_ns + vrot%nstemmass_s
      vrot%nrootmass = vrot%nrootmass_ns + vrot%nrootmass_s
    end if

    ! FLAG: Consider moving this section to after the call to main_core_driver. 
    !       The only variable used before the call is emisgat and the full derived type name can be used instead.
  
    associate( &
      ilmos   => class_gat%ilmos,                   & !< integer, dimension(:) : index of gridcell corresponding to current element of gathered vector of land surface variables [ ]
      jlmos   => class_gat%jlmos,                   & !< integer, dimension(:) : index of mosaic tile corresponding to current element of gathered vector of land surface variables [ ]
      thlqgat => class_gat%thlqgat,                 & !< real, dimension(:,:) : volumetric liquid water content of soil layers \f$[m^3 m^{-3} ]\f$ 
      thicgat => class_gat%thicgat,                 & !< real, dimension(:,:) : volumetric frozen water content of soil layers \f$[m^3 m^{-3} ]\f$ 
      fngat   => class_gat%fsnogat,                 & !< real, dimension(:) :   diagnosed fractional snow coverage [ ] 
      snogat  => class_gat%snogat,                  & !< real, dimension(:) :   mass of snow pack [kg m^{-2} ]\f$ 
      gtgat   => class_gat%gtgat,                   & !< real, dimension(:) :   diagnosed effective surface black-body temperature [k] 
      emisgat => class_gat%emisgat,                 & !< real, dimension(:) : 
      gflxgat => class_gat%gflxgat,                 & !< real, dimension(:,:) : heat conduction between soil layers \f$[w m^{-2} ]\f$ 
      gsnogat => class_gat%gsnow,                   & !< real, dimension(:) :   diagnostic heat flux at snow surface for use in cccma black carbon deposition scheme \f$[w m^{-2}]\f$ 
      sfcubsgat  => class_gat%sfcubs,               & !< real, dimension(:) : 
      sfcvbsgat  => class_gat%sfcvbs,               & !< real, dimension(:) : 
      gtrowbsgat => class_gat%gtbs,                 & !< real, dimension(:) : 
      ustarbsgat => class_gat%ustarbs,              & !< real, dimension(:) : 
      fcangat => class_gat%fcangat,                 & !< real, dimension(:,:) : maximum fractional coverage of modelled area by vegetation category [ ] 
      lnz0gat => class_gat%lnz0gat,                 & !< real, dimension(:,:) : natural logarithm of maximum roughness length of vegetation category [ ] 
      porggat => class_gat%thpgat,                  & !< real, dimension(:,:) : pore volume in soil layer \f$[m^3 m^{-3} ]\f$ 
      dlzwgat => class_gat%dlzwgat,                 & !< real, dimension(:,:) : permeable thickness of soil layer [m] 
      thfcgat => class_gat%thfcgat,                 & !< real, dimension(:,:) : field capacity \f$[m^3 m^{-3} ]\f$ 
      gustgat => class_gat%gustgat,                 & !< real, dimension(:) : 
  
      cdhgat  => class_gat%cdhgat,                  & !< real, dimension(:) : surface drag coefficient for heat [ ] 
      cdmgat  => class_gat%cdmgat,                  & !< real, dimension(:) : surface drag coefficient for momentum [ ] 
      hfsgat  => class_gat%hfsgat,                  & !< real, dimension(:) : diagnosed total surface sensible heat flux over modelled area \f$[w m^{-2} ]\f$ 
      tfxgat  => class_gat%tfxgat,                  & !< real, dimension(:) : product of surface drag coefficient, wind speed and surface-air temperature difference \f$[k m s^{-1} ]\f$ 
      hflgat  => class_gat%qevpgat,                 & !< real, dimension(:) : diagnosed total surface latent heat flux over modelled area \f$[w m^{-2} ]\f$ 
      qfsgat  => class_gat%qfsgat,                  & !< real, dimension(:) : diagnosed total surface water vapour flux over modelled area \f$[kg m^{-2} s^{-1} ]\f$ 
      qfxgat  => class_gat%qfxgat,                  & !< real, dimension(:) : product of surface drag coefficient, wind speed and surface-air specific humidity difference \f$[m s^{-1} ]\f$ 
      petgat  => class_gat%petgat,                  & !< real, dimension(:) : diagnosed potential evapotranspiration \f$[kg m^{-2} s^{-1} ]\f$ 
      gagat   => class_gat%gagat,                   & !< real, dimension(:) : diagnosed product of drag coefficient and wind speed over modelled area \f$[m s^{-1} ]\f$ 
      efgat   => class_gat%efgat,                   & !< real, dimension(:) : evaporation efficiency at ground surface [ ] 
      qggat   => class_gat%qggat,                   & !< real, dimension(:) : diagnosed surface specific humidity \f$[kg kg^{-1} ]\f$ 
      sfctgat => class_gat%sfctgat,                 & !< real, dimension(:) : diagnosed screen-level air temperature [k] 
      sfcugat => class_gat%sfcugat,                 & !< real, dimension(:) : diagnosed anemometer-level zonal wind \f$[m s^{-1} ]\f$ 
      sfcvgat => class_gat%sfcvgat,                 & !< real, dimension(:) : diagnosed anemometer-level meridional wind \f$[m s^{-1} ]\f$ 
      sfcqgat => class_gat%sfcqgat,                 & !< real, dimension(:) : diagnosed screen-level specific humidity \f$[kg kg^{-1} ]\f$ 
      sfchgat => class_gat%sfrhgat,                 & !< real, dimension(:) : 
      fsgvgat => class_gat%fsgvgat,                 & !< real, dimension(:) : diagnosed net shortwave radiation on vegetation canopy \f$[w m^{-2} ]\f$ 
      fsgngat => class_gat%fsgsgat,                 & !< real, dimension(:) : diagnosed net shortwave radiation at snow surface \f$[w m^{-2} ]\f$ 
      fsgggat => class_gat%fsgggat,                 & !< real, dimension(:) : diagnosed net shortwave radiation at soil surface \f$[w m^{-2} ]\f$ 
      flgvgat => class_gat%flgvgat,                 & !< real, dimension(:) : diagnosed net longwave radiation on vegetation canopy \f$[w m^{-2} ]\f$ 
      flgngat => class_gat%flgsgat,                 & !< real, dimension(:) : diagnosed net longwave radiation at snow surface \f$[w m^{-2} ]\f$ 
      flgggat => class_gat%flgggat,                 & !< real, dimension(:) : diagnosed net longwave radiation at soil surface \f$[w m^{-2} ]\f$ 
      hfsvgat => class_gat%hfscgat,                 & !< real, dimension(:) : diagnosed sensible heat flux on vegetation canopy \f$[w m^{-2} ]\f$ 
      hfsngat => class_gat%hfssgat,                 & !< real, dimension(:) : diagnosed sensible heat flux at snow surface \f$[w m^{-2} ]\f$ 
      hfsggat => class_gat%hfsggat,                 & !< real, dimension(:) : diagnosed sensible heat flux at soil surface \f$[w m^{-2} ]\f$ 
      hflvgat => class_gat%hevcgat,                 & !< real, dimension(:) : diagnosed latent heat flux on vegetation canopy \f$[w m^{-2} ]\f$ 
      hflngat => class_gat%hevsgat,                 & !< real, dimension(:) : diagnosed latent heat flux at snow surface \f$[w m^{-2} ]\f$ 
      hflggat => class_gat%hevggat,                 & !< real, dimension(:) : diagnosed latent heat flux at soil surface \f$[w m^{-2} ]\f$ 
      hmfvgat => class_gat%hmfcgat,                 & !< real, dimension(:) : diagnosed energy associated with phase change of water on vegetation \f$[w m^{-2} ]\f$ 
      hmfngat => class_gat%hmfngat,                 & !< real, dimension(:) : diagnosed energy associated with phase change of water in snow pack \f$[w m^{-2} ]\f$ 
      hfcngat => class_gat%htcsgat,                 & !< real, dimension(:) : diagnosed internal energy change of snow pack due to conduction and/or change in mass \f$[w m^{-2} ]\f$ 
      pivfgat => class_gat%pcfcgat,                 & !< real, dimension(:) : diagnosed frozen precipitation intercepted by vegetation \f$[kg m^{-2} s^{-1} ]\f$ 
      pivlgat => class_gat%pclcgat,                 & !< real, dimension(:) : diagnosed liquid precipitation intercepted by vegetation \f$[kg m^{-2} s^{-1} ]\f$ 
      pingat  => class_gat%pcpngat,                 & !< real, dimension(:) : diagnosed precipitation incident on snow pack \f$[kg m^{-2} s^{-1} ]\f$ 
      piggat  => class_gat%pcpggat,                 & !< real, dimension(:) : diagnosed precipitation incident on ground \f$[kg m^{-2} s^{-1} ]\f$ 
      qfggat  => class_gat%qfggat,                  & !< real, dimension(:) : diagnosed water vapour flux from ground \f$[kg m^{-2} s^{-1} ]\f$ 
      qfngat  => class_gat%qfngat,                  & !< real, dimension(:) : diagnosed water vapour flux from snow pack \f$[kg m^{-2} s^{-1} ]\f$ 
      qfvlgat => class_gat%qfclgat,                 & !< real, dimension(:) : diagnosed vapour flux from liquid water on vegetation \f$[kg m^{-2} s^{-1} ]\f$ 
      qfvfgat => class_gat%qfcfgat,                 & !< real, dimension(:) : diagnosed vapour flux from frozen water on vegetation \f$[kg m^{-2} s^{-1} ]\f$ 
      rofgat  => class_gat%rofgat,                  & !< real, dimension(:) : total runoff from soil \f$[kg m^{-2} s^{-1} ]\f$ 
      rofogat => class_gat%rofogat,                 & !< real, dimension(:) : overland flow from top of soil column \f$[kg m^{-2} s^{-1} ]\f$ 
      rofsgat => class_gat%rofsgat,                 & !< real, dimension(:) : interflow from sides of soil column \f$[kg m^{-2} s^{-1} ]\f$ 
      rofbgat => vgat%rofb,                         & !< real, dimension(:) : base flow from bottom of soil column \f$[kg m^{-2} s^{-1} ]\f$
      rofvgat => class_gat%rofcgat,                 & !< real, dimension(:) : liquid/frozen water runoff from vegetation \f$[kg m^{-2} s^{-1} ]\f$ 
      rofngat => class_gat%rofngat,                 & !< real, dimension(:) : liquid water runoff from snow pack \f$[kg m^{-2} s^{-1} ]\f$ 
      rovggat => class_gat%rovggat,                 & !< real, dimension(:) : diagnosed liquid/frozen water runoff from vegetation to ground surface \f$[kg m^{-2} s^{-1} ]\f$ 
      wtrvgat => class_gat%wtrcgat,                 & !< real, dimension(:) : diagnosed residual water transferred off the vegetation canopy \f$[kg m^{-2} s^{-1} ]\f$ 
      wtrngat => class_gat%wtrsgat,                 & !< real, dimension(:) : diagnosed residual water transferred into or out of the snow pack \f$[kg m^{-2} s^{-1} ]\f$ 
      wtrggat => class_gat%wtrggat,                 & !< real, dimension(:) : diagnosed residual water transferred into or out of the soil \f$[kg m^{-2} s^{-1} ]\f$ 
      drgat   => class_gat%drgat,                   & !< real, dimension(:) : surface drag coefficient under neutral stability [ ] 
      wtabgat => class_gat%wtableGAT,               & !< real, dimension(:) : Depth of water table in soil [m] 
      ilmogat => class_gat%ilmogat,                 & !< real, dimension(:) : inverse of monin-obukhov roughness length \f$(m^{-1} ]\f$ 
      uegat   => class_gat%uegat,                   & !< real, dimension(:) : friction velocity of air \f$[m s^{-1} ]\f$ 
      hblgat  => class_gat%hblgat,                  & !< real, dimension(:) : height of the atmospheric boundary layer [m] 
      zngat   => class_gat%zsnow,                   & !< real, dimension(:) : depth of snow pack \f$[m] (z_s)\f$ 
  
      fsggat  => class_gat%fsggat,                  & !< real, dimension(:) : 
      flggat  => class_gat%flggat,                  & !< real, dimension(:) : 
      hmfggat => class_gat%hmfggat,                 & !< real, dimension(:,:) : diagnosed energy associated with phase change of water in soil layers \f$[w m^{-2} ]\f$ 
      hfcggat => class_gat%htcgat,                  & !< real, dimension(:,:) : diagnosed internal energy change of soil layer due to conduction and/or change in mass \f$[w m^{-2} ]\f$ 
      qfvggat => class_gat%qfcgat,                  & !< real, dimension(:,:) : diagnosed vapour flux from transpiration over modelled area \f$[w m^{-2} ]\f$ 
  
      fc      => class_gat%fc,                      & !< real, dimension(:) : 
      fg      => class_gat%fg,                      & !< real, dimension(:) : 
      fcs     => class_gat%fcs,                     & !< real, dimension(:) : 
      fgs     => class_gat%fgs,                     & !< real, dimension(:) : 
      fsvf    => class_gat%fsvf,                    & !< real, dimension(:) : 
      fsvfs   => class_gat%fsvfs,                   & !< real, dimension(:) : 
      altg    => class_gat%altg,                    & !< real, dimension(:,:) :
  
      fcancgat => vgat%fcancmx,                     & !< real, dimension(:,:) : 
      cveggat  => vgat%vgbiomas,                    & !< real, dimension(:) :
      cdebgat  => vgat%gavgltms,                    & !< real, dimension(:) :
      chumgat  => vgat%gavgscms,                    & !< real, dimension(:) :
      claigat  => vgat%gavglai,                     & !< real, dimension(:) :
      cfnpgat  => vgat%npp,                         & !< real, dimension(:) :
      cfnegat  => vgat%nep,                         & !< real, dimension(:) :
      cfrvgat  => vgat%autores,                     & !< real, dimension(:) :
      cfgpgat  => vgat%gpp,                         & !< real, dimension(:) :
      cfnbgat  => vgat%nbp,                         & !< real, dimension(:) :
      cffvgat  => vgat%dstcemls,                    & !< real, dimension(:) :
      cffdgat  => vgat%dstcemls3,                   & !< real, dimension(:) :
      cflvgat  => vgat%lucemcom,                    & !< real, dimension(:) :
      cfldgat  => vgat%lucltrin,                    & !< real, dimension(:) :
      cflhgat  => vgat%lucsocin,                    & !< real, dimension(:) :
      cbrngat  => vgat%burnfrac,                    & !< real, dimension(:) :
      cfrhgat  => vgat%socres,                      & !< real, dimension(:) :
      cfhtgat  => vgat%humiftrs,                    & !< real, dimension(:) :
      cflfgat  => vgat%litrfall,                    & !< real, dimension(:) :
      cfrdgat  => vgat%litres,                      & !< real, dimension(:) :
      cfrggat  => vgat%rg,                          & !< real, dimension(:) :
      cfrmgat  => vgat%rm,                          & !< real, dimension(:) :
      ch4hgat  => vgat%ch4WetSpec,                  & !< real, dimension(:) :
      wfragat  => vgat%wetfdyn,                     & !< real, dimension(:) :
      cw1dgat  => vgat%ch4WetDyn                    & !< real, dimension(:) :
      )
  
    ! Gather accumulated variables for CTEM. FLAG: these are not done in CLASSIC.
    ! FLAG: see equivalent scatter section below for old/new variables.
  
    do k=1,nml
      vgat%fsinacc_gat(k)          = pa%fsinacc(ilmos(k),jlmos(k))
      vgat%flinacc_gat(k)          = pa%flinacc(ilmos(k),jlmos(k))
      vgat%flutacc_gat(k)          = pa%flutacc(ilmos(k),jlmos(k))
      vgat%preacc_gat(k)           = pa%preacc(ilmos(k),jlmos(k))
      vgat%altotcount_ctm(k)       = pa%altotcount(ilmos(k),jlmos(k))
      vgat%altotacc_gat(k)         = pa%altotacc(ilmos(k),jlmos(k))
      ctem_tile%taaccgat_t(k)      = pa%tartl(ilmos(k),jlmos(k))
      ctem_tile%fsnowacc_t(k)      = pa%fsnowrtl(ilmos(k),jlmos(k))
      ctem_tile%vvaccgat_t(k)      = pa%vvacc(ilmos(k),jlmos(k))
      ctem_tile%uvaccgat_t(k)      = pa%uvacc(ilmos(k),jlmos(k))
      ctem_tile%cflux_gaacc_t(k)   = pa%cflux_gaacc(ilmos(k),jlmos(k))
      ctem_tile%ustarbs_gaacc_t(k) = pa%ustarbs_gaacc(ilmos(k),jlmos(k))
      ctem_tile%rofbacc_t(k)       = pa%rofbacc(ilmos(k),jlmos(k))
  
      ! Peatland related.
      ctem_tile%anmossac_t(k)      = pa%anmossac(ilmos(k),jlmos(k))
      ctem_tile%rmlmossac_t(k)     = pa%rmlmossac(ilmos(k),jlmos(k))
      ctem_tile%gppmossac_t(k)     = pa%gppmossac(ilmos(k),jlmos(k))
    end do
  
    do l=1,ictem
      do k=1,nml
        !ancsrtl  (ilmos(k),jlmos(k),l)=ancsgtl(k,l)
        !ancgrtl  (ilmos(k),jlmos(k),l)=ancggtl(k,l)
        !rmlcsrtl (ilmos(k),jlmos(k),l)=rmlcsgtl(k,l)
        !rmlcgrtl (ilmos(k),jlmos(k),l)=rmlcggtl(k,l)
        ctem_tile%ancgvgac_t(k,l) = pa%ancgvgac(ilmos(k),jlmos(k),l)
        ctem_tile%rmlcgvga_t(k,l) = pa%rmlcgvga(ilmos(k),jlmos(k),l)
      end do
    end do
  
    do l=1,ignd
      do k=1,nml
        !tbarcrtl (ilmos(k),jlmos(k),l)=tbarcgtl (k,l)
        !tbarcsrtl(ilmos(k),jlmos(k),l)=tbarcsgtl(k,l)
        !tbargrtl (ilmos(k),jlmos(k),l)=tbarggtl (k,l)
        !tbargsrtl(ilmos(k),jlmos(k),l)=tbargsgtl(k,l)
        !thliqcrtl(ilmos(k),jlmos(k),l)=thliqcgtl(k,l)
        !thliqgrtl(ilmos(k),jlmos(k),l)=thliqggtl(k,l)
        !thicecrtl(ilmos(k),jlmos(k),l)=thicecgtl(k,l)
        ctem_tile%tbaraccgat_t(k,l) = pa%tbarrtl(ilmos(k),jlmos(k),l)
        ctem_tile%thliqacc_t(k,l)   = pa%thliqacc(ilmos(k),jlmos(k),l)
        ctem_tile%thiceacc_t(k,l)   = pa%thiceacc(ilmos(k),jlmos(k),l)
        ctem_tile%qfcacc_t(k,l)     = pa%qfcacc(ilmos(k),jlmos(k),l)
      end do
    end do

    ! FLAG: lightning is not currently used (set dofire=.false. in CLASSIC_PARMS namelist)
    ! NB: lght read in as monthly fields whereas CLASSIC expects daily input.
    !     Also, only gat version is available in CLASSIC
    !vgat%lightng  = lghtgat                 & !< real, dimension(:) :

    !-----------------------------------------------------------------------
    !     * set population density to zero but eventually this needs
    !     * to be read in.
    !
    vgat%popdin = 0.

    class_rot%z0orrow = 0.   !< real, dimension(ilg) : Orographic roughness length \f$[m]\f$
    class_rot%zsnlrot = 0.10 !< real, dimension(ilg,ntld) : Limiting snow depth \f$[m]\f$ 
    class_rot%ggeorow = 0.   !< real, dimension(ilg) : Geothermal heat flux \f$[W/m2]\f$

    ! Tiled version is required by CLASSIC.
    do m=1,ntld
      co2rot(:,m) = co2row(:)
    end do
    vrot%co2conc = co2rot

    ! Fraction of diffused radiation
    ! * find xdiffus that is used in the two-leaf photosynthesis
    ! * model based on diffused and total radiation.
    ! Previously, xdiffus was computed using gat versions of fsv/fsi/fsf.
    !do k=1,nml
    !  if ( (fsvgat(k)+fsigat(k) )>0.0) then
    !    xdiffus(k)=fsfgat(k) / ( fsvgat(k)+fsigat(k) )
    !  else
    !    xdiffus(k)=0.0
    !  end if
    !end do

    where (pa%fsvrot+pa%fsirot > 0.0)
      xdiffusrot=pa%fsfrot/(pa%fsvrot+pa%fsirot)
    else where
      xdiffusrot=0.0
    end where
    class_rot%xdiffus = xdiffusrot(:,1:ntld)     

    !        * define surface emissivity over land.
    !        * this will be upgraded later !! !
    emisgat=1.

    ! Find the daylength of this day. 
    !if (gmt == 0. .or. kount == 0) then
      do i=il1,il2
        vrot%dayl(i) = findDaylength(real(iday),radj(i))
      end do
    !end if

    ! Note: Input PFT fractions are now yearly instead of monthly.

    if ( kount == kstart ) then
      ! Ensure that all PFT fractions are zero for surface rock/glacier.
      veg_mask = 1.0
      where(pa%sandrot(:,:,1) < -2.5) veg_mask(:,:) = 0.0
      do i = 1,ictem
        pa%prefrot(:,:,i) = pa%prefrot(:,:,i) * veg_mask(:,:)
        pa%newfrot(:,:,i) = pa%newfrot(:,:,i) * veg_mask(:,:)
      end do
      vrot%fcancmx  = pa%prefrot
      call initializeLandCover    
    else
      class_rot%fcanrot = pa%fcanrot                  !< real, dimension(:,:,:) : 
      vrot%fcancmx      = pa%fcancrot                 !< real, dimension(:,:,:) :
    end if
    vrot%pfcancmx = pa%prefrot                        !< real, dimension(:,:,:) : 
    vrot%nfcancmx = pa%newfrot                        !< real, dimension(:,:,:) : 

    !***********************************************************************
    ! * Call CLASSIC.
    !***********************************************************************
  
    call main_core_driver(il2,nml,runyr,nday,ncount,iday,lastDOY,leapnow,N)

    if (ncount == nday) then

      ! Reset mosaic accumulator arrays.
      if (c_switch%ctem_on) call resetMosaicAccum

      ! Determine the active layer depth and depth to the frozen water table.
      ! This only occurs once per day since they don't change rapidly.
      call findPermafrostVars(ntld, il2, iday)

    end if
  
    ! =================================================================================
    ! Assign CanAM variables to equivalent CLASSIC variables.
    ! =================================================================================
  
    ! Variables passed back out from CLASS.
  
    pa%fcanrot = class_rot%fcanrot
    pa%tgrot   = class_rot%TBARROT 
    pa%thlqrot = class_rot%thlqrot 
    pa%thicrot = class_rot%thicrot 
    pa%tsfsrot = class_rot%tsfsrot 
    pa%tpndrot = class_rot%tpndrot 
    pa%zpndrot = class_rot%zpndrot 
    pa%tbasrot = class_rot%tbasrot 
    pa%tvrot   = class_rot%tcanrot 
    pa%wvlrot  = class_rot%rcanrot 
    pa%wvfrot  = class_rot%scanrot 
    pa%ttrot   = class_rot%grorot  
    pa%mvrot   = class_rot%cmairot 
    pa%tavrot  = class_rot%tacrot  
    pa%qavrot  = class_rot%qacrot  
  
    pa%igdrrot = class_rot%igdrrot 
    pa%isndrot = class_rot%isndrot 

    pa%anrot(:,1:ntld)   = class_rot%albsrot 
    pa%tnrot(:,1:ntld)   = class_rot%tsnorot 
    pa%rhonrot(:,1:ntld) = class_rot%rhosrot 
    pa%snorot(:,1:ntld)  = class_rot%snorot  
    pa%gtrot(:,1:ntld)   = class_rot%gtrot
    pa%wsnorot(:,1:ntld) = class_rot%wsnorot 
    pa%refrot(:,1:ntld)  = class_rot%refrot  
    pa%bcsnrot(:,1:ntld) = class_rot%bcsnrot 
    pa%emisrot(:,1:ntld) = class_rot%emisrot
    cdmrot(:,1:ntld)     = class_rot%cdmrot   
    qgrot(:,1:ntld)      = class_rot%qgrot    
    hfsrot(:,1:ntld)     = class_rot%hfsrot   
    qfsrot(:,1:ntld)     = class_rot%qfsrot   
    pa%fnrot(:,1:ntld)   = class_rot%fsnorot  
  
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
    pa%cdebrot    = vrot%gavgltms 
    pa%chumrot    = vrot%gavgscms 
    pa%fcolrot    = vrot%nbp
    pa%fcancrot   = vrot%fcancmx
    pa%prefrot    = vrot%pfcancmx 
    pa%newfrot    = vrot%nfcancmx
  
    ! Variables in CLASSIC restart file:
  
    pa%maxAnnActLyrrot      = class_rot%maxAnnualActLyrROT
    pa%anndefctrot          = vrot%anndefct
    pa%annpcprot            = vrot%annpcp
    pa%aridityrot           = vrot%aridity
    pa%annsrplsrot          = vrot%annsrpls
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
    pa%defctmonrot          = vrot%defctmon
    pa%dmossrot             = vrot%dmoss
    pa%dryseason_lenrot     = vrot%dry_season_length
    pa%gdd5rot              = vrot%gdd5
    pa%colddays_harvrot     = vrot%colddays_harvest
    pa%colddays_lfalrot     = vrot%colddays_leaffall
    pa%flhrloss_nsrot       = vrot%flhrloss_ns
    pa%flhrloss_srot        = vrot%flhrloss_s
    pa%lygleafmasmaxrot     = vrot%lygleafmasmax
    pa%lyrootmassmaxrot     = vrot%lyrootmassmax
    pa%lystemmassmaxrot     = vrot%lystemmassmax
    pa%ipeatlandrot         = vrot%ipeatland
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
    pa%srplsmonrot          = vrot%srplsmon
    pa%tcoldmrot            = vrot%tcoldm
    pa%twarmmrot            = vrot%twarmm
    pa%tracBLeafMassrot     = tracer%BLeafMassrot
    pa%tracGLeafMassrot     = tracer%GLeafMassrot
    pa%tracLitrMassrot      = tracer%LitrMassrot
    pa%tracMosLtrMasrot     = tracer%MossLitrMassrot
    pa%tracMossCMassrot     = tracer%MossCMassrot
    pa%tracRootMassrot      = tracer%RootMassrot
    pa%tracSoilCMassrot     = tracer%SoilCMassrot
    pa%tracStemMassrot      = tracer%StemMassrot
  
    ! Scatter out accumulated variables for CTEM. FLAG: these are not done in CLASSIC.
    ! FLAG: old variables commented out and new ones need to be defined in phys_arrays.
  
    do k=1,nml
      pa%fsinacc(ilmos(k),jlmos(k))       = vgat%fsinacc_gat(k)
      pa%flinacc(ilmos(k),jlmos(k))       = vgat%flinacc_gat(k)
      pa%flutacc(ilmos(k),jlmos(k))       = vgat%flutacc_gat(k)
      pa%preacc(ilmos(k),jlmos(k))        = vgat%preacc_gat(k)
      pa%altotcount(ilmos(k),jlmos(k))    = vgat%altotcount_ctm(k)
      pa%altotacc(ilmos(k),jlmos(k))      = vgat%altotacc_gat(k)
  
      !tcanortl(ilmos(k),jlmos(k)) = tcanogtl  (k)
      !tcansrtl(ilmos(k),jlmos(k)) = tcansgtl  (k) 
      pa%tartl(ilmos(k),jlmos(k))         = ctem_tile%taaccgat_t(k)
      pa%fsnowrtl(ilmos(k),jlmos(k))      = ctem_tile%fsnowacc_t(k)
      pa%vvacc(ilmos(k),jlmos(k))         = ctem_tile%vvaccgat_t(k)
      pa%uvacc(ilmos(k),jlmos(k))         = ctem_tile%uvaccgat_t(k)
      pa%cflux_gaacc(ilmos(k),jlmos(k))   = ctem_tile%cflux_gaacc_t(k)
      pa%ustarbs_gaacc(ilmos(k),jlmos(k)) = ctem_tile%ustarbs_gaacc_t(k)
      pa%rofbacc(ilmos(k),jlmos(k))       = ctem_tile%rofbacc_t(k)
  
      ! Peatland related.
      pa%anmossac(ilmos(k),jlmos(k))      = ctem_tile%anmossac_t(k)
      pa%rmlmossac(ilmos(k),jlmos(k))     = ctem_tile%rmlmossac_t(k)
      pa%gppmossac(ilmos(k),jlmos(k))     = ctem_tile%gppmossac_t(k)
    end do
  
    do l=1,ictem
      do k=1,nml
        !ancsrtl  (ilmos(k),jlmos(k),l)=ancsgtl(k,l)
        !ancgrtl  (ilmos(k),jlmos(k),l)=ancggtl(k,l)
        !rmlcsrtl (ilmos(k),jlmos(k),l)=rmlcsgtl(k,l)
        !rmlcgrtl (ilmos(k),jlmos(k),l)=rmlcggtl(k,l)
        pa%ancgvgac(ilmos(k),jlmos(k),l) = ctem_tile%ancgvgac_t(k,l)
        pa%rmlcgvga(ilmos(k),jlmos(k),l) = ctem_tile%rmlcgvga_t(k,l)
      end do
    end do
  
    do l=1,ignd
      do k=1,nml
        !tbarcrtl (ilmos(k),jlmos(k),l)=tbarcgtl (k,l)
        !tbarcsrtl(ilmos(k),jlmos(k),l)=tbarcsgtl(k,l)
        !tbargrtl (ilmos(k),jlmos(k),l)=tbarggtl (k,l)
        !tbargsrtl(ilmos(k),jlmos(k),l)=tbargsgtl(k,l)
        !thliqcrtl(ilmos(k),jlmos(k),l)=thliqcgtl(k,l)
        !thliqgrtl(ilmos(k),jlmos(k),l)=thliqggtl(k,l)
        !thicecrtl(ilmos(k),jlmos(k),l)=thicecgtl(k,l)
        pa%tbarrtl(ilmos(k),jlmos(k),l)  = ctem_tile%tbaraccgat_t(k,l)
        pa%thliqacc(ilmos(k),jlmos(k),l) = ctem_tile%thliqacc_t(k,l)
        pa%thiceacc(ilmos(k),jlmos(k),l) = ctem_tile%thiceacc_t(k,l)
        pa%qfcacc(ilmos(k),jlmos(k),l)   = ctem_tile%qfcacc_t(k,l)
      end do
    end do
    !
    !     * initialize sampled variables prior to averaging.
    !     * note !: this is only to be done for fields not accumulated
    !     *        over saverad or other saving intervals, since
    !     *        these are zeroed out after saving !
    !
    pa%wtabrow=0. ; ilmorow=0.    ; pa%hblrow=0.  ; uerow=0.
    pa%tgrow=0.   ; pa%zpndrow=0. ; pa%tbasrow=0.
    pa%tvrow=0.   ; pa%wvlrow=0.  ; pa%wvfrow=0.
    pa%ttrow=0.   ; pa%mvrow=0.   ; pa%wsnorow=0.
    pa%wgfrow=0.  ; pa%wglrow=0.  ; pa%dzgrow=0.  ; pa%porgrow=0.  ; pa%fcaprow=0.
    bsfrac=0.     ; smfrac=0.     ; gtrowbs=0.    ; vmodsbs=0.
    ustarbs=0.    ; cdml=0.
    fcanrow=0.    ; lnz0row=0.
    fcrol=0.      ; fgrol=0.      ; fcsrol=0.     ; fgsrol=0.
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
        pa%salbrot(ilmos(k),jlmos(k),ib)=altg(k,ib)
        pa%csalrot(ilmos(k),jlmos(k),ib)=altg(k,ib)
      end do
    end do
    !
    !---------------------------------------------------------------

    if (ncount == nday) then

      ! FLAG: these need to be mapped.
      !cfnlgat=0.  ; cfnsgat=0.  ; cfnrgat=0. ; ch4ngat=0.  ; cw2dgat=0. 
      !
      fcolgat=0.
         
      pa%cvegrow=0.  ; pa%cdebrow=0.  ; pa%chumrow=0.
      pa%clairow=0.
      !pa%cvglrow=0.  ; pa%cvgsrow=0.  ; pa%cvgrrow=0.
      pa%curfrow=0.
      !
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
    !
    do k=1,nml
      fcolgat(k) = -1.0*cfnbgat(k)*1.e-6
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
    do k=1,nml
      if (pa%flndrow(ilmos(k))>0.) then
        farea=pa%farerot(ilmos(k),jlmos(k))/pa%flndrow(ilmos(k))
      else
        farea=0.
      end if
    !
      pa%cvegrow(ilmos(k))=pa%cvegrow(ilmos(k))+cveggat(k)*farea
      pa%cdebrow(ilmos(k))=pa%cdebrow(ilmos(k))+cdebgat(k)*farea
      pa%chumrow(ilmos(k))=pa%chumrow(ilmos(k))+chumgat(k)*farea
      pa%clairow(ilmos(k))=pa%clairow(ilmos(k))+claigat(k)*farea
      pa%cfnprow(ilmos(k))=pa%cfnprow(ilmos(k))+cfnpgat(k)*farea*savectm
      pa%cfnerow(ilmos(k))=pa%cfnerow(ilmos(k))+cfnegat(k)*farea*savectm
      pa%cfrvrow(ilmos(k))=pa%cfrvrow(ilmos(k))+cfrvgat(k)*farea*savectm
      pa%cfgprow(ilmos(k))=pa%cfgprow(ilmos(k))+cfgpgat(k)*farea*savectm
      pa%cfnbrow(ilmos(k))=pa%cfnbrow(ilmos(k))+cfnbgat(k)*farea*savectm
      pa%cffvrow(ilmos(k))=pa%cffvrow(ilmos(k))+cffvgat(k)*farea*savectm
      pa%cffdrow(ilmos(k))=pa%cffdrow(ilmos(k))+cffdgat(k)*farea*savectm
      pa%cflvrow(ilmos(k))=pa%cflvrow(ilmos(k))+cflvgat(k)*farea*savectm
      pa%cfldrow(ilmos(k))=pa%cfldrow(ilmos(k))+cfldgat(k)*farea*savectm
      pa%cflhrow(ilmos(k))=pa%cflhrow(ilmos(k))+cflhgat(k)*farea*savectm
      pa%cbrnrow(ilmos(k))=pa%cbrnrow(ilmos(k))+cbrngat(k)*farea*savectm
      pa%cfrhrow(ilmos(k))=pa%cfrhrow(ilmos(k))+cfrhgat(k)*farea*savectm
      pa%cfhtrow(ilmos(k))=pa%cfhtrow(ilmos(k))+cfhtgat(k)*farea*savectm
      pa%cflfrow(ilmos(k))=pa%cflfrow(ilmos(k))+cflfgat(k)*farea*savectm
      pa%cfrdrow(ilmos(k))=pa%cfrdrow(ilmos(k))+cfrdgat(k)*farea*savectm
      pa%cfrgrow(ilmos(k))=pa%cfrgrow(ilmos(k))+cfrggat(k)*farea*savectm
      pa%cfrmrow(ilmos(k))=pa%cfrmrow(ilmos(k))+cfrmgat(k)*farea*savectm

      ! gat variables need to be mapped
      !pa%cvglrow(ilmos(k))=pa%cvglrow(ilmos(k))+cvglgat(k)*farea
      !pa%cvgsrow(ilmos(k))=pa%cvgsrow(ilmos(k))+cvgsgat(k)*farea
      !pa%cvgrrow(ilmos(k))=pa%cvgrrow(ilmos(k))+cvgrgat(k)*farea
      !pa%cfnlrow(ilmos(k))=pa%cfnlrow(ilmos(k))+cfnlgat(k)*farea*savectm
      !pa%cfnsrow(ilmos(k))=pa%cfnsrow(ilmos(k))+cfnsgat(k)*farea*savectm
      !pa%cfnrrow(ilmos(k))=pa%cfnrrow(ilmos(k))+cfnrgat(k)*farea*savectm
      !pa%ch4nrow(ilmos(k))=pa%ch4nrow(ilmos(k))+ch4ngat(k)*farea*savectm
      !pa%cw2drow(ilmos(k))=pa%cw2drow(ilmos(k))+cw2dgat(k)*farea*savectm

      pa%ch4hrow(ilmos(k))=pa%ch4hrow(ilmos(k))+ch4hgat(k)*farea*savectm
      pa%wfrarow(ilmos(k))=pa%wfrarow(ilmos(k))+wfragat(k)*farea*savectm
      pa%cw1drow(ilmos(k))=pa%cw1drow(ilmos(k))+cw1dgat(k)*farea*savectm

      pa%fcolrow(ilmos(k))=pa%fcolrow(ilmos(k))+fcolgat(k)*farea*savectm
      !
      !     additional ctem related cmip6 output
      !
      pa%clndrow(ilmos(k))=pa%clndrow(ilmos(k)) & ! cland
                       +(cveggat(k)+cdebgat(k)+chumgat(k))*farea
      !
      ! sampled fields. this is to fulfill a request for cmip6 of 3-hourly data.
      ! Tricky since CTEM is performed once per day I'll just sample the fields.
      !
      pa%cfgprol(ilmos(k))=pa%cfgprol(ilmos(k))+cfgpgat(k)*farea
      pa%cfrvrol(ilmos(k))=pa%cfrvrol(ilmos(k))+cfrvgat(k)*farea
      pa%cfrhrol(ilmos(k))=pa%cfrhrol(ilmos(k))+cfrhgat(k)*farea
      pa%cfrdrol(ilmos(k))=pa%cfrdrol(ilmos(k))+cfrdgat(k)*farea

    end do
    !
    do l=1,ictem
      do k=1,nml
        if (pa%flndrow(ilmos(k))>0.) then
          farea=pa%farerot(ilmos(k),jlmos(k))/pa%flndrow(ilmos(k))
        else
          farea=0.
        end if
        !
        pa%curfrow(ilmos(k),l)=pa%curfrow(ilmos(k),l) + fcancgat(k,l)*farea

        ! vegfrac - add over all pft fractions and all tiles
        pa%vegfrow(ilmos(k))=pa%vegfrow(ilmos(k))+ fcancgat(k,l)*farea
      end do
    end do
    !
    !   additional cmip6 output variables all different forms of land cover
    !
    !   THE FOLLOWING IS BASED ON CTEM'S 9 PFTS. IF # OF CTEM PFTS CHANGES
    !   the following will have to be changed too.
    !
    do k=1,nml
      if (pa%flndrow(ilmos(k))>0.) then
        farea=pa%farerot(ilmos(k),jlmos(k))/pa%flndrow(ilmos(k))
      else
        farea=0.
      end if
      !
      pa%brfrrow(ilmos(k))=1.-pa%vegfrow(ilmos(k))                                      ! baresoilfrac
      pa%c3crrow(ilmos(k))=pa%c3crrow(ilmos(k)) + fcancgat(k,6)*farea                   ! cropfracc3
      pa%c4crrow(ilmos(k))=pa%c4crrow(ilmos(k)) + fcancgat(k,7)*farea                   ! cropfracc4
      pa%crpfrow(ilmos(k))=pa%crpfrow(ilmos(k)) + (fcancgat(k,6) + fcancgat(k,7))*farea ! cropfrac
      pa%c3grrow(ilmos(k))=pa%c3grrow(ilmos(k)) + fcancgat(k,8)*farea                   ! grassfracc3
      pa%c4grrow(ilmos(k))=pa%c4grrow(ilmos(k)) + fcancgat(k,9)*farea                   ! grassfracc4
      pa%grsfrow(ilmos(k))=pa%grsfrow(ilmos(k)) + (fcancgat(k,8) + fcancgat(k,9))*farea ! grassfrac

      pa%bdtfrow(ilmos(k))=pa%bdtfrow(ilmos(k)) + (fcancgat(k,4) + fcancgat(k,5))*farea ! treefracbdldcd
      pa%betfrow(ilmos(k))=pa%betfrow(ilmos(k)) + fcancgat(k,3)*farea                   ! treefracbdlevg
      pa%netfrow(ilmos(k))=pa%netfrow(ilmos(k)) + fcancgat(k,1)*farea                   ! treefracndlevg
      pa%ndtfrow(ilmos(k))=pa%ndtfrow(ilmos(k)) + fcancgat(k,2)*farea                   ! treefracndldcd
      pa%treerow(ilmos(k))=pa%treerow(ilmos(k)) + &
                           (fcancgat(k,1)  &
                            +fcancgat(k,2) &
                            +fcancgat(k,3) &
                            +fcancgat(k,4) &
                            +fcancgat(k,5) &
                           )*farea                  ! treefrac

      pa%c3pfrow(ilmos(k))=pa%c3pfrow(ilmos(k)) + &
                           (fcancgat(k,1)  &
                            +fcancgat(k,2) &
                            +fcancgat(k,3) &
                            +fcancgat(k,4) &
                            +fcancgat(k,5) &
                            +fcancgat(k,6) &
                            +fcancgat(k,8) &
                           )*farea                  ! c3pftfrac
      pa%c4pfrow(ilmos(k))=pa%c4pfrow(ilmos(k)) + &
                           (fcancgat(k,7) &
                            +fcancgat(k,9) &
                           )*farea                  ! c4pftfrac
    end do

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
    do m=1,ntld
      do i=il1,il2
        pa%anrow  (i) = pa%anrow  (i) + pa%anrot  (i,m)*pa%farerot(i,m)
        pa%tnrow  (i) = pa%tnrow  (i) + pa%tnrot  (i,m)*pa%farerot(i,m)
        pa%rhonrow(i) = pa%rhonrow(i) + pa%rhonrot(i,m)*pa%farerot(i,m)
        pa%snorow (i) = pa%snorow (i) + pa%snorot (i,m)*pa%farerot(i,m)
        pa%gtrow  (i) = pa%gtrow  (i) + pa%gtrot  (i,m)*pa%farerot(i,m)
        pa%refrow (i) = pa%refrow (i) + pa%refrot (i,m)*pa%farerot(i,m)
        pa%bcsnrow(i) = pa%bcsnrow(i) + pa%bcsnrot(i,m)*pa%farerot(i,m)
        pa%emisrow(i) = pa%emisrow(i) + pa%emisrot(i,m)*pa%farerot(i,m)
      end do
    end do
    !
    !        * these first two loops are done in "ROT" space because
    !        * the actual rot values are saved to the restart.
    !
    do l=1,ignd
      do m=1,ntld
        do i=il1,il2
          if (pa%flndrow(i)>0.) then
            facg=pa%farerot(i,m)/pa%flndrow(i)
          else
            facg=0.
          end if
          pa%tgrow  (i,l) = pa%tgrow  (i,l) + pa%tgrot  (i,m,l)*facg
        end do
      end do
    end do

    do m=1,ntld
      do i=il1,il2
        if (pa%flndrow(i)>0.) then
          facg=pa%farerot(i,m)/pa%flndrow(i)
        else
          facg=0.
        end if
        !
        pa%zpndrow(i) = pa%zpndrow(i) + pa%zpndrot(i,m)*facg
        pa%tbasrow(i) = pa%tbasrow(i) + pa%tbasrot(i,m)*facg
        pa%tvrow  (i) = pa%tvrow  (i) + pa%tvrot  (i,m)*facg
        pa%wvlrow (i) = pa%wvlrow (i) + pa%wvlrot (i,m)*facg
        pa%wvfrow (i) = pa%wvfrow (i) + pa%wvfrot (i,m)*facg
        pa%ttrow  (i) = pa%ttrow  (i) + pa%ttrot  (i,m)*facg
        pa%mvrow  (i) = pa%mvrow  (i) + pa%mvrot  (i,m)*facg
        pa%wsnorow(i) = pa%wsnorow(i) + pa%wsnorot(i,m)*facg
      end do
    end do

    ! Passed out to sfcproc2. Only populate ilgl=ilg*ntld number of elements.
    pregat(1:ilgl) = class_gat%pregat

    !
    !        * calculate snow-melting rate over land. the corresponding
    !        * contribution for water/ice will be done in coiss routines.
    !
    do k=1,nml
      smltgat(k)=(max(hmfngat(k),0.))/clhmlt
    end do ! loop 325

    !        * the remaining loops are done in "GAT" space because
    !        * they are output diagnostic fields and need no
    !        * associated rot arrays.
    !
    !        * first, the fields that will also have contributions
    !        * coming from lakes and water/ice:
    !
    do k=1,nml
      farea=pa%farerot(ilmos(k),jlmos(k))
      znrol  (ilmos(k)) = znrol  (ilmos(k)) + zngat  (k)*farea
      smltrol(ilmos(k)) = smltrol(ilmos(k)) + smltgat(k)*farea
      cdhrow (ilmos(k)) = cdhrow (ilmos(k)) + cdhgat (k)*farea
      cdmrow (ilmos(k)) = cdmrow (ilmos(k)) + cdmgat (k)*farea
      hfsrol (ilmos(k)) = hfsrol (ilmos(k)) + hfsgat (k)*farea
      pa%tfxrow (ilmos(k)) = pa%tfxrow (ilmos(k)) + tfxgat (k)*farea
      hflrol (ilmos(k)) = hflrol (ilmos(k)) + hflgat (k)*farea
      qfsrol (ilmos(k)) = qfsrol (ilmos(k)) + qfsgat (k)*farea
      pa%qfxrow (ilmos(k)) = pa%qfxrow (ilmos(k)) + qfxgat (k)*farea
      efrow  (ilmos(k)) = efrow  (ilmos(k)) + efgat  (k)*farea
      qgrow  (ilmos(k)) = qgrow  (ilmos(k)) + qggat  (k)*farea
      sfctrow(ilmos(k)) = sfctrow(ilmos(k)) + sfctgat(k)*farea
      sfcurow(ilmos(k)) = sfcurow(ilmos(k)) + sfcugat(k)*farea
      sfcvrow(ilmos(k)) = sfcvrow(ilmos(k)) + sfcvgat(k)*farea
      sfcqrow(ilmos(k)) = sfcqrow(ilmos(k)) + sfcqgat(k)*farea
      sfchrow(ilmos(k)) = sfchrow(ilmos(k)) + sfchgat(k)*farea
      pa%fnrow(ilmos(k)) = pa%fnrow(ilmos(k)) + fngat(k)*farea*saverad
      pa%drrow(ilmos(k)) = pa%drrow(ilmos(k)) + drgat(k)*farea*saverad
      !
      !          * energy balance
      !
      factadd  = fsggat(k) + flggat(k) - hfsgat(k) - hflgat(k)
      pa%begrol (ilmos(k)) = pa%begrol (ilmos(k))+factadd  *farea*saverad
    end do
    !
    !        * now the land-specific ones.
    !
    ! * Now the land-specific balances and residual.
    !
    do l=1,ignd
      do k=1,nml
        if (pa%flndrow(ilmos(k))>0.) then
          farea=pa%farerot(ilmos(k),jlmos(k))/pa%flndrow(ilmos(k))
        else
          farea=0.
        end if
        !
        pa%hmfgrow(ilmos(k),l) = pa%hmfgrow(ilmos(k),l) + hmfggat(k,l)*farea*saverad
        pa%hfcgrow(ilmos(k),l) = pa%hfcgrow(ilmos(k),l) + hfcggat(k,l)*farea*saverad
        pa%qfvgrow(ilmos(k),l) = pa%qfvgrow(ilmos(k),l) + qfvggat(k,l)*farea*saverad
        pa%gflxrow(ilmos(k),l) = pa%gflxrow(ilmos(k),l) + gflxgat(k,l)*farea*saverad
      end do
    end do

    do k=1,nml
      if (pa%flndrow(ilmos(k))>0.) then
        farea=pa%farerot(ilmos(k),jlmos(k))/pa%flndrow(ilmos(k))
      else
        farea=0.
      end if
      factadd  = fsggat(k) + flggat(k) - hfsgat(k) - hflgat(k)
      !
      pa%fvgrow (ilmos(k))=pa%fvgrow (ilmos(k))+fc     (k)*farea*saverad
      pa%fvnrow (ilmos(k))=pa%fvnrow (ilmos(k))+fcs    (k)*farea*saverad
      pa%skygrow(ilmos(k))=pa%skygrow(ilmos(k))+fsvf   (k)*farea*saverad
      pa%skynrow(ilmos(k))=pa%skynrow(ilmos(k))+fsvfs  (k)*farea*saverad
      pa%petrow (ilmos(k))=pa%petrow (ilmos(k))+petgat (k)*farea*saverad
      pa%garow  (ilmos(k))=pa%garow  (ilmos(k))+gagat  (k)*farea*saverad
      pa%gsnorow(ilmos(k))=pa%gsnorow(ilmos(k))+gsnogat(k)*farea*saverad
      pa%fsgvrow(ilmos(k))=pa%fsgvrow(ilmos(k))+fsgvgat(k)*farea*saverad
      pa%fsgnrow(ilmos(k))=pa%fsgnrow(ilmos(k))+fsgngat(k)*farea*saverad
      pa%fsggrow(ilmos(k))=pa%fsggrow(ilmos(k))+fsgggat(k)*farea*saverad
      pa%flgvrow(ilmos(k))=pa%flgvrow(ilmos(k))+flgvgat(k)*farea*saverad
      pa%flgnrow(ilmos(k))=pa%flgnrow(ilmos(k))+flgngat(k)*farea*saverad
      pa%flggrow(ilmos(k))=pa%flggrow(ilmos(k))+flgggat(k)*farea*saverad
      pa%hfsvrow(ilmos(k))=pa%hfsvrow(ilmos(k))+hfsvgat(k)*farea*saverad
      pa%hfsnrow(ilmos(k))=pa%hfsnrow(ilmos(k))+hfsngat(k)*farea*saverad
      pa%hfsgrow(ilmos(k))=pa%hfsgrow(ilmos(k))+hfsggat(k)*farea*saverad
      pa%hflvrow(ilmos(k))=pa%hflvrow(ilmos(k))+hflvgat(k)*farea*saverad
      pa%hflnrow(ilmos(k))=pa%hflnrow(ilmos(k))+hflngat(k)*farea*saverad
      pa%hflgrow(ilmos(k))=pa%hflgrow(ilmos(k))+hflggat(k)*farea*saverad
      pa%hmfvrow(ilmos(k))=pa%hmfvrow(ilmos(k))+hmfvgat(k)*farea*saverad
      pa%hmfnrow(ilmos(k))=pa%hmfnrow(ilmos(k))+hmfngat(k)*farea*saverad
      hmfnrol(ilmos(k))=hmfnrol(ilmos(k))+hmfngat(k)*farea
      pa%hfcnrow(ilmos(k))=pa%hfcnrow(ilmos(k))+hfcngat(k)*farea*saverad
      pa%pivfrow(ilmos(k))=pa%pivfrow(ilmos(k))+pivfgat(k)*farea*saverad
      pa%pivlrow(ilmos(k))=pa%pivlrow(ilmos(k))+pivlgat(k)*farea*saverad
      pa%pinrow (ilmos(k))=pa%pinrow (ilmos(k))+pingat (k)*farea*saverad
      pa%pigrow (ilmos(k))=pa%pigrow (ilmos(k))+piggat (k)*farea*saverad
      pa%qfgrow (ilmos(k))=pa%qfgrow (ilmos(k))+qfggat (k)*farea*saverad
      pa%qfnrow (ilmos(k))=pa%qfnrow (ilmos(k))+qfngat (k)*farea*saverad
      pa%qfvlrow(ilmos(k))=pa%qfvlrow(ilmos(k))+qfvlgat(k)*farea*saverad
      pa%qfvfrow(ilmos(k))=pa%qfvfrow(ilmos(k))+qfvfgat(k)*farea*saverad
      pa%rofrow (ilmos(k))=pa%rofrow (ilmos(k))+rofgat (k)*farea*saverad
      pa%rofrol (ilmos(k))=pa%rofrol (ilmos(k))+rofgat (k)*farea*savebeg
      pa%roforow(ilmos(k))=pa%roforow(ilmos(k))+rofogat(k)*farea*saverad
      pa%roforol(ilmos(k))=pa%roforol(ilmos(k))+rofogat(k)*farea*savebeg
      pa%rofsrow(ilmos(k))=pa%rofsrow(ilmos(k))+rofsgat(k)*farea*saverad
      pa%rofbrow(ilmos(k))=pa%rofbrow(ilmos(k))+rofbgat(k)*farea*saverad
      pa%rofvrow(ilmos(k))=pa%rofvrow(ilmos(k))+rofvgat(k)*farea*saverad
      pa%rofnrow(ilmos(k))=pa%rofnrow(ilmos(k))+rofngat(k)*farea*saverad
      pa%rovgrow(ilmos(k))=pa%rovgrow(ilmos(k))+rovggat(k)*farea*saverad
      pa%wtrvrow(ilmos(k))=pa%wtrvrow(ilmos(k))+wtrvgat(k)*farea*saverad
      pa%wtrnrow(ilmos(k))=pa%wtrnrow(ilmos(k))+wtrngat(k)*farea*saverad
      pa%wtrgrow(ilmos(k))=pa%wtrgrow(ilmos(k))+wtrggat(k)*farea*saverad
      pa%wtabrow(ilmos(k))=pa%wtabrow(ilmos(k))+wtabgat(k)*farea
      ilmorow(ilmos(k))=ilmorow(ilmos(k))+ilmogat(k)*farea
      uerow  (ilmos(k))=uerow  (ilmos(k))+uegat  (k)*farea*saverad
      pa%hblrow (ilmos(k))=pa%hblrow (ilmos(k))+hblgat (k)*farea
      pa%qfslrol(ilmos(k))=pa%qfslrol(ilmos(k))+qfsgat (k)*farea*savebeg
      pa%beglrol(ilmos(k))=pa%beglrol(ilmos(k))+factadd   *farea*savebeg
      pa%bwglrol(ilmos(k))=pa%bwglrol(ilmos(k))+rofgat(k) *farea*savebeg
      !
      pa%rof3hrol(ilmos(k))=pa%rof3hrol(ilmos(k))+rofgat (k)*farea*save3hr

      pa%qfnrol (ilmos(k))=pa%qfnrol (ilmos(k))+qfngat (k)*farea
      pa%qfvfrol(ilmos(k))=pa%qfvfrol(ilmos(k))+qfvfgat(k)*farea
    end do
    !
    !        * calculate wgl/wgf and invariant ignd fields.
    !
    do l=1,ignd
      do k=1,nml
        if (pa%flndrow(ilmos(k))>0.) then
          farea=pa%farerot(ilmos(k),jlmos(k))/pa%flndrow(ilmos(k))
        else
          farea=0.
        end if
        !
        pa%dzgrow (ilmos(k),l) = pa%dzgrow (ilmos(k),l)+dlzwgat(k,l)*farea
        pa%porgrow(ilmos(k),l) = pa%porgrow(ilmos(k),l)+porggat(k,l)*farea
        pa%fcaprow(ilmos(k),l) = pa%fcaprow(ilmos(k),l)+thfcgat(k,l)*farea
        pa%wgfrow (ilmos(k),l) = pa%wgfrow (ilmos(k),l)+thicgat(k,l)*dlzwgat(k,l)*rhoice*farea
        pa%wglrow (ilmos(k),l) = pa%wglrow (ilmos(k),l)+thlqgat(k,l)*dlzwgat(k,l)*rhow*farea
      end do
    end do ! loop 410
    !
    !        * calculate diagnostic ican+1 fields to be used else where in physics.
    !
    do l=1,icanp1
      do k=1,nml
        if (pa%flndrow(ilmos(k))>0.) then
          farea=pa%farerot(ilmos(k),jlmos(k))/pa%flndrow(ilmos(k))
        else
          farea=0.
        end if
        !
        fcanrow(ilmos(k),l) = fcanrow(ilmos(k),l)+fcangat(k,l)*farea
        lnz0row(ilmos(k),l) = lnz0row(ilmos(k),l)+lnz0gat(k,l)*farea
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
      if (pa%flndrow(ilmos(k))>0.) then
        farea=pa%farerot(ilmos(k),jlmos(k))/pa%flndrow(ilmos(k))
      else
        farea=0.
      end if

      bsf=fg(k)
      if (fcangat(k,1)+fcangat(k,2)>0.75) then
        bsf=0.
      end if

      if (porggat(k,1)>0.) then
        smf=max(0.,min((thlqgat(k,1)+thicgat(k,1))/porggat(k,1),1.))
      else
        smf=0.
      end if
      bsfrac (ilmos(k))=bsfrac (ilmos(k)) + bsf       *farea
      smfrac (ilmos(k))=smfrac (ilmos(k)) + smf       *farea
      gtrowl (ilmos(k))=gtrowl (ilmos(k)) + gtgat  (k)*farea
      snorowl(ilmos(k))=snorowl(ilmos(k)) + snogat (k)*farea
      cdml   (ilmos(k))=cdml   (ilmos(k)) + cdmgat (k)*farea
      fnrol  (ilmos(k))=fnrol  (ilmos(k)) + fngat  (k)*farea
      fcrol  (ilmos(k))=fcrol  (ilmos(k)) + fc     (k)*farea
      fgrol  (ilmos(k))=fgrol  (ilmos(k)) + fg     (k)*farea
      fcsrol (ilmos(k))=fcsrol (ilmos(k)) + fcs    (k)*farea
      fgsrol (ilmos(k))=fgsrol (ilmos(k)) + fgs    (k)*farea
    end do ! loop 415
    !
    do k=1,nml
      bsf=fg(k)
      if (fcangat(k,1)+fcangat(k,2)>0.75) then
        bsf=0.
      end if
      !
      if (bsfrac(ilmos(k))>0.) then
        farea=bsf/bsfrac(ilmos(k))
      else
        farea=0.
      end if
      !
      gtrowbs(ilmos(k)) = gtrowbs(ilmos(k)) + gtrowbsgat(k)*farea
      vmodsbsk          = sqrt( sfcubsgat(k)**2 + sfcvbsgat(k)**2 + gustgat(k)**2)
      vmodsbs(ilmos(k)) = vmodsbs(ilmos(k)) + vmodsbsk     *farea
      ustarbs(ilmos(k)) = ustarbs(ilmos(k)) + ustarbsgat(k)*farea
    end do

    end associate

  end if ! end conditional nml > 0
end
