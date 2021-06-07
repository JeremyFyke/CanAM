  allocate(self%almcrow(ilg,ilev));
  allocate(self%almxrow(ilg,ilev));
  allocate(self%cicrow(ilg,ilev));
  allocate(self%clcvrow (ilg,ilev));
  allocate(self%cldrow  (ilg,ilev));
  allocate(self%clwrow  (ilg,ilev))
  allocate(self%csalrol (ilg,nbs))
  allocate(self%csalrot (ilg,im,nbs))
  allocate(self%cvarrow (ilg,ilev))
  allocate(self%cvmcrow (ilg,ilev))
  allocate(self%cvsgrow (ilg,ilev))
  allocate(self%h2o2rol (ilg,levox))
  allocate(self%h2o2row (ilg,levox))
  allocate(self%hno3rol (ilg,levox))
  allocate(self%hno3row (ilg,levox))
  allocate(self%hrlrow  (ilg,ilev))
  allocate(self%hrsrow  (ilg,ilev))
  allocate(self%hrlcrow (ilg,ilev))
  allocate(self%hrscrow (ilg,ilev))
  allocate(self%nh3rol  (ilg,levox))
  allocate(self%nh3row  (ilg,levox))
  allocate(self%nh4rol  (ilg,levox))
  allocate(self%nh4row  (ilg,levox))
  allocate(self%no3rol  (ilg,levox))
  allocate(self%no3row  (ilg,levox))
  allocate(self%o3rol   (ilg,levox))
  allocate(self%o3row   (ilg,levox))
  allocate(self%o3crol  (ilg,levozc))
  allocate(self%o3crow  (ilg,levozc))
  allocate(self%ohrol   (ilg,levox))
  allocate(self%ohrow   (ilg,levox))
  allocate(self%ometrow (ilg,ilev))
  allocate(self%ozrol   (ilg,levoz))
  allocate(self%ozrow   (ilg,levoz))
  allocate(self%qwf0rol (ilg,ilev))
  allocate(self%qwfmrol (ilg,ilev))
  allocate(self%rhrow   (ilg,ilev))
  allocate(self%salbrol (ilg,nbs))
  allocate(self%salbrot (ilg,im,nbs))
  allocate(self%scdnrow (ilg,ilev))
  allocate(self%sclfrow (ilg,ilev))
  allocate(self%slwcrow (ilg,ilev))
  allocate(self%tacnrow (ilg,ilev))
  allocate(self%tbndrol (ilg,ilev))
  allocate(self%tbndrow (ilg,ilev))
  allocate(self%ea55rol (ilg,ilev))
  allocate(self%ea55row (ilg,ilev))
  allocate(self%wrkarol (ilg,nbs))
  allocate(self%wrkbrol (ilg,nbs))
  allocate(self%zdetrow (ilg,ilev))
  allocate(self%sfrcrol (ilg,ilev,ntrac))
  allocate(self%altirow (ilg,ilev))
  !
  !     * ftoxrow,ftoyrow - x,y components of oro gw momentum flux.
  !     * tdoxrow,tdoyrow - x,y components of oro gw tendencies.
  !
  allocate(self%ftoxrow (ilg,ilev),self%ftoyrow (ilg,ilev))
  allocate(self%tdoxrow (ilg,ilev),self%tdoyrow (ilg,ilev))
!
  ! FTNEROW,FTNWROW - EAST & WEST COMPONENTS OF NON-ORO GW MOMENTUM FLUX
  ! FTNYROW         - Y COMPONENTS OF NON-ORO GW MOMENTUM FLUX
  ! TDNXROW,TDNYROW - X,Y COMPONENTS OF NON-ORO GW TENDENCIES
  ! RHOGROW         - DENSITY AS SEEN IN NON-ORO SCHEME

  allocate(self%ftnerow(ilg,ilev))
  allocate(self%ftnwrow(ilg,ilev))
  allocate(self%ftnyrow(ilg,ilev))
  allocate(self%tdnxrow(ilg,ilev))
  allocate(self%tdnyrow(ilg,ilev))
  allocate(self%rhogrow(ilg,ilev))
  !
  !     * array for in angle from due east to local zonal direction
  !     * here in the spectral model this is always zero, and so no pack arrays are needed
  !     * this row array will be zeroed out in the core routine before physics is called.
  !
  allocate(self%phierow(ilg))
  !
  allocate(self%alphrow (ilg))
  allocate(self%begirol (ilg))
  allocate(self%begkrol (ilg))
  allocate(self%beglrol (ilg))
  allocate(self%begorol (ilg))
  allocate(self%begrol  (ilg))
  allocate(self%bwgirol (ilg))
  allocate(self%bwgkrol (ilg))
  allocate(self%bwglrol (ilg))
  allocate(self%bwgorol (ilg))
  allocate(self%bwgrol  (ilg))
  allocate(self%cbmfrol (ilg))
  allocate(self%chfxrow (ilg))
  allocate(self%cictrow (ilg))
  allocate(self%clbrol  (ilg))
  allocate(self%clbrot (ilg,im))
  allocate(self%cldtrow (ilg))
  allocate(self%cldorol (ilg))
  allocate(self%cldorow (ilg))
  allocate(self%cldarol (ilg))
  allocate(self%cldarow (ilg))
  allocate(self%clwtrow (ilg))
  allocate(self%cqfxrow (ilg))
  allocate(self%csbrol  (ilg))
  allocate(self%csbrot (ilg,im))
  allocate(self%csdrol  (ilg))
  allocate(self%csdrot (ilg,im))
  allocate(self%csfrol  (ilg))
  allocate(self%csfrot (ilg,im))
  allocate(self%cszrol  (ilg))
  allocate(self%deltrow (ilg))
  allocate(self%dmsorol (ilg))
  allocate(self%dmsorow (ilg))
  allocate(self%edmsrol (ilg))
  allocate(self%edmsrow (ilg))
  allocate(self%emisrow (ilg))
  allocate(self%emisrot (ilg,im))
  allocate(self%envrow  (ilg))
  allocate(self%fdlcrow (ilg))
  allocate(self%fdlcrot (ilg,im))
  allocate(self%fdlrot (ilg,im))
  allocate(self%fdlrow  (ilg))
  allocate(self%flamrol (ilg))
  allocate(self%flamrow (ilg))
  allocate(self%flanrow (ilg))
  allocate(self%flanrol (ilg))
  allocate(self%flgcrow (ilg))
  allocate(self%flgrow  (ilg))
  allocate(self%flgrot (ilg,im))
  allocate(self%flkrrow (ilg))
  allocate(self%flkurow (ilg))
  allocate(self%flndrow (ilg))
  allocate(self%fsamrol (ilg))
  allocate(self%fsamrow (ilg))
  allocate(self%fsanrow (ilg))
  allocate(self%fsanrol (ilg))
  allocate(self%fsdcrow (ilg))
  allocate(self%fsdrol  (ilg))
  allocate(self%fsdrot (ilg,im))
  allocate(self%fsdrow  (ilg))
  allocate(self%fsfrol  (ilg))
  allocate(self%fsfrot (ilg,im))
  allocate(self%fsgcrow (ilg))
  allocate(self%fsgirol(ilg))
  allocate(self%fsgorol(ilg))
  allocate(self%fsgrot (ilg,im))
  allocate(self%fsgrow  (ilg))
  allocate(self%fsirol  (ilg))
  allocate(self%fsirot (ilg,im))
  allocate(self%fslorol (ilg))
  allocate(self%fslorow (ilg))
  allocate(self%fsorow  (ilg))
  allocate(self%fsrrow  (ilg))
  allocate(self%fsrcrow (ilg))
  allocate(self%fsscrow (ilg))
  allocate(self%fssrow  (ilg))
  allocate(self%fsvrol  (ilg))
  allocate(self%fsvrow  (ilg))
  allocate(self%fsvrot (ilg,im))
  allocate(self%fsdbrol (ilg,nbs))
  allocate(self%fsdbrot (ilg,im,nbs))
  allocate(self%fsfbrol (ilg,nbs))
  allocate(self%fsfbrot (ilg,im,nbs))
  allocate(self%csdbrol (ilg,nbs))
  allocate(self%csdbrot (ilg,im,nbs))
  allocate(self%csfbrol (ilg,nbs))
  allocate(self%csfbrot (ilg,im,nbs))
  allocate(self%fssbrol (ilg,nbs))
  allocate(self%fssbrot (ilg,im,nbs))
  allocate(self%fsscbrol(ilg,nbs))
  allocate(self%fsscbrot(ilg,im,nbs))
  allocate(self%gamrow  (ilg))
  allocate(self%gicnrow (ilg))
  allocate(self%gtarow  (ilg))
  allocate(self%gtrow   (ilg))
  allocate(self%gtrot   (ilg,im))
  allocate(self%gtrox   (ilg,im))
  allocate(self%hflrow  (ilg))
  allocate(self%hfsrow  (ilg))
  allocate(self%hsearol (ilg))
  allocate(self%ofsgrol (ilg))
  allocate(self%olrrow  (ilg))
  allocate(self%olrcrow (ilg))
  allocate(self%parrol  (ilg))
  allocate(self%parrot (ilg,im))
  allocate(self%pblhrow (ilg))
  allocate(self%pbltrow (ilg))
  allocate(self%pchfrow (ilg))
  allocate(self%pcpcrow (ilg))
  allocate(self%pcprow  (ilg))
  allocate(self%pcpsrow (ilg))
  allocate(self%phisrow(ilg))
  allocate(self%plhfrow (ilg))
  allocate(self%pmslrol (ilg))
  allocate(self%psarow  (ilg))
  allocate(self%pshfrow (ilg))
  allocate(self%psirow  (ilg))
  allocate(self%pwatrom (ilg))
  allocate(self%pwatrow (ilg))
  allocate(self%qfsrow  (ilg))
  allocate(self%qfslrol (ilg))
  allocate(self%qfsorol (ilg))
  allocate(self%qfxrow  (ilg))
  allocate(self%qtpfrom (ilg))
  allocate(self%qtphrom (ilg))
  allocate(self%qtptrom (ilg))
  allocate(self%rainsrol(ilg))
  allocate(self%sicnrow (ilg))
  allocate(self%sicrow  (ilg))
  allocate(self%sigxrow (ilg))
  allocate(self%slimrol (ilg))
  allocate(self%slimrlw(ilg),self%slimrsh(ilg),self%slimrlh(ilg))
  allocate(self%snorow  (ilg))
  allocate(self%snorot  (ilg,im))
  allocate(self%snowsrol(ilg))
  allocate(self%sqrow   (ilg))
  allocate(self%srhrow  (ilg))
  allocate(self%srhnrow (ilg))
  allocate(self%srhxrow (ilg))
  allocate(self%stmnrow (ilg))
  allocate(self%stmxrow (ilg))
  allocate(self%strow   (ilg))
  allocate(self%surow   (ilg))
  allocate(self%svrow   (ilg))
  allocate(self%swarow  (ilg))
  allocate(self%swarol  (ilg))
  allocate(self%swxrow  (ilg))
  allocate(self%swxurow (ilg))
  allocate(self%swxvrow (ilg))
  allocate(self%tcvrow  (ilg))
  allocate(self%tfxrow  (ilg))
  allocate(self%ufsrow  (ilg))
  allocate(self%ufsrol  (ilg))
  allocate(self%ufsirol(ilg))
  allocate(self%ufsorol(ilg))
  allocate(self%vfsrow  (ilg))
  allocate(self%vfsrol  (ilg))
  allocate(self%vfsirol(ilg))
  allocate(self%vfsorol(ilg))
  allocate(self%rkmrow (ilg,ilev)) ! momentum eddy diffusivities
  allocate(self%rkhrow (ilg,ilev)) ! temperature eddy diffusivities
  allocate(self%rkqrow (ilg,ilev)) ! water vapour eddy diffusivities

  allocate(self%tkemrow(ilg,ilev))
  allocate(self%xlmrow (ilg,ilev))
  allocate(self%svarrow(ilg,ilev))
  allocate(self%xlmrot (ilg,im,ilev))

  !     instantaneous variables for sampling

  allocate(self%swrol(ilg))      ! wind speed
  allocate(self%srhrol(ilg))     ! near-surface relative humidity
  allocate(self%pcprol(ilg))     ! total precip
  allocate(self%pcpnrol(ilg))    ! snow precip
  allocate(self%pcpcrol(ilg))    ! convective precip
  allocate(self%qfsirol(ilg))    ! evaporation including sublimation and transpiration
  allocate(self%qfnrol(ilg))     ! surface snow and ice sublimation flux
  allocate(self%qfvfrol(ilg))    !
  allocate(self%ufsinstrol(ilg)) ! surface downward eastward wind stress
  allocate(self%vfsinstrol(ilg)) ! surface downward northward wind stress
  allocate(self%hflirol(ilg))    ! surface upward latent heat flux
  allocate(self%hfsirol(ilg))    ! surface upward sensible heat flux
  allocate(self%fdlrol(ilg))     ! surface downwelling longwave radiation
  allocate(self%flgrol(ilg))     ! net longwave radiation (subtract from fdl to get upward flux))
  allocate(self%fssrol(ilg))     ! surface downwelling shortwave radiation
  allocate(self%fsgrol(ilg))     ! net shortwave radiation (subtract from fss to get upward flux))
  allocate(self%fsscrol(ilg))    ! surface downwelling clear-sky shortwave radiation
  allocate(self%fsgcrol(ilg))    ! surface upwelling clear-sky shortwave radiation (subtract from fssc to get upward flux)
  allocate(self%fdlcrol (ilg))   ! surface downwelling clear-sky longwave radiation
  allocate(self%fsorol  (ilg))   ! toa incident shortwave radiation
  allocate(self%fsrrol  (ilg))   ! top-of-atmosphere outgoing shortwave radiation
  allocate(self%olrrol  (ilg))   ! toa outgoing longwave radiation
  allocate(self%olrcrol (ilg))   ! toa outgoing clear-sky longwave radiation
  allocate(self%fsrcrol (ilg))   ! toa outgoing clear-sky shortwave radiation
  allocate(self%pwatirol(ilg))   ! water vapor path
  allocate(self%cldtrol (ilg))   ! total cloud cover percentage
  allocate(self%clwtrol (ilg))   ! condensed water path (liquid))
  allocate(self%cictrol(ilg))    ! condensed water path (ice))
  allocate(self%baltrol(ilg))    ! net downward radiative flux at top of model
  allocate(self%pmslirol(ilg))   ! sea level pressure
  allocate(self%cdcbrol(ilg))    ! fraction of time convection occurs in cell
  allocate(self%cscbrol(ilg))    ! fraction of time shallow convection occurs
  allocate(self%gtrol(ilg))      ! surface temperature

  allocate(self%tcdrol(ilg))     ! pressure at top of convection
  allocate(self%bcdrol(ilg))     ! pressure at bottom of convection
  allocate(self%psrol(ilg))      ! surface pressure

  allocate(self%strol  (ilg))    ! near surface temperature
  allocate(self%surol  (ilg))    ! near surface east wind
  allocate(self%svrol  (ilg))    ! near surface north wind

  ! instantaneous 3d fields
  allocate(self%dmcrol(ilg,ilev)) ! net convective mass flux
  allocate(self%tarol(ilg,ilev))  ! temperature (from physics))
  allocate(self%uarol(ilg,ilev))  ! eastward wind (from physics))
  allocate(self%varol(ilg,ilev))  ! northward wind (from physics))
  allocate(self%qarol(ilg,ilev))  ! specific humidity (from physics))
  allocate(self%rhrol(ilg,ilev))  ! relative humidity (from physics))
  allocate(self%zgrol(ilg,ilev))  ! geopotential height (from physics))
  allocate(self%rkhrol(ilg,ilev))  ! eddy coefficient for temperature
  allocate(self%rkmrol(ilg,ilev))  ! eddy coefficient for momentum
  allocate(self%rkqrol(ilg,ilev))  ! water vapour eddy diffusivities
  allocate(self%ttlcrol(ilg,ilev)) ! clear-sky lw heating rate
  allocate(self%ttscrol(ilg,ilev)) ! clear-sky sw heating rate

  allocate(self%ttprol(ilg,ilev))  ! temperature tendency from model physics
  allocate(self%ttpprol(ilg,ilev))  !
  allocate(self%ttpvrol(ilg,ilev))  !
  allocate(self%ttplrol(ilg,ilev))  ! temperature tendency from lw heating
  allocate(self%ttpsrol(ilg,ilev))  ! temperature tendency from sw heating
  allocate(self%ttpcrol(ilg,ilev))  ! temperature tendency from convection
  allocate(self%ttpmrol(ilg,ilev))  ! temperature tendency from convection

  allocate(self%qtpcrol(ilg,ilev))  ! specific humidity tendency from convection
  allocate(self%qtpmrol(ilg,ilev))  ! specific humidity tendency from convection
  allocate(self%qtpprol(ilg,ilev))  !
  allocate(self%qtpvrol(ilg,ilev))  !
  allocate(self%qtprol(ilg,ilev))  ! specific humidity tendency from model physics

  !
  !     * 3-hour save fields.
  !
  allocate(self%cldt3hrow(ilg))
  allocate(self%hfl3hrow (ilg))
  allocate(self%hfs3hrow (ilg))
  allocate(self%rof3hrol (ilg))
  allocate(self%wgl3hrow (ilg))
  allocate(self%wgf3hrow (ilg))
  allocate(self%pcp3hrow (ilg))
  allocate(self%pcpc3hrow(ilg))
  allocate(self%pcpl3hrow  (ilg))
  allocate(self%pcps3hrow(ilg))
  allocate(self%pcpn3hrow(ilg))
  allocate(self%fdl3hrow (ilg))
  allocate(self%fdlc3hrow(ilg))
  allocate(self%flg3hrow (ilg))
  allocate(self%fss3hrow (ilg))
  allocate(self%fssc3hrow(ilg))
  allocate(self%fsd3hrow (ilg))
  allocate(self%fsg3hrow (ilg))
  allocate(self%fsgc3hrow(ilg))
  allocate(self%sq3hrow  (ilg))
  allocate(self%st3hrow  (ilg))
  allocate(self%su3hrow  (ilg))
  allocate(self%sv3hrow  (ilg))

  allocate(self%olr3hrow  (ilg)) ! all-sky outgoing thermal toa
  allocate(self%fsr3hrow  (ilg)) ! all-sky outgoing solar toa
  allocate(self%olrc3hrow (ilg)) ! clear-sky outgoing thermal toa
  allocate(self%fsrc3hrow (ilg)) ! clear-sky outgoing solar toa
  allocate(self%fso3hrow  (ilg)) ! incident solar at toa
  allocate(self%pwat3hrow (ilg)) ! precipitable water
  allocate(self%clwt3hrow (ilg)) ! vertically integrated non-precipitating liquid water
  allocate(self%cict3hrow (ilg)) ! vertically integrated non-precipitating ice water
  allocate(self%pmsl3hrow (ilg)) ! sea-level pressure

  !
  !     * others.
  !
  allocate(self%iseedrow(ilg,4))
  !
  !     * lakes.
  !
  allocate(self%blakrow(ilg))
  allocate(self%hlakrow(ilg))
  allocate(self%ldmxrow(ilg))
  allocate(self%llakrow(ilg))
  allocate(self%lrimrow(ilg))
  allocate(self%lrinrow(ilg))
  allocate(self%luimrow(ilg))
  allocate(self%luinrow(ilg))
  allocate(self%lzicrow(ilg))
  if (options%cslm) then
    allocate(self%delurow(ilg))
    allocate(self%dtmprow(ilg))
    allocate(self%expwrow(ilg))
    allocate(self%gredrow(ilg))
    allocate(self%nlklrow(ilg))
    allocate(self%rhomrow(ilg))
    allocate(self%t0lkrow(ilg))
    allocate(self%tkelrow(ilg))
    allocate(self%tlakrow(ilg,nlklm))
  !
    allocate(self%flglrow(ilg))
    allocate(self%fnlrow (ilg))
    allocate(self%fsglrow(ilg))
    allocate(self%hfclrow(ilg))
    allocate(self%hfllrow(ilg))
    allocate(self%hfslrow(ilg))
    allocate(self%hmflrow(ilg))
    allocate(self%pilrow (ilg))
    allocate(self%qflrow (ilg))
  endif
  if (options%flake) then
    allocate(self%lshprow (ilg))
    allocate(self%ltavrow (ilg))
    allocate(self%lticrow (ilg))
    allocate(self%ltmxrow (ilg))
    allocate(self%ltsnrow (ilg))
    allocate(self%ltwbrow (ilg))
    allocate(self%lzsnrow (ilg))
  endif
  !
  !     * emissions.
  !
  allocate(self%eostrow (ilg))
  allocate(self%eostrol (ilg))
  !
  allocate(self%escvrow (ilg))
  allocate(self%ehcvrow (ilg))
  allocate(self%esevrow (ilg))
  allocate(self%ehevrow (ilg))
  !
  if ( options%transient_aerosol_emissions ) then
    allocate(self%fbbcrow (ilg,levwf))
    allocate(self%fbbcrol (ilg,levwf))
    allocate(self%fairrow (ilg,levair))
    allocate(self%fairrol (ilg,levair))
    if ( options%emists ) then
      allocate(self% sairrow(ilg))
      allocate(self% ssfcrow(ilg))
      allocate(self% sbiorow(ilg))
      allocate(self% sshirow(ilg))
      allocate(self% sstkrow(ilg))
      allocate(self% sfirrow(ilg))
      allocate(self% sairrol(ilg))
      allocate(self% ssfcrol(ilg))
      allocate(self% sbiorol(ilg))
      allocate(self% sshirol(ilg))
      allocate(self% sstkrol(ilg))
      allocate(self% sfirrol(ilg))
      allocate(self% oairrow(ilg))
      allocate(self% osfcrow(ilg))
      allocate(self% obiorow(ilg))
      allocate(self% oshirow(ilg))
      allocate(self% ostkrow(ilg))
      allocate(self% ofirrow(ilg))
      allocate(self% oairrol(ilg))
      allocate(self% osfcrol(ilg))
      allocate(self% obiorol(ilg))
      allocate(self% oshirol(ilg))
      allocate(self% ostkrol(ilg))
      allocate(self% ofirrol(ilg))
      allocate(self% bairrow(ilg))
      allocate(self% bsfcrow(ilg))
      allocate(self% bbiorow(ilg))
      allocate(self% bshirow(ilg))
      allocate(self% bstkrow(ilg))
      allocate(self% bfirrow(ilg))
      allocate(self% bairrol(ilg))
      allocate(self% bsfcrol(ilg))
      allocate(self% bbiorol(ilg))
      allocate(self% bshirol(ilg))
      allocate(self% bstkrol(ilg))
      allocate(self% bfirrol(ilg))
    endif
  endif
  if (options%pla .and. options%pfrc) then
    allocate(self%amldfrow(ilg,ilev))
    allocate(self%amldfrol(ilg,ilev))
    allocate(self%reamfrow(ilg,ilev))
    allocate(self%reamfrol(ilg,ilev))
    allocate(self%veamfrow(ilg,ilev))
    allocate(self%veamfrol(ilg,ilev))
    allocate(self%fr1frow(ilg,ilev))
    allocate(self%fr1frol(ilg,ilev))
    allocate(self%fr2frow(ilg,ilev))
    allocate(self%fr2frol(ilg,ilev))
    allocate(self%ssldfrow(ilg,ilev))
    allocate(self%ssldfrol(ilg,ilev))
    allocate(self%ressfrow(ilg,ilev))
    allocate(self%ressfrol(ilg,ilev))
    allocate(self%vessfrow(ilg,ilev))
    allocate(self%vessfrol(ilg,ilev))
    allocate(self%dsldfrow(ilg,ilev))
    allocate(self%dsldfrol(ilg,ilev))
    allocate(self%redsfrow(ilg,ilev))
    allocate(self%redsfrol(ilg,ilev))
    allocate(self%vedsfrow(ilg,ilev))
    allocate(self%vedsfrol(ilg,ilev))
    allocate(self%bcldfrow(ilg,ilev))
    allocate(self%bcldfrol(ilg,ilev))
    allocate(self%rebcfrow(ilg,ilev))
    allocate(self%rebcfrol(ilg,ilev))
    allocate(self%vebcfrow(ilg,ilev))
    allocate(self%vebcfrol(ilg,ilev))
    allocate(self%ocldfrow(ilg,ilev))
    allocate(self%ocldfrol(ilg,ilev))
    allocate(self%reocfrow(ilg,ilev))
    allocate(self%reocfrol(ilg,ilev))
    allocate(self%veocfrow(ilg,ilev))
    allocate(self%veocfrol(ilg,ilev))
    allocate(self%zcdnfrow(ilg,ilev))
    allocate(self%zcdnfrol(ilg,ilev))
    allocate(self%bcicfrow(ilg,ilev))
    allocate(self%bcicfrol(ilg,ilev))
    allocate(self%bcdpfrow(ilg))
    allocate(self%bcdpfrol(ilg))
  endif
  !
  !     * general tracer arrays.
  !
  allocate(self%xfsrow  (ilg,ntrac))
  allocate(self%xsfxrol (ilg,ntrac))
  allocate(self%xsfxrow (ilg,ntrac))
  allocate(self%xsrfrol (ilg,ntrac))
  allocate(self%xsrfrow (ilg,ntrac))
  allocate(self%xtpfrom (ilg,ntrac))
  allocate(self%xtphrom (ilg,ntrac))
  allocate(self%xtptrom (ilg,ntrac))
  allocate(self%xtviros (ilg,ntrac))
  allocate(self%xtvirow (ilg,ntrac))
  allocate(self%xtvirom (ilg,ntrac))
  allocate(self%xwf0rol (ilg,ilev,ntrac))
  allocate(self%xwfmrol (ilg,ilev,ntrac))
  !
  !     * land surface scheme arrays.
  !
  allocate(self%alicrot(ilg,ntld,ican+1))
  allocate(self%alvcrot(ilg,ntld,ican+1))
  allocate(self%clayrot(ilg,ntld,ignd))
  allocate(self%cmasrot(ilg,ntld,ican))
  allocate(self%dzgrow (ilg,ignd))
  allocate(self%fcanrot(ilg,ntld,ican+1))
  allocate(self%gflxrow(ilg,ignd))
  allocate(self%hfcgrow(ilg,ignd))
  allocate(self%hmfgrow(ilg,ignd))
  allocate(self%lamnrot(ilg,ntld,ican))
  allocate(self%lamxrot(ilg,ntld,ican))
  allocate(self%lnz0rot(ilg,ntld,ican+1))
  allocate(self%orgmrot(ilg,ntld,ignd))
  allocate(self%porgrow(ilg,ignd))
  allocate(self%fcaprow(ilg,ignd))
  allocate(self%dlzwrot(ilg,ntld,ignd))
  allocate(self%porgrot(ilg,ntld,ignd))
  allocate(self%thfcrot(ilg,ntld,ignd))
  allocate(self%thlwrot(ilg,ntld,ignd))
  allocate(self%thrrot (ilg,ntld,ignd))
  allocate(self%thmrot (ilg,ntld,ignd))
  allocate(self%birot  (ilg,ntld,ignd))
  allocate(self%psisrot(ilg,ntld,ignd))
  allocate(self%grksrot(ilg,ntld,ignd))
  allocate(self%thrarot(ilg,ntld,ignd))
  allocate(self%hcpsrot(ilg,ntld,ignd))
  allocate(self%tcsrot (ilg,ntld,ignd))
  allocate(self%psiwrot(ilg,ntld,ignd))
  allocate(self%zbtwrot(ilg,ntld,ignd))
  allocate(self%isndrot(ilg,ntld,ignd))
  allocate(self%qfvgrow(ilg,ignd))
  allocate(self%rootrot(ilg,ntld,ican))
  allocate(self%sandrot(ilg,ntld,ignd))
  allocate(self%tgrow  (ilg,ignd))
  allocate(self%tgrot  (ilg,ntld,ignd))
  allocate(self%thicrot(ilg,ntld,ignd))
  allocate(self%thlqrot(ilg,ntld,ignd))
  allocate(self%wgfrow (ilg,ignd))
  allocate(self%wglrow (ilg,ignd))
  !
  allocate(self%anrow  (ilg))
  allocate(self%anrot  (ilg,im))
  allocate(self%dpthrot(ilg,ntld))
  allocate(self%algdvrot(ilg,ntld))
  allocate(self%algdnrot(ilg,ntld))
  allocate(self%algwvrot(ilg,ntld))
  allocate(self%algwnrot(ilg,ntld))
  allocate(self%igdrrot(ilg,ntld))
  allocate(self%dpthrow(ilg))
  allocate(self%drnrot (ilg,ntld))
  allocate(self%drrow  (ilg))
  allocate(self%flggrow(ilg))
  allocate(self%flgnrow(ilg))
  allocate(self%flgvrow(ilg))
  allocate(self%fnlarow(ilg))
  allocate(self%fnrow  (ilg))
  allocate(self%fnrot  (ilg,im))
  allocate(self%fsggrow(ilg))
  allocate(self%fsgnrow(ilg))
  allocate(self%fsgvrow(ilg))
  allocate(self%fvgrow (ilg))
  allocate(self%fvnrow (ilg))
  allocate(self%garow  (ilg))
  allocate(self%gsnorow(ilg))
  allocate(self%hblrow (ilg))
  allocate(self%hfcnrow(ilg))
  allocate(self%hfcvrow(ilg))
  allocate(self%hflgrow(ilg))
  allocate(self%hflnrow(ilg))
  allocate(self%hflvrow(ilg))
  allocate(self%hfsgrow(ilg))
  allocate(self%hfsnrow(ilg))
  allocate(self%hfsvrow(ilg))
  allocate(self%hmfnrow(ilg))
  allocate(self%hmfvrow(ilg))
  allocate(self%ilmorow(ilg))
  allocate(self%mvrot  (ilg,ntld))
  allocate(self%mvrow  (ilg))
  allocate(self%pcpnrow(ilg))
  allocate(self%petrow (ilg))
  allocate(self%pigrow (ilg))
  allocate(self%pinrow (ilg))
  allocate(self%pivfrow(ilg))
  allocate(self%pivlrow(ilg))
  allocate(self%qfgrow (ilg))
  allocate(self%qfnrow (ilg))
  allocate(self%qfvfrow(ilg))
  allocate(self%qfvlrow(ilg))
  allocate(self%rhonrow(ilg))
  allocate(self%rhonrot(ilg,im))
  allocate(self%rofbrow(ilg))
  allocate(self%refrot (ilg,im))
  allocate(self%refrow(ilg))
  allocate(self%bcsnrot(ilg,im))
  allocate(self%bcsnrow(ilg))
  allocate(self%rofnrow(ilg))
  allocate(self%roforol(ilg))
  allocate(self%roforow(ilg))
  allocate(self%rofrol (ilg))
  allocate(self%rofrow (ilg))
  allocate(self%rofsrow(ilg))
  allocate(self%rofvrow(ilg))
  allocate(self%rovgrow(ilg))
  allocate(self%skygrow(ilg))
  allocate(self%skynrow(ilg))
  allocate(self%smltrow(ilg))
  allocate(self%socirot (ilg,ntld))
  allocate(self%tbasrow(ilg))
  allocate(self%tbasrot(ilg,ntld))
  allocate(self%tnrow  (ilg))
  allocate(self%tnrot  (ilg,im))
  allocate(self%ttrow  (ilg))
  allocate(self%ttrot  (ilg,ntld))
  allocate(self%tvrow  (ilg))
  allocate(self%tvrot  (ilg,ntld))
  allocate(self%uerow  (ilg))
  allocate(self%wtabrow(ilg))
  allocate(self%wtrgrow(ilg))
  allocate(self%wtrnrow(ilg))
  allocate(self%wtrvrow(ilg))
  allocate(self%wvfrow (ilg))
  allocate(self%wvfrot (ilg,ntld))
  allocate(self%wvlrow (ilg))
  allocate(self%wvlrot (ilg,ntld))
  allocate(self%znrow  (ilg))
  allocate(self%depbrow(ilg))
  allocate(self%tpndrot(ilg,ntld))
  allocate(self%zpndrow(ilg))
  allocate(self%zpndrot(ilg,ntld))
  allocate(self%tavrot (ilg,ntld))
  allocate(self%qavrot (ilg,ntld))
  allocate(self%wsnorow(ilg))
  allocate(self%wsnorot(ilg,im))

  allocate(self%farerot(ilg,im))
  allocate(self%tsfsrot(ilg,ntld,4))
  if (options%agcm_ctem) then
  !
  !     * ctem related variables
  !
    allocate(self%cfcanrot  (ilg,ntld,ican+1))
    allocate(self%calvcrot  (ilg,ntld,ican+1))
    allocate(self%calicrot  (ilg,ntld,ican+1))

    allocate(self%zolncrot  (ilg,ntld,ican))
    allocate(self%cmascrot  (ilg,ntld,ican))
    allocate(self%rmatcrot  (ilg,ntld,ican,  ignd))
    allocate(self%rtctmrot  (ilg,ntld,ictem, ignd))

    allocate(self%ailcrot   (ilg,ntld,ican))
    allocate(self%paicrot   (ilg,ntld,ican))
    allocate(self%slaicrot  (ilg,ntld,ican))

    allocate(self%fcancrot  (ilg,ntld,ictem))
    allocate(self%todfcrot  (ilg,ntld,ictem))
    allocate(self%ailcgrot  (ilg,ntld,ictem))
    allocate(self%slairot   (ilg,ntld,ictem))
    allocate(self%co2cg1rot (ilg,ntld,ictem))
    allocate(self%co2cg2rot (ilg,ntld,ictem))
    allocate(self%co2cs1rot (ilg,ntld,ictem))
    allocate(self%co2cs2rot (ilg,ntld,ictem))
    allocate(self%ancgrtl   (ilg,ntld,ictem))
    allocate(self%ancsrtl   (ilg,ntld,ictem))
    allocate(self%rmlcgrtl  (ilg,ntld,ictem))
    allocate(self%rmlcsrtl  (ilg,ntld,ictem))

    allocate(self%fsnowrtl  (ilg,ntld))
    allocate(self%tcanortl  (ilg,ntld))
    allocate(self%tcansrtl  (ilg,ntld))
    allocate(self%tartl     (ilg,ntld))
    allocate(self%cfluxcsrot(ilg,ntld))
    allocate(self%cfluxcgrot(ilg,ntld))

    allocate(self%tbarrtl   (ilg,ntld,ignd))
    allocate(self%tbarcrtl  (ilg,ntld,ignd))
    allocate(self%tbarcsrtl (ilg,ntld,ignd))
    allocate(self%tbargrtl  (ilg,ntld,ignd))
    allocate(self%tbargsrtl (ilg,ntld,ignd))
    allocate(self%thliqcrtl (ilg,ntld,ignd))
    allocate(self%thliqgrtl (ilg,ntld,ignd))
    allocate(self%thicecrtl (ilg,ntld,ignd))
  !
  ! * invariant.
  !
    allocate(self%wetfrow  (ilg))
    allocate(self%wetsrow  (ilg))
    allocate(self%lghtrow  (ilg))
  !
  ! * time varying.
  !
    allocate(self%soilcrot (ilg,ntld,ictem+1))
    allocate(self%litrcrot (ilg,ntld,ictem+1))
    allocate(self%rootcrot (ilg,ntld,ictem))
    allocate(self%stemcrot (ilg,ntld,ictem))
    allocate(self%gleafcrot(ilg,ntld,ictem))
    allocate(self%bleafcrot(ilg,ntld,ictem))
    allocate(self%fallhrot (ilg,ntld,ictem))
    allocate(self%posphrot (ilg,ntld,ictem))
    allocate(self%leafsrot (ilg,ntld,ictem))
    allocate(self%growtrot (ilg,ntld,ictem))
    allocate(self%lastrrot (ilg,ntld,ictem))
    allocate(self%lastsrot (ilg,ntld,ictem))
    allocate(self%thisylrot(ilg,ntld,ictem))
    allocate(self%stemhrot (ilg,ntld,ictem))
    allocate(self%roothrot (ilg,ntld,ictem))
    allocate(self%tempcrot (ilg,ntld,2))
    allocate(self%ailcbrot (ilg,ntld,ictem))
    allocate(self%bmasvrot (ilg,ntld,ictem))
    allocate(self%veghrot  (ilg,ntld,ictem))
    allocate(self%rootdrot (ilg,ntld,ictem))
  !
    allocate(self%prefrot  (ilg,ntld,ictem))
    allocate(self%newfrot  (ilg,ntld,ictem))
  !
    allocate(self%cvegrot  (ilg,ntld))
    allocate(self%cdebrot  (ilg,ntld))
    allocate(self%chumrot  (ilg,ntld))
    allocate(self%fcolrot  (ilg,ntld))
  !
  ! * ctem diagnostic output fields.
  !
    allocate(self%cvegrow(ilg))
    allocate(self%cdebrow(ilg))
    allocate(self%chumrow(ilg))
    allocate(self%clairow(ilg))
    allocate(self%cfnprow(ilg))
    allocate(self%cfnerow(ilg))
    allocate(self%cfrvrow(ilg))
    allocate(self%cfgprow(ilg))
    allocate(self%cfnbrow(ilg))
    allocate(self%cffvrow(ilg))
    allocate(self%cffdrow(ilg))
    allocate(self%cflvrow(ilg))
    allocate(self%cfldrow(ilg))
    allocate(self%cflhrow(ilg))
    allocate(self%cbrnrow(ilg))
    allocate(self%cfrhrow(ilg))
    allocate(self%cfhtrow(ilg))
    allocate(self%cflfrow(ilg))
    allocate(self%cfrdrow(ilg))
    allocate(self%cfrgrow(ilg))
    allocate(self%cfrmrow(ilg))
    allocate(self%cvglrow(ilg))
    allocate(self%cvgsrow(ilg))
    allocate(self%cvgrrow(ilg))
    allocate(self%cfnlrow(ilg))
    allocate(self%cfnsrow(ilg))
    allocate(self%cfnrrow(ilg))
    allocate(self%ch4hrow(ilg))
    allocate(self%ch4nrow(ilg))
    allocate(self%wfrarow(ilg))
    allocate(self%cw1drow(ilg))
    allocate(self%cw2drow(ilg))
    allocate(self%fcolrow(ilg))
    allocate(self%curfrow(ilg,ictem))

  !     additional ctem related cmip6 output

    allocate(self%brfrrow(ilg))  ! baresoilfrac
    allocate(self%c3crrow(ilg))  ! cropfracc3
    allocate(self%c4crrow(ilg))  ! cropfracc4
    allocate(self%crpfrow(ilg))  ! cropfrac
    allocate(self%c3grrow(ilg))  ! grassfracc3
    allocate(self%c4grrow(ilg))  ! grassfracc4
    allocate(self%grsfrow(ilg))  ! grassfrac
    allocate(self%bdtfrow(ilg))  ! treefracbdldcd
    allocate(self%betfrow(ilg))  ! treefracbdlevg
    allocate(self%ndtfrow(ilg))  ! treefracndldcd
    allocate(self%netfrow(ilg))  ! treefracndlevg
    allocate(self%treerow(ilg))  ! treefrac
    allocate(self%vegfrow(ilg))  ! vegfrac
    allocate(self%c3pfrow(ilg))  ! c3pftfrac
    allocate(self%c4pfrow(ilg))  ! c4pftfrac
    allocate(self%clndrow(ilg))  ! cland

  !
  ! instantaneous output (used for subdaily output)
  !
        allocate(self%cfgprol (ilg))! gpp
        allocate(self%cfrvrol (ilg))! ra
        allocate(self%cfrhrol (ilg))! rh
        allocate(self%cfrdrol (ilg))! rh

  endif
  !
  if ( options%explvol ) then
    allocate(self%vtaurow(ilg))
    allocate(self%vtaurol(ilg))
    allocate(self%sw_ext_sa_row(ilg,levsa,nbs))
    allocate(self%sw_ext_sa_rol(ilg,levsa,nbs))
    allocate(self%sw_ssa_sa_row(ilg,levsa,nbs))
    allocate(self%sw_ssa_sa_rol(ilg,levsa,nbs))
    allocate(self%sw_g_sa_row(ilg,levsa,nbs))
    allocate(self%sw_g_sa_rol(ilg,levsa,nbs))
    allocate(self%lw_ext_sa_row(ilg,levsa,nbl))
    allocate(self%lw_ext_sa_rol(ilg,levsa,nbl))
    allocate(self%lw_ssa_sa_row(ilg,levsa,nbl))
    allocate(self%lw_ssa_sa_rol(ilg,levsa,nbl))
    allocate(self%lw_g_sa_row(ilg,levsa,nbl))
    allocate(self%lw_g_sa_rol(ilg,levsa,nbl))
    allocate(self%w055_ext_sa_row(ilg,levsa))
    allocate(self%w055_ext_sa_rol(ilg,levsa))
    allocate(self%w055_vtau_sa_row(ilg))
    allocate(self%w055_vtau_sa_rol(ilg))
    allocate(self%w055_ext_gcm_sa_row(ilg,ilev))
    allocate(self%w055_ext_gcm_sa_rol(ilg,ilev))
    allocate(self%w110_ext_sa_row(ilg,levsa))
    allocate(self%w110_ext_sa_rol(ilg,levsa))
    allocate(self%w110_vtau_sa_row(ilg))
    allocate(self%w110_vtau_sa_rol(ilg))
    allocate(self%w110_ext_gcm_sa_row(ilg,ilev))
    allocate(self%w110_ext_gcm_sa_rol(ilg,ilev))
    allocate(self%pressure_sa_row(ilg,levsa))
    allocate(self%pressure_sa_rol(ilg,levsa))
    allocate(self%troprow(ilg))
    allocate(self%troprol(ilg))
  endif
  allocate(self%spotrow(ilg))
  allocate(self%st01row(ilg))
  allocate(self%st02row(ilg))
  allocate(self%st03row(ilg))
  allocate(self%st04row(ilg))
  allocate(self%st06row(ilg))
  allocate(self%st13row(ilg))
  allocate(self%st14row(ilg))
  allocate(self%st15row(ilg))
  allocate(self%st16row(ilg))
  allocate(self%st17row(ilg))
  allocate(self%suz0row(ilg))
  allocate(self%suz0rol(ilg))
  allocate(self%pdsfrow(ilg))
  allocate(self%pdsfrol(ilg))

  if (options%rad_flux_profs) then
  ! note that for vertical profiles
  ! level 1 is the top of atmosphere
  ! level 2 is the top of the model
  ! level ilev+2 is the surface
    allocate(self%fsaurow (ilg,ilev+2))! upward all-sky shortwave flux profile
    allocate(self%fsadrow (ilg,ilev+2))! downward all-sky shortwave flux profile
    allocate(self%flaurow (ilg,ilev+2))! upward all-sky longwave flux profile
    allocate(self%fladrow (ilg,ilev+2))! downward all-sky longwave flux profile
    allocate(self%fscurow (ilg,ilev+2))! upward clear-sky shortwave flux profile
    allocate(self%fscdrow (ilg,ilev+2))! downward clear-sky shortwave flux profile
    allocate(self%flcurow (ilg,ilev+2))! upward clear-sky longwave flux profile
    allocate(self%flcdrow (ilg,ilev+2))! downward clear-sky longwave flux profile
  endif
  allocate(self%fsaurol (ilg,ilev+2))! upward all-sky shortwave flux profile
  allocate(self%fsadrol (ilg,ilev+2))! downward all-sky shortwave flux profile
  allocate(self%flaurol (ilg,ilev+2))! upward all-sky longwave flux profile
  allocate(self%fladrol (ilg,ilev+2))! downward all-sky longwave flux profile
  allocate(self%fscurol (ilg,ilev+2))! upward clear-sky shortwave flux profile
  allocate(self%fscdrol (ilg,ilev+2))! downward clear-sky shortwave flux profile
  allocate(self%flcurol (ilg,ilev+2))! upward clear-sky longwave flux profile
  allocate(self%flcdrol (ilg,ilev+2))! downward clear-sky longwave flux profile

  if ( options%radforce ) then
    allocate(self%fsaurow_r (ilg,ilev+2,nrfp))! upward all-sky shortwave flux profile
    allocate(self%fsadrow_r (ilg,ilev+2,nrfp))! downward all-sky shortwave flux profile
    allocate(self%flaurow_r (ilg,ilev+2,nrfp))! upward all-sky longwave flux profile
    allocate(self%fladrow_r (ilg,ilev+2,nrfp))! downward all-sky longwave flux profile
    allocate(self%fscurow_r (ilg,ilev+2,nrfp))! upward clear-sky shortwave flux profile
    allocate(self%fscdrow_r (ilg,ilev+2,nrfp))! downward clear-sky shortwave flux profile
    allocate(self%flcurow_r (ilg,ilev+2,nrfp))! upward clear-sky longwave flux profile
    allocate(self%flcdrow_r (ilg,ilev+2,nrfp))! downward clear-sky longwave flux profile
    allocate(self%fsaurol_r (ilg,ilev+2,nrfp))! upward all-sky shortwave flux profile
    allocate(self%fsadrol_r (ilg,ilev+2,nrfp))! downward all-sky shortwave flux profile
    allocate(self%flaurol_r (ilg,ilev+2,nrfp))! upward all-sky longwave flux profile
    allocate(self%fladrol_r (ilg,ilev+2,nrfp))! downward all-sky longwave flux profile
    allocate(self%fscurol_r (ilg,ilev+2,nrfp))! upward clear-sky shortwave flux profile
    allocate(self%fscdrol_r (ilg,ilev+2,nrfp))! downward clear-sky shortwave flux profile
    allocate(self%flcurol_r (ilg,ilev+2,nrfp))! upward clear-sky longwave flux profile
    allocate(self%flcdrol_r (ilg,ilev+2,nrfp))! downward clear-sky longwave flux profile
  !
    allocate(self%rdtrow_r  (ilg,ilev,nrfp))
    allocate(self%rdtrol_r  (ilg,ilev,nrfp))
    allocate(self%rdtrom_r  (ilg,ilev,nrfp))
    allocate(self%hrsrow_r  (ilg,ilev,nrfp))
    allocate(self%hrlrow_r  (ilg,ilev,nrfp))
    allocate(self%hrscrow_r (ilg,ilev,nrfp))
    allocate(self%hrlcrow_r (ilg,ilev,nrfp))

    allocate(self%fsgrol_r  (ilg,nrfp))
    allocate(self%csbrol_r  (ilg,nrfp))
    allocate(self%fssrol_r  (ilg,nrfp))
    allocate(self%fsscrol_r (ilg,nrfp))
    allocate(self%clbrol_r  (ilg,nrfp))
    allocate(self%flgrol_r  (ilg,nrfp))
    allocate(self%fdlrol_r  (ilg,nrfp))
    allocate(self%fdlcrol_r (ilg,nrfp))
    allocate(self%fsrrol_r  (ilg,nrfp))
    allocate(self%fsrcrol_r (ilg,nrfp))
    allocate(self%fsorol_r  (ilg,nrfp))
    allocate(self%olrrol_r  (ilg,nrfp))
    allocate(self%olrcrol_r (ilg,nrfp))
    allocate(self%fslorol_r (ilg,nrfp))

    allocate(self%csbrot_r  (ilg,im,nrfp))
    allocate(self%clbrot_r  (ilg,im,nrfp))
    allocate(self%fsgrot_r  (ilg,im,nrfp))
    allocate(self%flgrot_r  (ilg,im,nrfp))
    allocate(self%kthrol    (ilg))
  endif
  if ( options%tprhs ) allocate(self%ttprow (ilg,ilev))
  if ( options%qprhs ) allocate(self%qtprow (ilg,ilev))
  if ( options%uprhs ) allocate(self%utprow (ilg,ilev))
  if ( options%vprhs ) allocate(self%vtprow (ilg,ilev))
  if ( options%qconsav ) then
    allocate(self%qaddrow(ilg,2))
    allocate(self%qtphrow(ilg,2))
    allocate(self%qtpfrow(ilg,ilev))
  endif
  if ( options%tprhsc ) then
    allocate(self%ttpcrow(ilg,ilev))
    allocate(self%ttpkrow(ilg,ilev))
    allocate(self%ttpmrow(ilg,ilev))
    allocate(self%ttpnrow(ilg,ilev))
    allocate(self%ttpprow(ilg,ilev))
    allocate(self%ttpvrow(ilg,ilev))
  endif
  if ( options%tprhsc .or. options%radforce) then
    allocate(self%ttplrow(ilg,ilev))
    allocate(self%ttpsrow(ilg,ilev))
    allocate(self%ttscrow(ilg,ilev))
    allocate(self%ttlcrow(ilg,ilev))
  endif
  if ( options%qprhsc ) then
    allocate(self%qtpcrow(ilg,ilev))
    allocate(self%qtpmrow(ilg,ilev))
    allocate(self%qtpprow(ilg,ilev))
    allocate(self%qtpvrow(ilg,ilev))
  endif
  if ( options%uprhsc ) then
    allocate(self%utpcrow(ilg,ilev))
    allocate(self%utpgrow(ilg,ilev))
    allocate(self%utpnrow(ilg,ilev))
    allocate(self%utpsrow(ilg,ilev))
    allocate(self%utpvrow(ilg,ilev))
  endif
  if ( options%vprhsc ) then
    allocate(self%vtpcrow(ilg,ilev))
    allocate(self%vtpgrow(ilg,ilev))
    allocate(self%vtpnrow(ilg,ilev))
    allocate(self%vtpsrow(ilg,ilev))
    allocate(self%vtpvrow(ilg,ilev))
  endif
  if ( options%xconsav ) then
    allocate(self%xaddrow(ilg,2,ntrac))
    allocate(self%xtphrow(ilg,2,ntrac))
    allocate(self%xtpfrow(ilg,ilev,ntrac))
  endif
  if ( options%xprhs ) allocate(self%xtprow (ilg,ilev,ntrac))
  if ( options%xprhsc ) then
    allocate(self%xtpcrow(ilg,ilev,ntrac))
    allocate(self%xtpmrow(ilg,ilev,ntrac))
    allocate(self%xtpprow(ilg,ilev,ntrac))
    allocate(self%xtpvrow(ilg,ilev,ntrac))
  endif
  if ( options%xtraconv ) then
    allocate(self%bcdrow (ilg))
    allocate(self%bcsrow (ilg))
    allocate(self%caperow(ilg))
    allocate(self%cdcbrow(ilg))
    allocate(self%cinhrow(ilg))
    allocate(self%cscbrow(ilg))
    allocate(self%dmcrow (ilg,ilev))
    allocate(self%dmcdrow(ilg,ilev))
    allocate(self%dmcurow(ilg,ilev))
    allocate(self%smcrow (ilg,ilev))
    allocate(self%tcdrow (ilg))
    allocate(self%tcsrow (ilg))
  endif
  if ( options%xtrachem ) then
    allocate(self%dd4row (ilg))
    allocate(self%dox4row(ilg))
    allocate(self%doxdrow(ilg))
    allocate(self%esdrow (ilg))
    allocate(self%esfsrow(ilg))
    allocate(self%eaisrow(ilg))
    allocate(self%estsrow(ilg))
    allocate(self%efisrow(ilg))
    allocate(self%esfbrow(ilg))
    allocate(self%eaibrow(ilg))
    allocate(self%estbrow(ilg))
    allocate(self%efibrow(ilg))
    allocate(self%esforow(ilg))
    allocate(self%eaiorow(ilg))
    allocate(self%estorow(ilg))
    allocate(self%efiorow(ilg))
    allocate(self%edslrow(ilg))
    allocate(self%edsorow(ilg))
    allocate(self%esvcrow(ilg))
    allocate(self%esverow(ilg))
    allocate(self%noxdrow(ilg))
    allocate(self%wdd4row(ilg))
    allocate(self%wdl4row(ilg))
    allocate(self%wds4row(ilg))
    if (.not. options%pla) then
      allocate(self%dddrow (ilg))
      allocate(self%ddbrow (ilg))
      allocate(self%ddorow (ilg))
      allocate(self%ddsrow (ilg))
      allocate(self%wdldrow(ilg))
      allocate(self%wdlbrow(ilg))
      allocate(self%wdlorow(ilg))
      allocate(self%wdlsrow(ilg))
      allocate(self%wdddrow(ilg))
      allocate(self%wddbrow(ilg))
      allocate(self%wddorow(ilg))
      allocate(self%wddsrow(ilg))
      allocate(self%wdsdrow(ilg))
      allocate(self%wdsbrow(ilg))
      allocate(self%wdsorow(ilg))
      allocate(self%wdssrow(ilg))
      allocate(self%dd6row (ilg))
      allocate(self%phdrow (ilg,ilev))
      allocate(self%phlrow (ilg,ilev))
      allocate(self%phsrow (ilg,ilev))
      allocate(self%sdhprow(ilg))
      allocate(self%sdo3row(ilg))
      allocate(self%slhprow(ilg))
      allocate(self%slo3row(ilg))
      allocate(self%sshprow(ilg))
      allocate(self%sso3row(ilg))
      allocate(self%wdd6row(ilg))
      allocate(self%wdl6row(ilg))
      allocate(self%wds6row(ilg))
    endif
  endif
  if (options%pla .and. options%pam) then
    allocate(self%ssldrow (ilg,ilev))
    allocate(self%ressrow (ilg,ilev))
    allocate(self%vessrow (ilg,ilev))
    allocate(self%dsldrow (ilg,ilev))
    allocate(self%redsrow (ilg,ilev))
    allocate(self%vedsrow (ilg,ilev))
    allocate(self%bcldrow (ilg,ilev))
    allocate(self%rebcrow (ilg,ilev))
    allocate(self%vebcrow (ilg,ilev))
    allocate(self%ocldrow (ilg,ilev))
    allocate(self%reocrow (ilg,ilev))
    allocate(self%veocrow (ilg,ilev))
    allocate(self%amldrow (ilg,ilev))
    allocate(self%reamrow (ilg,ilev))
    allocate(self%veamrow (ilg,ilev))
    allocate(self%fr1row  (ilg,ilev))
    allocate(self%fr2row  (ilg,ilev))
    allocate(self%zcdnrow (ilg,ilev))
    allocate(self%bcicrow (ilg,ilev))
    allocate(self%oednrow (ilg,ilev,kextt))
    allocate(self%oercrow (ilg,ilev,kextt))
    allocate(self%oidnrow (ilg,ilev))
    allocate(self%oircrow (ilg,ilev))
    allocate(self%svvbrow (ilg,ilev))
    allocate(self%psvvrow (ilg,ilev))
    allocate(self%svmbrow (ilg,ilev,nrmfld))
    allocate(self%svcbrow (ilg,ilev,nrmfld))
    allocate(self%pnvbrow (ilg,ilev,isaintt))
    allocate(self%pnmbrow (ilg,ilev,isaintt,nrmfld))
    allocate(self%pncbrow (ilg,ilev,isaintt,nrmfld))
    allocate(self%psvbrow (ilg,ilev,isaintt,kintt))
    allocate(self%psmbrow (ilg,ilev,isaintt,kintt,nrmfld))
    allocate(self%pscbrow (ilg,ilev,isaintt,kintt,nrmfld))
    allocate(self%qnvbrow (ilg,ilev,isaintt))
    allocate(self%qnmbrow (ilg,ilev,isaintt,nrmfld))
    allocate(self%qncbrow (ilg,ilev,isaintt,nrmfld))
    allocate(self%qsvbrow (ilg,ilev,isaintt,kintt))
    allocate(self%qsmbrow (ilg,ilev,isaintt,kintt,nrmfld))
    allocate(self%qscbrow (ilg,ilev,isaintt,kintt,nrmfld))
    allocate(self%qgvbrow (ilg,ilev))
    allocate(self%qgmbrow (ilg,ilev,nrmfld))
    allocate(self%qgcbrow (ilg,ilev,nrmfld))
    allocate(self%qdvbrow (ilg,ilev))
    allocate(self%qdmbrow (ilg,ilev,nrmfld))
    allocate(self%qdcbrow (ilg,ilev,nrmfld))
    allocate(self%onvbrow (ilg,ilev,isaintt))
    allocate(self%onmbrow (ilg,ilev,isaintt,nrmfld))
    allocate(self%oncbrow (ilg,ilev,isaintt,nrmfld))
    allocate(self%osvbrow (ilg,ilev,isaintt,kintt))
    allocate(self%osmbrow (ilg,ilev,isaintt,kintt,nrmfld))
    allocate(self%oscbrow (ilg,ilev,isaintt,kintt,nrmfld))
    allocate(self%ogvbrow (ilg,ilev))
    allocate(self%ogmbrow (ilg,ilev,nrmfld))
    allocate(self%ogcbrow (ilg,ilev,nrmfld))
    allocate(self%devbrow (ilg,ilev,kextt))
    allocate(self%pdevrow (ilg,ilev,kextt))
    allocate(self%dembrow (ilg,ilev,kextt,nrmfld))
    allocate(self%decbrow (ilg,ilev,kextt,nrmfld))
    allocate(self%divbrow (ilg,ilev))
    allocate(self%pdivrow (ilg,ilev))
    allocate(self%dimbrow (ilg,ilev,nrmfld))
    allocate(self%dicbrow (ilg,ilev,nrmfld))
    allocate(self%revbrow (ilg,ilev,kextt))
    allocate(self%prevrow (ilg,ilev,kextt))
    allocate(self%rembrow (ilg,ilev,kextt,nrmfld))
    allocate(self%recbrow (ilg,ilev,kextt,nrmfld))
    allocate(self%rivbrow (ilg,ilev))
    allocate(self%privrow (ilg,ilev))
    allocate(self%rimbrow (ilg,ilev,nrmfld))
    allocate(self%ricbrow (ilg,ilev,nrmfld))
    allocate(self%sulirow (ilg,ilev))
    allocate(self%rsuirow (ilg,ilev))
    allocate(self%vsuirow (ilg,ilev))
    allocate(self%f1surow (ilg,ilev))
    allocate(self%f2surow (ilg,ilev))
    allocate(self%bclirow (ilg,ilev))
    allocate(self%rbcirow (ilg,ilev))
    allocate(self%vbcirow (ilg,ilev))
    allocate(self%f1bcrow (ilg,ilev))
    allocate(self%f2bcrow (ilg,ilev))
    allocate(self%oclirow (ilg,ilev))
    allocate(self%rocirow (ilg,ilev))
    allocate(self%vocirow (ilg,ilev))
    allocate(self%f1ocrow (ilg,ilev))
    allocate(self%f2ocrow (ilg,ilev))
    if ( options%xtrapla1 ) then
      allocate(self%sncnrow (ilg,ilev))
      allocate(self%ssunrow (ilg,ilev))
      allocate(self%scndrow (ilg,ilev))
      allocate(self%sgsprow (ilg,ilev))
      allocate(self%ccnrow  (ilg,ilev))
      allocate(self%cc02row (ilg,ilev))
      allocate(self%cc04row (ilg,ilev))
      allocate(self%cc08row (ilg,ilev))
      allocate(self%cc16row (ilg,ilev))
      allocate(self%ccnerow (ilg,ilev))
      allocate(self%acasrow (ilg,ilev))
      allocate(self%acoarow (ilg,ilev))
      allocate(self%acbcrow (ilg,ilev))
      allocate(self%acssrow (ilg,ilev))
      allocate(self%acmdrow (ilg,ilev))
      allocate(self%ntrow   (ilg,ilev))
      allocate(self%n20row  (ilg,ilev))
      allocate(self%n50row  (ilg,ilev))
      allocate(self%n100row (ilg,ilev))
      allocate(self%n200row (ilg,ilev))
      allocate(self%wtrow   (ilg,ilev))
      allocate(self%w20row  (ilg,ilev))
      allocate(self%w50row  (ilg,ilev))
      allocate(self%w100row (ilg,ilev))
      allocate(self%w200row (ilg,ilev))
      allocate(self%rcrirow (ilg,ilev))
      allocate(self%supsrow (ilg,ilev))
      allocate(self%henrrow (ilg,ilev))
      allocate(self%o3frrow (ilg,ilev))
      allocate(self%h2o2frrow(ilg,ilev))
      allocate(self%wparrow (ilg,ilev))
      allocate(self%pm25row (ilg,ilev))
      allocate(self%pm10row (ilg,ilev))
      allocate(self%dm25row (ilg,ilev))
      allocate(self%dm10row (ilg,ilev))
      allocate(self%vncnrow (ilg))
      allocate(self%vasnrow (ilg))
      allocate(self%vscdrow (ilg))
      allocate(self%vgsprow (ilg))
      allocate(self%voaerow (ilg))
      allocate(self%vbcerow (ilg))
      allocate(self%vaserow (ilg))
      allocate(self%vmderow (ilg))
      allocate(self%vsserow (ilg))
      allocate(self%voawrow (ilg))
      allocate(self%vbcwrow (ilg))
      allocate(self%vaswrow (ilg))
      allocate(self%vmdwrow (ilg))
      allocate(self%vsswrow (ilg))
      allocate(self%voadrow (ilg))
      allocate(self%vbcdrow (ilg))
      allocate(self%vasdrow (ilg))
      allocate(self%vmddrow (ilg))
      allocate(self%vssdrow (ilg))
      allocate(self%voagrow (ilg))
      allocate(self%vbcgrow (ilg))
      allocate(self%vasgrow (ilg))
      allocate(self%vmdgrow (ilg))
      allocate(self%vssgrow (ilg))
      allocate(self%voacrow (ilg))
      allocate(self%vbccrow (ilg))
      allocate(self%vascrow (ilg))
      allocate(self%vmdcrow (ilg))
      allocate(self%vsscrow (ilg))
      allocate(self%vasirow (ilg))
      allocate(self%vas1row (ilg))
      allocate(self%vas2row (ilg))
      allocate(self%vas3row (ilg))
      allocate(self%vccnrow (ilg))
      allocate(self%vcnerow (ilg))
    endif
    if ( options%xtrapla2 ) then
      allocate(self%cornrow (ilg,ilev))
      allocate(self%cormrow (ilg,ilev))
      allocate(self%rsn1row (ilg,ilev))
      allocate(self%rsm1row (ilg,ilev))
      allocate(self%rsn2row (ilg,ilev))
      allocate(self%rsm2row (ilg,ilev))
      allocate(self%rsn3row (ilg,ilev))
      allocate(self%rsm3row (ilg,ilev))
      allocate(self%sdnurow (ilg,ilev,isdnum))
      allocate(self%sdmarow (ilg,ilev,isdnum))
      allocate(self%sdacrow (ilg,ilev,isdnum))
      allocate(self%sdcorow (ilg,ilev,isdnum))
      allocate(self%sssnrow (ilg,ilev,isdnum))
      allocate(self%smdnrow (ilg,ilev,isdnum))
      allocate(self%sianrow (ilg,ilev,isdnum))
      allocate(self%sssmrow (ilg,ilev,isdnum))
      allocate(self%smdmrow (ilg,ilev,isdnum))
      allocate(self%sewmrow (ilg,ilev,isdnum))
      allocate(self%ssumrow (ilg,ilev,isdnum))
      allocate(self%socmrow (ilg,ilev,isdnum))
      allocate(self%sbcmrow (ilg,ilev,isdnum))
      allocate(self%siwmrow (ilg,ilev,isdnum))
      allocate(self%sdvlrow (ilg,isdiag))
      allocate(self%vrn1row (ilg))
      allocate(self%vrm1row (ilg))
      allocate(self%vrn2row (ilg))
      allocate(self%vrm2row (ilg))
      allocate(self%vrn3row (ilg))
      allocate(self%vrm3row (ilg))
      allocate(self%defarow(ilg))
      allocate(self%defcrow(ilg))
      allocate(self%dmacrow(ilg,isdust))
      allocate(self%dmcorow(ilg,isdust))
      allocate(self%dnacrow(ilg,isdust))
      allocate(self%dncorow(ilg,isdust))
      allocate(self%defxrow(ilg,isdiag))
      allocate(self%defnrow(ilg,isdiag))
      allocate(self%tnssrow(ilg))          ! total number for sea salt
      allocate(self%tnmdrow(ilg))          ! total number for mineral dust
      allocate(self%tniarow(ilg))          ! total number for internally mixed aerosol
      allocate(self%tmssrow(ilg))          ! total number for sea salt
      allocate(self%tmmdrow(ilg))          ! total mass for mineral dust
      allocate(self%tmocrow(ilg))          ! total mass for organic carbon
      allocate(self%tmbcrow(ilg))          ! total mass for black carbon
      allocate(self%tmsprow(ilg))          ! total mass for annonia sulphate
      allocate(self%snssrow(ilg,isdnum))   ! number size distribution for sea salt
      allocate(self%snmdrow(ilg,isdnum))   ! number size distribution for mineral
      allocate(self%sniarow(ilg,isdnum))   ! number size distribution for internally mixed aerosol
      allocate(self%smssrow(ilg,isdnum))   ! mass size distribution for sea salt
      allocate(self%smmdrow(ilg,isdnum))   ! mass size distribution for mineral dust
      allocate(self%smocrow(ilg,isdnum))   ! mass size distribution for organic carbon
      allocate(self%smbcrow(ilg,isdnum))   ! mass size distribution for black carbon
      allocate(self%smsprow(ilg,isdnum))   ! mass size distribution for annonia sulphate
      allocate(self%siwhrow(ilg,isdnum))   ! water for internally mixed aerosols
      allocate(self%sewhrow(ilg,isdnum))   ! water for externally mixed aerosols
    endif
  endif
  if ( options%xtrals ) then
    allocate(self%aggrow (ilg,ilev))
    allocate(self%autrow (ilg,ilev))
    allocate(self%cndrow (ilg,ilev))
    allocate(self%deprow (ilg,ilev))
    allocate(self%evprow (ilg,ilev))
    allocate(self%frhrow (ilg,ilev))
    allocate(self%frkrow (ilg,ilev))
    allocate(self%frsrow (ilg,ilev))
    allocate(self%mltirow(ilg,ilev))
    allocate(self%mltsrow(ilg,ilev))
    allocate(self%raclrow(ilg,ilev))
    allocate(self%rainrow(ilg,ilev))
    allocate(self%sacirow(ilg,ilev))
    allocate(self%saclrow(ilg,ilev))
    allocate(self%snowrow(ilg,ilev))
    allocate(self%subrow (ilg,ilev))
    allocate(self%sedirow (ilg,ilev))
    allocate(self%rliqrow(ilg,ilev))
    allocate(self%ricerow(ilg,ilev))
    allocate(self%rlncrow(ilg,ilev))
    allocate(self%cliqrow(ilg,ilev))
    allocate(self%cicerow(ilg,ilev))
    allocate(self%rliqrol(ilg,ilev))
    allocate(self%ricerol(ilg,ilev))
    allocate(self%rlncrol(ilg,ilev))
    allocate(self%cliqrol(ilg,ilev))
    allocate(self%cicerol(ilg,ilev))
  !
    allocate(self%vaggrow(ilg))
    allocate(self%vautrow(ilg))
    allocate(self%vcndrow(ilg))
    allocate(self%vdeprow(ilg))
    allocate(self%vevprow(ilg))
    allocate(self%vfrhrow(ilg))
    allocate(self%vfrkrow(ilg))
    allocate(self%vfrsrow(ilg))
    allocate(self%vmlirow(ilg))
    allocate(self%vmlsrow(ilg))
    allocate(self%vrclrow(ilg))
    allocate(self%vscirow(ilg))
    allocate(self%vsclrow(ilg))
    allocate(self%vsubrow(ilg))
    allocate(self%vsedirow(ilg))
    allocate(self%reliqrow(ilg))
    allocate(self%reicerow(ilg))
    allocate(self%cldliqrow(ilg))
    allocate(self%cldicerow(ilg))
    allocate(self%ctlncrow(ilg))
    allocate(self%cllncrow(ilg))
    allocate(self%reliqrol(ilg))
    allocate(self%reicerol(ilg))
    allocate(self%cldliqrol(ilg))
    allocate(self%cldicerol(ilg))
    allocate(self%ctlncrol(ilg))
    allocate(self%cllncrol(ilg))

  endif
  if (options%aodpth) then
  !
    allocate(self%exb1row(ilg))
    allocate(self%exb2row(ilg))
    allocate(self%exb3row(ilg))
    allocate(self%exb4row(ilg))
    allocate(self%exb5row(ilg))
    allocate(self%exbtrow(ilg))
    allocate(self%odb1row(ilg))
    allocate(self%odb2row(ilg))
    allocate(self%odb3row(ilg))
    allocate(self%odb4row(ilg))
    allocate(self%odb5row(ilg))
    allocate(self%odbtrow(ilg))
    allocate(self%odbvrow(ilg))
    allocate(self%ofb1row(ilg))
    allocate(self%ofb2row(ilg))
    allocate(self%ofb3row(ilg))
    allocate(self%ofb4row(ilg))
    allocate(self%ofb5row(ilg))
    allocate(self%ofbtrow(ilg))
    allocate(self%abb1row(ilg))
    allocate(self%abb2row(ilg))
    allocate(self%abb3row(ilg))
    allocate(self%abb4row(ilg))
    allocate(self%abb5row(ilg))
    allocate(self%abbtrow(ilg))
  !
    allocate(self%exb1rol(ilg))
    allocate(self%exb2rol(ilg))
    allocate(self%exb3rol(ilg))
    allocate(self%exb4rol(ilg))
    allocate(self%exb5rol(ilg))
    allocate(self%exbtrol(ilg))
    allocate(self%odb1rol(ilg))
    allocate(self%odb2rol(ilg))
    allocate(self%odb3rol(ilg))
    allocate(self%odb4rol(ilg))
    allocate(self%odb5rol(ilg))
    allocate(self%odbtrol(ilg))
    allocate(self%odbvrol(ilg))
    allocate(self%ofb1rol(ilg))
    allocate(self%ofb2rol(ilg))
    allocate(self%ofb3rol(ilg))
    allocate(self%ofb4rol(ilg))
    allocate(self%ofb5rol(ilg))
    allocate(self%ofbtrol(ilg))
    allocate(self%abb1rol(ilg))
    allocate(self%abb2rol(ilg))
    allocate(self%abb3rol(ilg))
    allocate(self%abb4rol(ilg))
    allocate(self%abb5rol(ilg))
    allocate(self%abbtrol(ilg))
  !
    allocate(self%exs1row(ilg))
    allocate(self%exs2row(ilg))
    allocate(self%exs3row(ilg))
    allocate(self%exs4row(ilg))
    allocate(self%exs5row(ilg))
    allocate(self%exstrow(ilg))
    allocate(self%ods1row(ilg))
    allocate(self%ods2row(ilg))
    allocate(self%ods3row(ilg))
    allocate(self%ods4row(ilg))
    allocate(self%ods5row(ilg))
    allocate(self%odstrow(ilg))
    allocate(self%odsvrow(ilg))
    allocate(self%ofs1row(ilg))
    allocate(self%ofs2row(ilg))
    allocate(self%ofs3row(ilg))
    allocate(self%ofs4row(ilg))
    allocate(self%ofs5row(ilg))
    allocate(self%ofstrow(ilg))
    allocate(self%abs1row(ilg))
    allocate(self%abs2row(ilg))
    allocate(self%abs3row(ilg))
    allocate(self%abs4row(ilg))
    allocate(self%abs5row(ilg))
    allocate(self%abstrow(ilg))
  !
    allocate(self%exs1rol(ilg))
    allocate(self%exs2rol(ilg))
    allocate(self%exs3rol(ilg))
    allocate(self%exs4rol(ilg))
    allocate(self%exs5rol(ilg))
    allocate(self%exstrol(ilg))
    allocate(self%ods1rol(ilg))
    allocate(self%ods2rol(ilg))
    allocate(self%ods3rol(ilg))
    allocate(self%ods4rol(ilg))
    allocate(self%ods5rol(ilg))
    allocate(self%odstrol(ilg))
    allocate(self%odsvrol(ilg))
    allocate(self%ofs1rol(ilg))
    allocate(self%ofs2rol(ilg))
    allocate(self%ofs3rol(ilg))
    allocate(self%ofs4rol(ilg))
    allocate(self%ofs5rol(ilg))
    allocate(self%ofstrol(ilg))
    allocate(self%abs1rol(ilg))
    allocate(self%abs2rol(ilg))
    allocate(self%abs3rol(ilg))
    allocate(self%abs4rol(ilg))
    allocate(self%abs5rol(ilg))
    allocate(self%abstrol(ilg))
  !
  endif
  if ( options%use_cosp ) then
  ! cosp input
    allocate(self%rmixrow(ilg,ilev))! rain mixing ratio
    allocate(self%smixrow(ilg,ilev))! snow mixing ratio
    allocate(self%rrefrow(ilg,ilev))! rain effective particle radius
    allocate(self%srefrow(ilg,ilev))! snow effective particle radius
  endif
  if ( options%xtradust ) then
    allocate(self%duwdrow(ilg))
    allocate(self%dustrow(ilg))
    allocate(self%duthrow(ilg))
    allocate(self%usmkrow(ilg))
    allocate(self%fallrow(ilg))
    allocate(self%fa10row(ilg))
    allocate(self%fa2row(ilg))
    allocate(self%fa1row(ilg))
    allocate(self%gustrow(ilg))
    allocate(self%zspdrow(ilg))
    allocate(self%vgfrrow(ilg))
    allocate(self%smfrrow(ilg))
  endif
  if ( options%x01 ) allocate(self%x01row (ilg,ilev,ntrac))
  if ( options%x02 ) allocate(self%x02row (ilg,ilev,ntrac))
  if ( options%x03 ) allocate(self%x03row (ilg,ilev,ntrac))
  if ( options%x04 ) allocate(self%x04row (ilg,ilev,ntrac))
  if ( options%x05 ) allocate(self%x05row (ilg,ilev,ntrac))
  if ( options%x06 ) allocate(self%x06row (ilg,ilev,ntrac))
  if ( options%x07 ) allocate(self%x07row (ilg,ilev,ntrac))
  if ( options%x08 ) allocate(self%x08row (ilg,ilev,ntrac))
  if ( options%x09 ) allocate(self%x09row (ilg,ilev,ntrac))