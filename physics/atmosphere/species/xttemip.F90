
!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine xttemip(pa,xemis,                    &
                   dbcem1,dbcem2,dbcem3,dbcem4, &
                   docem1,docem2,docem3,docem4, &
                   dsuem1,dsuem2,dsuem3,dsuem4, &
                   zair,levair,levwf,           &
                   pressg,dshj,zf,zfs,ztmst,    &
                   throw, zh, ph, shj, pltop,   & 
                   il1,il2,ilg,ilev,ntrac)
  !
  use phys_consts,      only : grav
  use tracers_info_mod, only: iso2
  use agcm_types_mod,   only: phys_arrays_type, phys_options
  use sdemi,            only: sue1, sue2, sue3, sue4

  !
  implicit none
  integer, intent(in) :: il1   !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2   !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilev  !< Number of vertical levels \f$[unitless]\f$
  integer, intent(in) :: ilg   !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: ntrac !< Total number of tracers in atmospheric model \f$[unitless]\f$
  !
  integer, intent(in) :: levair   !< Number of vertical layers for aircraft emissions input data \f$[unitless]\f$
  integer, intent(in) :: levwf    !< Number of vertical layers for wildfire emissions input data \f$[unitless]\f$
  !
  real, intent(in), dimension(levair) :: zair     !< Reference heights for aircraft emissions \f$[m]\f$
  real, intent(in), dimension(ilg) :: pressg      !< Surface pressure \f$[Pa]\f$
  real, intent(in), dimension(ilg,ilev)  :: dshj  !< Thickness of thermodynamic layers in eta coordinates \f$[unitless]\f$
  real, intent(in) :: ztmst
  !
  type(phys_arrays_type), intent(inout) :: pa
  !
  real, intent(in), dimension(ilg,ilev)    :: throw !< Physics internal field for temperature \f$[K]\f$
  real, intent(in), dimension(ilg,ilev)    :: dshj  !< Thickness of thermodynamic layers in eta coordinates \f$[unitless]\f$
  real, intent(in), dimension(ilg,ilev)    :: shj   !< Eta-level for mid-point of thermodynamic layer \f$[unitless]\f$
  real, intent(in), dimension(ilg,ilev)    :: gp    !< geopotential height\f$[m^2/s^2]\f$
  real, intent(in), dimension(ilg,ilev)    :: ph    !< pressure \f$[hPa]\f$
  real, intent(in), dimension(ilg,ilev)    :: zh    !< height above ground \f$[m]\f$
  real, intent(in), dimension(ilg,ilev)    :: zf    !< Variable description\f$[units]\f$
  real, intent(in),  dimension(ilg,ilev+1) :: zfs   !< Variable description\f$[units]\f$
  !
  real, intent(out), dimension(ilg,ilev) :: dbcem1 !< BC emissions from biomass burning \f$[kg/kg/sec]\f$
  real, intent(out), dimension(ilg,ilev) :: dbcem2 !< BC emissions from fossil fuels \f$[kg/kg/sec]\f$
  real, intent(out), dimension(ilg,ilev) :: dbcem3 !< BC emissions from aviation \f$[kg/kg/sec]\f$
  real, intent(out), dimension(ilg,ilev) :: dbcem4 !< BC emissions from shipping \f$[kg/kg/sec]\f$
  real, intent(out), dimension(ilg,ilev) :: docem1 !< OC emissions from biomass burning \f$[kg/kg/sec]\f$
  real, intent(out), dimension(ilg,ilev) :: docem2 !< OC emissions from fossil fuels \f$[kg/kg/sec]\f$
  real, intent(out), dimension(ilg,ilev) :: docem3 !< OC emissions from aviation \f$[kg/kg/sec]\f$
  real, intent(out), dimension(ilg,ilev) :: docem4 !< OC emissions from shipping \f$[kg/kg/sec]\f$
  real, intent(out), dimension(ilg,ilev) :: dsuem1 !< Ammonium sulphate emissions from biomass burning \f$[kg/kg/sec]\f$
  real, intent(out), dimension(ilg,ilev) :: dsuem2 !< Ammonium sulphate emissions from fossil fuels \f$[kg/kg/sec]\f$
  real, intent(out), dimension(ilg,ilev) :: dsuem3 !< Ammonium sulphate emissions from aviation \f$[kg/kg/sec]\f$
  real, intent(out), dimension(ilg,ilev) :: dsuem4 !< Ammonium sulphate emissions from shipping \f$[kg/kg/sec]\f$
  real, intent(out), dimension(ilg,ilev,ntrac) :: xemis !< Emissions (will only hold gas-phase SO2) \f$[units]\f$
  real, intent(out), dimension(ilg)            :: pltop !< Fire plume top height from cffeps_plume \f$[m]\f$ 
  !
  !==================================================================
  ! physical (adjustable) parameters
  !
  real, parameter :: ws = 32.064     ! molec wgt of s [kg/mol]
  real, parameter :: wh2so4 = 98.073 ! molec wgt of h2so4 (sulfuric acid) [kg/mol]
  real, parameter :: wnh3 = 17.030   ! molec wgt of nh3 [kg/mol]
  real, parameter :: wamsul = wh2so4 + 2. * wnh3 ! molec wgt of (nh4)2so4 [kg/mol]
  real, parameter :: oc2pom = 1.4
  real, dimension(6), parameter :: zwf = [100., 500., 1000., 2000., 3000., 6000.]
  !
  !==================================================================
  !
  real :: bbbe
  real :: bffe
  real :: dul
  real :: dz
  real :: fact
  integer :: il
  integer :: k
  integer :: l
  real :: obbe
  real :: offe
  real :: rlh
  real :: ruh
  real :: sbbe
  real :: sffe
  real :: wgt
  real :: zmax
  real :: zmin
  real :: psuef1
  real :: psuef2
  real :: psuef3
  real :: psuef4
  integer, dimension(ilg) :: llow
  integer, dimension(ilg) :: lhgh
  real, dimension(ilg) :: tmpemibc  !< temporary array for BC emissions
  real, dimension(ilg) :: tmpemioc  !< temporary array for OC emissions
  real, dimension(ilg) :: tmpemiso2 !< temporary array for SO2 emissions
  !
  !-------------------------------------------------------------------
  !     * check dimensions.
  !
  if (levwf  /= 6) call xit("xttemi", - 1)
  if (levair /= 25) call xit("xttemi", - 2)
  !
  !-------------------------------------------------------------------
  !     * initialize emission fields.
  !
  dbcem1(il1:il2,:) = 0.
  dbcem2(il1:il2,:) = 0.
  dbcem3(il1:il2,:) = 0.
  dbcem4(il1:il2,:) = 0.
  docem1(il1:il2,:) = 0.
  docem2(il1:il2,:) = 0.
  docem3(il1:il2,:) = 0.
  docem4(il1:il2,:) = 0.
  dsuem1(il1:il2,:) = 0.
  dsuem2(il1:il2,:) = 0.
  dsuem3(il1:il2,:) = 0.
  dsuem4(il1:il2,:) = 0.
  !-------------------------------------------------------------------
  !     * primary particle emission efficiencies
  !
  psuef1 = sue1%cnveff
  psuef2 = sue2%cnveff
  psuef3 = sue3%cnveff
  psuef4 = sue4%cnveff

  !==================================================================
  !
  !     * PAM groups aerosol emissions into 4 categories: 
  !
  !       dXXem1: biomass burning related emissions
  !               if using prescribed burning from lltrans: 
  !                   surface: anthro burning, grassfires, etc
  !                   3D: forest fires; distrib via plume height
  !               if using prognostic emissions from classic/ctem: 
  !                   no need to separate into surface vs elevated
  !                   if using CFFEPS plume height: calculate injection height
  !                   else: inject at climatological plume height 
  !       dXXem2: fossil fuel related emissions
  !               surface: surface-level fossil fuel emissions
  !               3D: anthro stack emissions (100-300m)
  !       dXXem3: aviation emissions
  !               3D: distributed via FAIR 
  !       dXXem4: shipping emissions
  !               surface: all intl shipping emissions
  !
  !      where XX = bc, oc, su 
  !
  !      Work through these categories in order. For each, handle 
  !      surface and 3D emissions separately. First combine input
  !      sectors if necessary. Then inject into the appropriate levels, 
  !      additionally scaling by: 
  !
  !        - BC: nothing
  !        - OC: OC-to-POM scaling factor
  !        - SO2: fraction of emissions that become primary particles, 
  !               and wamsul/ws (molec wgt ratio of (nh4)2so4 to s)
  !
  !     We also save the emitted gas-phase SO2 in xemis(:,:,iso2)
  !     ie emis_so2 * (1 - frac of emis that become primary particles)
  !
  !==================================================================
  !
  !     * Category 1: Biomass- and biofuel-burning emissions
  !
  !-------------------------------------------------------------------
  !
  !      Category 1, surface
  !          if ctem_fire (requires new lltrans sectors): 
  !              only include ABB (anthro burning) here
  !              will distribute all CTEM/CLASSIC fires in next step
  !          else: 
  !              new lltrans sectors ABB + SAV
  !                  ABB = anthro biomass/biofuel burning,
  !                  SAV = sava, peat, agri burning
  !              old lltrans sector BIO
  !                  BIO = ABB + SAV with no way to separate them
  !
  !  combine sectors
  !
  if (phys_options%switch_new_lltrans) then 
    if (phys_options%ctem_fire) then 
      tmpemibc(il1:il2)  = pa%babbrow(il1:il2)
      tmpemioc(il1:il2)  = pa%oabbrow(il1:il2)
      tmpemiso2(il1:il2) = pa%sabbrow(il1:il2) 
    else 
      tmpemibc(il1:il2)  = pa%babbrow(il1:il2) + pa%bsavrow(il1:il2) 
      tmpemioc(il1:il2)  = pa%oabbrow(il1:il2) + pa%osavrow(il1:il2) 
      tmpemiso2(il1:il2) = pa%sabbrow(il1:il2) + pa%ssavrow(il1:il2) 
    end if
  else
    tmpemibc(il1:il2)  = pa%bbiorow(il1:il2)
    tmpemioc(il1:il2)  = pa%obiorow(il1:il2)
    tmpemiso2(il1:il2) = pa%sbiorow(il1:il2)
  end if
  !
  !  inject emissions into surface level
  !
  do il = il1,il2
    fact = ztmst * grav/(dshj(il,ilev) * pressg(il)) ! unit conversion  
    dbcem1(il,ilev) = dbcem1(il,ilev) + tmpemibc(il)  * fact/ztmst
    docem1(il,ilev) = docem1(il,ilev) + tmpemioc(il)  * fact/ztmst * oc2pom
    dsuem1(il,ilev) = dsuem1(il,ilev) + tmpemiso2(il) * fact/ztmst * psuef1 * wamsul/ws
    xemis(il,ilev,iso2) = xemis(il,ilev,iso2) + tmpemiso2(il) * fact * (1. - psuef1)
  end do
  !    
  !-------------------------------------------------------------------
  !
  !      Category 1, 3D
  !          if ctem_fire (requires new lltrans sectors): 
  !              inject all simulated fire emissions in this step
  !              if cffeps_plume: calculate injection height
  !              else: use climatological plume height from FBBC
  !          else: 
  !              lltrans sector FIR (same for old and new lltrans)
  !              FIR = boreal forest, temperate forest, deforestation burning
  !
  !  combine sectors
  !
  if (phys_options%ctem_fire) then 
    if (phys_options%agcm_classic) then 
      ! CLASSIC comes in kgC/m2/sec
      tmpemibc(il1:il2)  = pa%embcrow(il1:il2)
      tmpemioc(il1:il2)  = pa%emocrow(il1:il2)
      tmpemiso2(il1:il2) = pa%emso2row(il1:il2)
    else 
      ! CTEM comes in g/m2/day 
      tmpemibc(il1:il2)  = pa%embcrow(il1:il2)  / 1000. / 86400.
      tmpemioc(il1:il2)  = pa%emocrow(il1:il2)  / 1000. / 86400.
      tmpemiso2(il1:il2) = pa%emso2row(il1:il2) / 1000. / 86400.
    end if 
  else 
    ! prescribed 3D fires from lltrans
    tmpemibc(il1:il2)  = pa%bfirrow(il1:il2)
    tmpemioc(il1:il2)  = pa%ofirrow(il1:il2)
    tmpemiso2(il1:il2) = pa%sfirrow(il1:il2)
  end if
  !
  !  distribute in 3D according to FBBC or CFFEPS plume calculation
  !
  
  ! injection height from CFFEPS plume rise algorithm
  ! cannot currently do this because it expects x2demisf
  ! which has different dimensions than dXXem1
  if (phys_options%cffeps_plume) then
    write(6, * )'XTTEMIP: CFFEPS plume rise algorithm not implemented yet'
    call xit("XTTEMIP",-1)
  
  ! injection height from FBBC (climatological plume height)
  else 
    do k = 1,levwf
      ruh = zwf(k)
      if (k == 1) then
        rlh = 0.
      else
        rlh = zwf(k - 1)
      end if
      dul = ruh - rlh
      ! calculate possible injection range in each column
      llow(il1:il2) = 0
      lhgh(il1:il2) = 0
      do l = ilev,1, - 1
        do il = il1,il2
          if (zf(il,l) <= rlh)   llow(il) = l
          if (zf(il,l) <= ruh)   lhgh(il) = l
          if (rlh <= 0.)         llow(il) = ilev
        end do
      end do
      ! iterate through grid
      do l = 1,ilev
        do il = il1,il2
          ! calculate weights to distribute emissions in 3D
          if (l == llow(il) .and. l == lhgh(il) ) then
            wgt = 1.
          else if (l == lhgh(il) ) then
            wgt = ( ruh - zf(il,l) )/dul
          else if (l > lhgh(il) .and. l < llow(il) .and. l > 1) then
            wgt = (zf(il,l - 1) - zf(il,l))/dul
          else if (l == llow(il) .and. l > 1) then
            wgt = ( zf(il,l - 1) - rlh)/dul
          else
            wgt = 0.
          end if
          ! scale factor for unit conversions
          fact = ztmst * grav/(dshj(il,l) * pressg(il))
          ! inject the emissions 
          dbcem1(il,l) = dbcem1(il,l) + tmpemibc(il)  * wgt * pa%fbbcrow(il,k) * fact/ztmst
          docem1(il,l) = docem1(il,l) + tmpemioc(il)  * wgt * pa%fbbcrow(il,k) * fact/ztmst * oc2pom
          dsuem1(il,l) = dsuem1(il,l) + tmpemiso2(il) * wgt * pa%fbbcrow(il,k) * fact/ztmst * psuef1 * wamsul/ws
          xemis(il,l,iso2) = xemis(il,l,iso2) + tmpemiso2(il) * wgt * pa%fbbcrow(il,k) * fact * (1. - psuef1)
        end do
      end do
    end do
  end if

  !==================================================================
  !
  !     * Category 2: fossil fuel related emissions
  !
  !-------------------------------------------------------------------
  !
  !      Category 2, surface 
  !          new lltrans sector SFF
  !              SFF = surface fossil fuels
  !          old lltrans: SFC-BIO-SHI
  !              subset of surface emissions that is not 
  !              anthro or nat biomass burning or shipping
  !
  !  combine sectors
  !
  if (phys_options%switch_new_lltrans) then 
    tmpemibc(il1:il2)  = pa%bsffrow(il1:il2)
    tmpemioc(il1:il2)  = pa%osffrow(il1:il2)
    tmpemiso2(il1:il2) = pa%ssffrow(il1:il2)
  else
    tmpemibc(il1:il2)  = max(pa%bsfcrow(il1:il2)-pa%bbiorow(il1:il2)-pa%bshirow(il1:il2),0.)
    tmpemioc(il1:il2)  = max(pa%osfcrow(il1:il2)-pa%obiorow(il1:il2)-pa%oshirow(il1:il2),0.)
    tmpemiso2(il1:il2) = max(pa%ssfcrow(il1:il2)-pa%sbiorow(il1:il2)-pa%sshirow(il1:il2),0.)
  end if
  !
  !  inject emissions into surface level
  !
  do il = il1,il2
    fact = ztmst * grav/(dshj(il,ilev) * pressg(il)) ! unit conversion  
    dbcem2(il,ilev) = dbcem2(il,ilev) + tmpemibc(il)  * fact/ztmst
    docem2(il,ilev) = docem2(il,ilev) + tmpemioc(il)  * fact/ztmst * oc2pom
    dsuem2(il,ilev) = dsuem2(il,ilev) + tmpemiso2(il) * fact/ztmst * psuef1 * wamsul/ws
    xemis(il,ilev,iso2) = xemis(il,ilev,iso2) + tmpemiso2(il) * fact * (1. - psuef1)
  end do
  !  
  !-------------------------------------------------------------------
  !
  !      Category 2, 3D
  !          lltrans sector STK  (same for old and new lltrans)
  !          STK = elevated fossil fuel ("stack") emissions
  !
  !  combine sectors
  !
  tmpemibc(il1:il2)  = pa%bstkrow(il1:il2)
  tmpemioc(il1:il2)  = pa%ostkrow(il1:il2)
  tmpemiso2(il1:il2) = pa%sstkrow(il1:il2)
  !
  !  distribute between 100-300m
  !
  zmin = 100.
  zmax = 300.
  dz = zmax - zmin
  llow(il1:il2) = 0
  lhgh(il1:il2) = 0
  ! determine poss range of injection heights in each col
  do l = ilev,1, - 1
    do il = il1,il2
      if (zf(il,l) <= zmin) llow(il) = l
      if (zf(il,l) <= zmax) lhgh(il) = l
    end do
  end do
  ! iterate through grid
  do l = 1,ilev
    do il = il1,il2
      ! calculate weights to distribute emissions in 3D
      if (l == llow(il) .and. l == lhgh(il) ) then
        wgt = 1.
      else if (l == lhgh(il) ) then
        wgt = (zmax - zf(il,l))/dz
      else if (l > lhgh(il) .and. l < llow(il) .and. l > 1) then
        wgt = (zf(il,l - 1) - zf(il,l))/dz
      else if (l == llow(il) .and. l > 1) then
        wgt = (zf(il,l - 1) - zmin)/dz
      else
        wgt = 0.
      end if
      ! scale factor for unit conversions
      fact = ztmst * grav/(dshj(il,l) * pressg(il))
      ! inject the emissions 
      dbcem2(il,l) = dbcem2(il,l) + tmpemibc(il)  * wgt * fact/ztmst
      docem2(il,l) = docem2(il,l) + tmpemioc(il)  * wgt * fact/ztmst * oc2pom
      dsuem2(il,l) = dsuem2(il,l) + tmpemiso2(il) * wgt * fact/ztmst * psuef1 * wamsul/ws
      xemis(il,l,iso2) = xemis(il,l,iso2) + tmpemiso2(il) * wgt * fact * (1. - psuef1)
    end do
  end do
   

  !==================================================================
  !
  !     * Category 3: aviation emissions 
  !           lltrans sector AIR  (same for old and new lltrans)
  !           3D only (no surface emissions)
  !
  !  combine sectors
  !
  tmpemibc(il1:il2)  = pa%bairrow(il1:il2)
  tmpemioc(il1:il2)  = pa%oairrow(il1:il2)
  tmpemiso2(il1:il2) = pa%sairrow(il1:il2)
  !
  !  distribute in 3D according to FAIR
  !
  do k = 1,levair
    ruh = zair(k)
    if (k == 1) then
      rlh = 0.
    else
      rlh = zair(k - 1)
    end if
    dul = ruh - rlh
    !
    llow(il1:il2) = 0
    lhgh(il1:il2) = 0
    ! determine range of possible injection heights in each col
    do l = ilev + 1,1, - 1
      do il = il1,il2
        if (zfs(il,l) <= rlh)   llow(il) = l
        if (zfs(il,l) <= ruh)   lhgh(il) = l
        if (rlh <= 0.)          llow(il) = ilev
      end do
    end do
    ! iterate through grid
    do l = 1,ilev
      do il = il1,il2
        ! calculate weights to distribute emissions in 3D
        if (l == llow(il) .and. l == lhgh(il) ) then
          wgt = 1.
        else if (l == lhgh(il) ) then
          wgt = ( ruh - zfs(il,l) )/dul
        else if (l > lhgh(il) .and. l < llow(il) .and. l > 1) then
          wgt = (zfs(il,l - 1) - zfs(il,l))/dul
        else if (l == llow(il) .and. l > 1) then
          wgt = ( zfs(il,l - 1) - rlh)/dul
        else
          wgt = 0.
        end if
        ! scale factor for unit conversions
        fact = ztmst * grav/(dshj(il,l) * pressg(il))
        ! inject the emissions
        dbcem3(il,l) = dbcem3(il,l) + tmpemibc(il)  * wgt * pa%fairrow(il,k) * fact/ztmst
        docem3(il,l) = docem3(il,l) + tmpemioc(il)  * wgt * pa%fairrow(il,k) * fact/ztmst * oc2pom
        dsuem3(il,l) = dsuem3(il,l) + tmpemiso2(il) * wgt * pa%fairrow(il,k) * fact/ztmst * psuef1 * wamsul/ws
        xemis(il,l,iso2) = xemis(il,l,iso2) + tmpemiso2(il) * wgt * pa%fairrow(il,k) * fact * (1. - psuef1)
      end do
    end do
  end do


  !==================================================================
  !
  !     * Category 4: shipping emissions
  !           lltrans sector SHI  (same for old and new lltrans)
  !           surface only (no 3D emissions)
  !
  !  combine sectors
  !
  tmpemibc(il1:il2)  = pa%bshirow(il1:il2)
  tmpemioc(il1:il2)  = pa%oshirow(il1:il2)
  tmpemiso2(il1:il2) = pa%sshirow(il1:il2)
  !
  !  inject emissions into surface level
  !
  do il = il1,il2
    fact = ztmst * grav/(dshj(il,ilev) * pressg(il)) ! unit conversion  
    dbcem4(il,ilev) = dbcem4(il,ilev) + tmpemibc(il)  * fact/ztmst
    docem4(il,ilev) = docem4(il,ilev) + tmpemioc(il)  * fact/ztmst * oc2pom
    dsuem4(il,ilev) = dsuem4(il,ilev) + tmpemiso2(il) * fact/ztmst * psuef1 * wamsul/ws
    xemis(il,ilev,iso2) = xemis(il,ilev,iso2) + tmpemiso2(il) * fact * (1. - psuef1)
  end do

  !
  return
end subroutine xttemip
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
!!
!! No recorded changes were made before git 2018 and git version control, as such there is no pre-git history.
