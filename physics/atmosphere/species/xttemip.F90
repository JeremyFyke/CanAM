
!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine xttemip(pa,xemis,
                   dbcem1,dbcem2,dbcem3,dbcem4, &
                   docem1,docem2,docem3,docem4, &
                   dsuem1,dsuem2,dsuem3,dsuem4, &
                   zair,levair,levwf,           &
                   pressg,dshj,zf,zfs,ztmst,    &
                   il1,il2,ilg,ilev,ntrac)
  !
  use phys_consts,      only : grav
  use tracers_info_mod, only: iso2
  use agcm_types_mod,   only: phys_arrays_type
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
  real, intent(in), dimension(ilg,ilev)  :: zf !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev + 1) :: zfs   !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,levwf) :: fbbcrow  !< climatological plume heights for wildfire emissions \f$[unitless]\f$
  real, intent(in), dimension(ilg,levair) :: fairrow !< vertical distribution of avi emisisons \f$[unitless]\f$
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
  real, intent(in) :: psuef1 !< Fraction of SO2 that goes into primary particles \f$[unitless]\f$
  real, intent(in) :: psuef2 !< Fraction of SO2 that goes into primary particles \f$[unitless]\f$
  real, intent(in) :: psuef3 !< Fraction of SO2 that goes into primary particles \f$[unitless]\f$
  real, intent(in) :: psuef4 !< Fraction of SO2 that goes into primary particles \f$[unitless]\f$
  real, intent(out), dimension(ilg,ilev,ntrac) :: xemis !< Variable description\f$[units]\f$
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
  integer, dimension(ilg) :: llow
  integer, dimension(ilg) :: lhgh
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
  !               surface: anthro burning, grassfires, etc
  !               3D: forest fires; distrib via plume height
  !       dXXem2: fossil fuel related emissions
  !               surface: anthro surface-level emissions
  !               3D: anthro stack emissions (100-300m)
  !       dXXem3: aviation emissions
  !               3D: distributed via FAIR 
  !       dXXem4: shipping emissions
  !               surface: all intl shipping emissions
  !
  !      where XX = bc, oc, su 
  !
  !      First do all surface emissions, then all 3D emissions.
  !      Start by grouping input emissions into the 4 categories.
  !      Then inject into the appropriate levels, additionally scaling by: 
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
  !     * First do all surface emissions
  !       First add up the surface sectors into the 4 categories,
  !       then insert into first model layer above ground.
  

  ! tmpemi1: sfc biomass burning
  tmpemi1(il1:il2,:) = 0.
  tmpemi1(il1:il2,:) = tmpemi1(il1:il2,:)  & 
                     + pa%eagr(il1:il2,:)  & ! anthro S0 (agriculture)
                     + pa%eres(il1:il2,:)  & ! anthro S4 (residential, commercial, other)
                     + pa%ewst(il1:il2,:)  & ! anthro S6 (waste)
                     + pa%esava(il1:il2,:) & ! bb savannah + grassland fires
                     + pa%epeat(il1:il2,:) & ! bb peat fires
                     + pa%eagri(il1:il2,:)   ! bb agri waste burning

  ! tmpemi2: sfc fossil fuel
  tmpemi2(il1:il2,:) = 0.
  tmpemi2(il1:il2,:) = tmpemi2(il1:il2,:)  & 
                     + pa%eind(il1:il2,:) * 0.5 & ! anthro	S2 (industrial)
                     + pa%etra(il1:il2,:)  & ! anthro S3 (transportation)
                     + pa%eslv(il1:il2,:)    ! anthro S5 (solvents)

  ! tmpemi3: no surface emissions (aviation)

  ! tmpemi4: international shipping
  tmpemi4(il1:il2,:) = 0.
  tmpemi4(il1:il2,:) = tmpemi4(il1:il2,:) & 
                     + pa%eshp(il1:il2,:)   ! anthro S7 (shipping)


  ! inject the emissions
  do il = il1,il2
    fact = ztmst * grav/(dshj(il,ilev) * pressg(il)) ! unit conversion  
    !
    !       * sfc biomass/biofuel burning emissions (ant+nat).
    !
    dbcem1(il,ilev) = dbcem1(il,ilev) + tmpemi1(il,1) * fact/ztmst
    docem1(il,ilev) = docem1(il,ilev) + tmpemi1(il,2) * fact/ztmst * oc2pom
    dsuem1(il,ilev) = dsuem1(il,ilev) + tmpemi1(il,3) * fact/ztmst * psuef1 * wamsul/ws
    xemis(il,ilev,iso2) = xemis(il,ilev,iso2) + tmpemi1(il,3) * fact * (1. - psuef1)
    !
    !       * sfc fossil-fuel emissions.
    !
    dbcem2(il,ilev) = dbcem2(il,ilev) + tmpemi2(il,1) * fact/ztmst
    docem2(il,ilev) = docem2(il,ilev) + tmpemi2(il,2) * fact/ztmst * oc2pom
    dsuem2(il,ilev) = dsuem2(il,ilev) + tmpemi2(il,3) * fact/ztmst * psuef2 * wamsul/ws
    xemis(il,ilev,iso2) = xemis(il,ilev,iso2) + tmpemi2(il,3) * fact * (1. - psuef2)
    !
    !       * sfc shipping emissions.
    !
    dbcem4(il,ilev) = dbcem4(il,ilev) + tmpemi4(il,1) * fact/ztmst
    docem4(il,ilev) = docem4(il,ilev) + tmpemi4(il,2) * fact/ztmst * oc2pom
    dsuem4(il,ilev) = dsuem4(il,ilev) + tmpemi4(il,3) * fact/ztmst * psuef4 * wamsul/ws
    xemis(il,ilev,iso2) = xemis(il,ilev,iso2) + tmpemi4(il,3) * fact * (1. - psuef4)
  end do
  
  !==================================================================
  !
  !     * Then work through the 3D emissions
  !        Each sector gets distributed differently
  !

  ! tmpemi1: 3D biomass burning
  tmpemi1(il1:il2,:) = 0.
  tmpemi1(il1:il2,:) = tmpemi1(il1:il2,:)  & 
                     + pa%eborf(il1:il2,:) & ! bb boreal forests
                     + pa%etemf(il1:il2,:) & ! bb temperate forests
                     + pa%edefo(il1:il2,:)   ! bb deforestation

  ! tmpemi2: 3D fossil fuel
  tmpemi2(il1:il2,:) = 0.
  tmpemi2(il1:il2,:) = tmpemi2(il1:il2,:) & 
                     + pa%eene(il1:il2,:) &     ! anthro S1 (energy)
                     + pa%eind(il1:il2,:) * 0.5 ! anthro S2 (industrial)

  ! tmpemi3: 3D aviation emissions 
  tmpemi3(il1:il2,:) = 0.
  tmpemi3(il1:il2,:) = tmpemi3(il1:il2,:) & 
                     + pa%eavi(il1:il2,:)   ! aviation (vertically integrated)

  ! tmpemi4: no 3D emissions (international shipping)


  !-------------------------------------------------------------------
  !  inject 3D biomass burning emissions based on FBBC
  !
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
        dbcem1(il,l) = dbcem1(il,l) + tmpemi1(il,1) * wgt * pa%fbbcrow(il,k) * fact/ztmst
        docem1(il,l) = docem1(il,l) + tmpemi1(il,2) * wgt * pa%fbbcrow(il,k) * fact/ztmst * oc2pom
        dsuem1(il,l) = dsuem1(il,l) + tmpemi1(il,3) * wgt * pa%fbbcrow(il,k) * fact/ztmst * psuef1 * wamsul/ws
        xemis(il,l,iso2) = xemis(il,l,iso2) + tmpemi1(il,3) * wgt * pa%fbbcrow(il,k) * fact * (1. - psuef1)
      end do
    end do
  end do


  !-------------------------------------------------------------------
  !  inject 3D stack emissions between 100-300m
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
      dbcem2(il,l) = dbcem2(il,l) + tmpemi2(il,1) * wgt * fact/ztmst
      docem2(il,l) = docem2(il,l) + tmpemi2(il,2) * wgt * fact/ztmst * oc2pom
      dsuem2(il,l) = dsuem2(il,l) + tmpemi2(il,3) * wgt * fact/ztmst * psuef1 * wamsul/ws
      xemis(il,l,iso2) = xemis(il,l,iso2) + tmpemi2(il,3) * wgt * fact * (1. - psuef1)
    end do
  end do
   
  !-------------------------------------------------------------------
  !  inject 3D aviation emissions based on FAIR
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
        dbcem3(il,l) = dbcem3(il,l) + tmpemi3(il,1) * wgt * pa%fairrow(il,k) * fact/ztmst
        docem3(il,l) = docem3(il,l) + tmpemi3(il,2) * wgt * pa%fairrow(il,k) * fact/ztmst * oc2pom
        dsuem3(il,l) = dsuem3(il,l) + tmpemi3(il,3) * wgt * pa%fairrow(il,k) * fact/ztmst * psuef1 * wamsul/ws
        xemis(il,l,iso2) = xemis(il,l,iso2) + tmpemi3(il,3) * wgt * pa%fairrow(il,k) * fact * (1. - psuef1)
      end do
    end do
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
