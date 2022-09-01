!> \file surface.F90
!> \brief CanAM interface to the surface scheme.
!!
!! @author Routine author name(s)
!
 module surface_mod

 implicit none

 public :: surface

 contains
 subroutine surface(pa, throw, qrow, urow, vrow, xrow, sgj, shj, shxkj, &
                    pressg, hfsrol, qfsrol, hfsrot, cdmrot, qgrot, qfsrot, &
                    qgrow, cdm, cdml, cdmnl, fc, fg, fcs, fgs, bsfrac, smfrac, &
                    fwatrow, fcanrow, prerow, rain, snow, gtrowl, snorowl, fnrol, &
                    gustrol, zsnm, zspd, zspdso, zspdsbs, gtrowbs, ustarbs, &
                    radj,   dlonrow, arearow, jlat, il1, il2, ilg, iosic, &
                    kount,  gmt, savebeg, saverad, save3hr, sicn_crt, lstag)
!
  use agcm_types_mod,   only: phys_arrays_type
  use agcm_types_mod,   only: phys_options
  use psizes_19,        only: ilev, ntrac, im, ican, ignd, ntld
  use times_mod,        only: delt, iday, kstart
  use phys_consts,      only: grav, rgas, sbc
  use tracers_info_mod, only: ico2
  use chem_params_mod,  only: nvdep
  use phys_parm_defs,   only: switch_gas_chem
  use sfcproc2_mod,     only: sfcproc2
  implicit none

  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: iosic
  integer, intent(in) :: jlat
  integer, intent(in) :: kount  !< Current model timestep \f$[unitless]\f$
  logical, intent(in) :: lstag
  real,    intent(in) :: gmt  !< Real value of number of elapsed seconds in current day \f$[seconds]\f$
  real,    intent(in) :: saverad !<
  real,    intent(in) :: savebeg !<
  real,    intent(in) :: save3hr !<
  real,    intent(out) :: sicn_crt !<

  type(phys_arrays_type), intent(inout)    :: pa

  real, intent(in),    dimension(ilg,ilev,ntrac) :: xrow !< Tracer mixing ratio\f$[units]\f$
  real, intent(in),    dimension(ilg,ilev) :: qrow  !< Physics internal field for specific humidity \f$[kg kg^{-1}]\f$
  real, intent(in),    dimension(ilg,ilev) :: urow !< u-wind (real).
  real, intent(in),    dimension(ilg,ilev) :: vrow !< v-wind (real).
  real, intent(in),    dimension(ilg,ilev) :: throw !< Physics internal field for temperature \f$[K]\f$
  real, intent(in),    dimension(ilg)      :: pressg !< Surface pressure \f$[Pa]\f$
  real, intent(in),    dimension(ilg,ilev) :: sgj   !< Eta-level for mid-point of the momentum layer \f$[unitless]\f$
  real, intent(in),    dimension(ilg,ilev) :: shj    !< Eta-level for mid-point of thermodynamic layer \f$[unitless]\f$
  real, intent(in),    dimension(ilg,ilev) :: shxkj !< sigma**(rgas/cpres) at layers centres \f$[unitless]\f$
  real, intent(in),    dimension(ilg)      :: radj   !< Latitude \f$[radians]\f$
  real, intent(in),    dimension(ilg)      :: arearow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)      :: dlonrow !< Variable description\f$[units]\f$
  !
  real, intent(in),    dimension(ilg)      :: gustrol !<
  real, intent(in),    dimension(ilg)      :: prerow !<
  real, intent(in),    dimension(ilg)      :: rain !<
  real, intent(in),    dimension(ilg)      :: snow !<

  real, intent(out),   dimension(ilg,im)   :: qgrot  !< Variable description\f$[units]\f$
  real, intent(out),   dimension(ilg,im)   :: cdmrot !< Variable description\f$[units]\f$
  real, intent(out),   dimension(ilg,im)   :: qfsrot !< Variable description\f$[units]\f$
  real, intent(out),   dimension(ilg,im)   :: hfsrot !< Variable description\f$[units]\f$
  real, intent(out),   dimension(ilg)      :: qgrow  !< Variable description\f$[units]\f$
  real, intent(out),   dimension(ilg)      :: cdm    !< Variable description\f$[units]\f$
  real, intent(out),   dimension(ilg)      :: cdml   !< Variable description\f$[units]\f$
  real, intent(out),   dimension(ilg)      :: cdmnl  !< Variable description\f$[units]\f$
  real, intent(out),   dimension(ilg)      :: qfsrol !< Variable description\f$[units]\f$
  real, intent(out),   dimension(ilg)      :: hfsrol !< Variable description\f$[units]\f$

  real, intent(out),   dimension(ilg,ican+1) :: fcanrow !<
  real, intent(out),   dimension(ilg)        :: fc !<
  real, intent(out),   dimension(ilg)        :: fg !<
  real, intent(out),   dimension(ilg)        :: fcs !<
  real, intent(out),   dimension(ilg)        :: fgs !<
  real, intent(out),   dimension(ilg)        :: fwatrow !<
  real, intent(out),   dimension(ilg)        :: bsfrac !<
  real, intent(out),   dimension(ilg)        :: smfrac !<
  real, intent(out),   dimension(ilg)        :: gtrowl !<
  real, intent(out),   dimension(ilg)        :: snorowl !<
  real, intent(out),   dimension(ilg)        :: gtrowbs !<
  real, intent(out),   dimension(ilg)        :: ustarbs !<
  real, intent(out),   dimension(ilg)        :: fnrol !<
  real, intent(out),   dimension(ilg)        :: zspdso !<
  real, intent(out),   dimension(ilg)        :: zspdsbs !<
  real, intent(out),   dimension(ilg)        :: zsnm !<
  real, intent(out),   dimension(ilg)        :: zspd   !< Variable description\f$[units]\f$

  integer :: ictemmod
  integer :: ksalb
  integer :: il
  integer :: jj
  integer :: nt
  integer :: mm
  real, parameter :: co2_mwg = 44.011
  !     * molecular weight of dry air for conversion between vmr and mmr.
  real, parameter :: air_mwg = 28.970
  real    :: swmod
  real,   dimension(ilg) :: cdh !<
  real,   dimension(ilg) :: depbrox !<
  real,   dimension(ilg) :: efrow !<
  real,   dimension(ilg) :: hflrol !<
  real,   dimension(ilg) :: sfctrow !<
  real,   dimension(ilg) :: sfcqrow !<
  real,   dimension(ilg) :: sfchrow !<
  real,   dimension(ilg) :: sfcurow !<
  real,   dimension(ilg) :: sfcvrow !<
  real,   dimension(ilg) :: smlt !<
  real,   dimension(ilg) :: znrol !<
  real,   dimension(ilg) :: pmsl !<
  !     * internal work arrays to determine reference level information
  !     * to be passed to class.
  !
  real, dimension(ilg) :: zref !<
  real, dimension(ilg) :: zrfmrow !<
  real, dimension(ilg) :: zrfhrow !<
  real, dimension(ilg) :: tsrow !<
  real, dimension(ilg) :: qsrow !<
  real, dimension(ilg) :: tref !<
  real, dimension(ilg) :: qref !<
  real, dimension(ilg) :: uref !<
  real, dimension(ilg) :: vref !<
  real, dimension(ilg) :: shjlev !<
  real, dimension(ilg,ilev) :: tref2d !<
  real, dimension(ilg,ilev) :: qref2d !<
  !
  !     * the following used to be "ROW" arrays, but now are physics work
  !     * arrays representing area accumulation over all the tiles of
  !     * the corresponding "ROT" array replacements for the new
  !     * version of class. they are used else where in the physics.
  !
  real,   dimension(ilg,ican+1) :: lnz0row !<
  real,   dimension(ilg,ignd)   :: sandrow !<
  real,   dimension(ilg,ignd)   :: clayrow !<
  real,   dimension(ilg,ignd)   :: orgmrow !<
  !
  !     * Lowest-level CO2 concentration values for ctem, in ppmv.
  !
  real, dimension(ilg) :: co2row !<
  !
  ! Local gas-phase chemistry variables
  real, dimension(ilg)        :: vdsfrox
  real, dimension(ilg, nvdep) :: vddprox
  !
  !     * shared with init_surface_albedo, ksalb flags the type of
  !     * surface albedo calculation to be employed
  !
  common /salbcom/ ksalb
  !
  !==================================================================
  !
  !     * take co2 concentration from the lowest atmosphere layer for
  !     * passing it to class for use in phtsyn.
  !
  if (phys_options%decoupled_bgc_co2) then
  !      for c4mip radiatively coupled simulation make land see pi co2
  !      i.e. biogeochemistry is decoupled
     co2row(:) = 284.317
  else
     do il = il1, il2
        co2row(il) = (air_mwg / co2_mwg) * xrow(il,ilev,ico2) * 1.0e+06
        if (co2row(il) <= 0.0) then
           write(6,*)'IN SURFACE.F90: IL,CO2ROW=', il, co2row(il)
           call xit('SURFACE', -1)
        end if
     end do
  end if

  !     * calculate fraction of water as residual.
  !
  do il = il1, il2
    fwatrow(il) = 1.0 - pa%flndrow(il) - pa%flkrrow(il) - pa%flkurow(il)
    fwatrow(il) = min(1.,max(0.,fwatrow(il)))
    !
    !       * account for round-off
    !
    if (fwatrow(il)<    1.0e-6) fwatrow(il) = 0.0
    if (fwatrow(il)>1.0-1.0e-6) fwatrow(il) = 1.0
  end do
  !
  !=======================================================================
  !     * average over mosaic to get work arrays needed for physics.
  !
  sandrow = 0.
  clayrow = 0.
  orgmrow = 0.
  !
  do jj = 1,ignd
    do il = il1, il2
      do nt = 1, ntld
        sandrow(il,jj)=sandrow(il,jj)+pa%sandrot(il,nt,jj)*pa%farerot(il,nt)
        clayrow(il,jj)=clayrow(il,jj)+pa%clayrot(il,nt,jj)*pa%farerot(il,nt)
        orgmrow(il,jj)=orgmrow(il,jj)+pa%orgmrot(il,nt,jj)*pa%farerot(il,nt)
      end do
    end do
  end do
  !
  ictemmod = 1
  !
  !     * define critical threshold of sea-ice concentration above which
  !     * grid point is considered to be sea-ice.
  !
  sicn_crt=tiny(sicn_crt)
  !===================================================================
  !     * calculation of reference values.
  !
  !
  do il = il1,il2
    zrfmrow(il) = rgas * throw(il,ilev) * (1.0 + 0.61 * qrow(il,ilev)) * &
                  (-log(sgj(il,ilev)) / grav)
    zrfhrow(il) = rgas * throw(il,ilev) * (1.0 + 0.61 * qrow(il,ilev)) * &
                  (-log(shj(il,ilev)) / grav)
  end do
  !
  !     * important !: if running staggered, we have adopted the
  !     *             convention that the reference is the
  !     *             lowest momentum model level, and we
  !     *             interpolate t and q to this from the
  !     *             adjacent thermodynamic levels.
  !     *             this must be changed if we adopt
  !     *             another convention about reference level !! !! ! !
  !
  if (lstag) then
    !
    !       * staggered case.
    !       * set zref equal to zrfmrow and {uref,vref} to {urow,vrow}.
    !       * interpolate to get tref and qref.
    !
    do il = il1, il2
      zref(il) = zrfmrow(il)
    end do
    !
    call tqgcal (tref2d, qref2d, throw, qrow, sgj, shj, ilev, ilg, il1, il2)
    !
    do il = il1, il2
       tref(il) = tref2d(il,ilev)
       qref(il) = qref2d(il,ilev)
       uref(il) = urow(il,ilev)
       vref(il) = vrow(il,ilev)
    end do
  else
    !
    !       * unstaggered case, hence no interpolation required.
    !       * set reference values to actual incoming values.
    !
    do il = il1, il2
      zref(il) = zrfmrow(il)
    end do
    !
    do il = il1, il2
       tref(il) = throw(il,ilev)
       qref(il) = qrow(il,ilev)
       uref(il) = urow(il,ilev)
       vref(il) = vrow(il,ilev)
    end do
  end if
  !
  !     * prepare slice of anemometer level temperature, humidity
  !     * and wind magnitude.
  !
  do il = il1, il2
    tsrow(il) = tref(il) / shxkj(il,ilev)
    qsrow(il) = qref(il)
    zspd (il) = sqrt(uref(il)**2 + vref(il)**2 + gustrol(il)**2)
  end do
  !
  ! * Re-use tref
  tref(il1:il2) = throw(il1:il2, ilev)
  !
  !     * add l/w contribution to lim sensitivity field (slim).
  !
  do il = il1, il2
    if (pa%sicnrow(il) > 0.) then
      pa%slimrol(il) = pa%slimrol(il) - 4. * sbc * pa%emisrot(il,iosic)* &
                       (pa%gtrot(il,iosic)**3)*savebeg
      pa%slimrlw(il) = pa%slimrlw(il) - 4. * sbc * pa%emisrot(il,iosic)* &
                       (pa%gtrot(il,iosic)**3)*savebeg
    end if
  end do

  if (phys_options%pla .and. phys_options%pfrc) then
     depbrox(il1:il2) = pa%bcdpfrow(il1:il2)
  else
     depbrox(il1:il2) = pa%depbrow(il1:il2)
  end if
  !
  !====================================================================
  call sfcproc2 (hfsrol,hflrol,qfsrol, pa%tfxrow, pa%qfxrow, &
                 hfsrot, cdmrot, qgrot, qfsrot,              &
                 qgrow,    cdh,    cdm, efrow, pa%gsnorow,   &
                 pa%rof3hrol, pa%pcpn3hrow,                  &
                 fc,     fg,    fcs,    fgs,                 &
                 sfctrow,sfcqrow,sfcurow,sfcvrow,sfchrow,    &
                 pa%csalrol,pa%salbrol,pa%emisrow,pa%csalrot,pa%salbrot,pa%emisrot, &
                 pa%gtrot, pa%snorot,  pa%anrot,pa%rhonrot, pa%fnrot,               &
                 pa%tnrot,  pa%ttrot,  pa%tvrot, pa%wvlrot, pa%wvfrot,  pa%mvrot,   &
                 pa%sicrow,  znrol,pa%sicnrow,  pa%gtrow,          &
                 pa%flndrow, pa%flkrrow, pa%flkurow, fwatrow,      &
                 pa%lrinrow, pa%lrimrow, pa%luinrow, pa%luimrow,   &
                 pa%hlakrow, pa%llakrow, pa%blakrow,               &
                 pa%ldmxrow, pa%lzicrow,                           &
                 pa%delurow, pa%dtmprow, pa%expwrow, pa%gredrow,   &
                 pa%nlklrow, pa%rhomrow, pa%t0lkrow, pa%tkelrow,   &
                 pa%tlakrow,                                       &
                 pa%flglrow, pa%fnlrow,  pa%fsglrow,               &
                 pa%hfclrow, pa%hfllrow, pa%hfslrow, pa%hmflrow,   &
                 pa%pilrow,  pa%qflrow,                            &
                 pa%algdvrot,pa%algdnrot,pa%algwvrot,pa%algwnrot,  &
                 zsnm, pa%dzgrow,pa%porgrow,pa%fcaprow,            &
                 pa%begirol,pa%begkrol,pa%beglrol,pa%begorol,pa%begrol, &
                 pa%bwgirol,pa%bwgkrol,pa%bwglrol,pa%bwgorol,pa%bwgrol, &
                 pa%qfslrol,pa%qfsorol,                            &
                 pa%rofrol, pa%rofrow, pa%roforol,pa%roforow,      &
                 pa%slimrol,pa%slimrsh,pa%slimrlh,                 &
                 pa%qfnrol, pa%qfvfrol,                            &
                 pa%fsgvrow,pa%fsggrow,pa%flgvrow,                 &
                 pa%flggrow,pa%hfsvrow,pa%hfsgrow,&
                 pa%hmfvrow,pa%hmfnrow,pa%hfcnrow,&
                 pa%hfcvrow,pa%pivfrow,pa%pivlrow,&
                 pa%pinrow, pa%pigrow, pa%qfgrow, &
                 pa%qfnrow,pa%qfvlrow, pa%qfvfrow,&
                 pa%fsgnrow,pa%flgnrow,pa%hfsnrow,&
                 pa%rofvrow,pa%rofnrow,pa%rovgrow,&
                 pa%wtrvrow,pa%wtrnrow,pa%wtrgrow,&
                 pa%hflvrow,pa%hflnrow,           &
                 pa%hflgrow,  pa%tgrot,pa%thlqrot,&
                 pa%thicrot, pa%wgfrow, pa%wglrow,&
                 pa%hfcgrow,pa%qfvgrow,pa%hmfgrow,&
                 pa%gflxrow, pa%petrow,  pa%garow,&
                 pa%rofsrow,pa%rofbrow,pa%wtabrow,pa%hblrow,&
                 pa%fcanrot,pa%alvcrot,pa%alicrot,&
                 pa%lnz0rot,pa%lamxrot,pa%lamnrot,&
                 pa%cmasrot,pa%rootrot,pa%sandrot,&
                 pa%clayrot,pa%orgmrot,           &
                 pa%dlzwrot,pa%porgrot, pa%thrrot,&
                 pa%thmrot,  pa%birot,pa%psisrot, &
                 pa%grksrot,pa%thrarot,pa%hcpsrot,&
                 pa%tcsrot,pa%thfcrot,pa%psiwrot, &
                 pa%thlwrot,pa%socirot,pa%zbtwrot,&
                 pa%isndrot,pa%igdrrot,           &
                 tref, uref, vref, zspd,gustrol,co2row,dlonrow, &
                 bsfrac,smfrac,gtrowl,snorowl,fnrol,            &
                 zspdso,zspdsbs,gtrowbs,ustarbs,cdml,cdmnl,     &
                 fcanrow,lnz0row,         &
                 tsrow,qsrow,  zref,zref, &
                 prerow,   rain,   snow,pa%dpthrot, pa%drnrot,  &
                 pa%tbasrot,  pa%fnrow,pa%pcpnrow, pa%pcpnrol, smlt,    &
                 pa%fsfrot, pa%fdlrot, pa%fsdrot, pa%fsvrot, pa%fsirot, &
                 pa%csdrot, pa%csfrot, pa%fsgrot, pa%flgrot,            &
                 pa%fvgrow, pa%fvnrow,pa%skygrow,pa%skynrow,pa%hsearol, &
                 pa%cszrol, pressg, pa%gtarow,  pa%drrow,pa%cldarol,    &
                 pa%tpndrot,pa%zpndrot, pa%tavrot,  &
                 pa%qavrot,pa%wsnorot,pa%tsfsrot,   &
                 pa%tgrow,pa%zpndrow,pa%tbasrow,    &
                 pa%anrow,  pa%tnrow,pa%rhonrow,    &
                 pa%snorow,  pa%tvrow, pa%wvlrow,   &
                 pa%wvfrow,  pa%ttrow,              &
                 pa%mvrow,pa%wsnorow,pa%farerot,    &
                 pa%fsdbrot,pa%fsfbrot,pa%fssbrot,  &
                 pa%csdbrot,pa%csfbrot,pa%wrkarol, pa%wrkbrol, &
                 radj,   arearow, jlat,    il1,    il2,        &
                 delt,   iday,   kstart, kount,  gmt,          &
                 savebeg, saverad, save3hr, ictemmod, sicn_crt, ksalb, &
                 pa%rmatcrot,  pa%rtctmrot,  pa%ailcrot,   pa%paicrot, &
                 pa%slaicrot,  pa%fcancrot,  pa%todfcrot, &
                 pa%ailcgrot,  pa%slairot,                &
                 pa%cfcanrot,  pa%calvcrot,  pa%calicrot, &
                 pa%zolncrot,  pa%cmascrot,               &
                 pa%co2cg1rot, pa%co2cg2rot, pa%co2cs1rot, pa%co2cs2rot, &
                 pa%cfluxcsrot,pa%cfluxcgrot,             &
                 pa%tartl,    pa%fsnowrtl, pa%tcanortl,  pa%tcansrtl,  &
                 pa%tbarrtl,  pa%tbarcrtl, pa%tbarcsrtl, pa%tbargrtl,  &
                 pa%tbargsrtl,pa%thliqcrtl,pa%thliqgrtl, pa%thicecrtl, &
                 pa%ancsrtl,  pa%ancgrtl,  pa%rmlcsrtl,  pa%rmlcgrtl,  &
                 pa%soilcrot, pa%litrcrot, pa%rootcrot,  pa%stemcrot,  &
                 pa%gleafcrot,pa%bleafcrot,pa%fallhrot,  pa%posphrot,  &
                 pa%leafsrot, pa%growtrot, pa%lastrrot,  pa%lastsrot,  &
                 pa%thisylrot,pa%stemhrot, pa%roothrot,  pa%tempcrot,  &
                 pa%ailcbrot, pa%bmasvrot, pa%veghrot,   pa%rootdrot,  &
                 pa%cvegrot,  pa%cdebrot,  pa%chumrot, &
                 pa%prefrot,  pa%newfrot,  pa%fcolrot, &
                 pa%cvegrow,  pa%cdebrow,  pa%chumrow, &
                 pa%clairow,  pa%cfnprow,  pa%cfnerow, &
                 pa%cfrvrow,  pa%cfgprow,  pa%cfnbrow, &
                 pa%cffvrow,  pa%cffdrow,  pa%cflvrow, &
                 pa%cfldrow,  pa%cflhrow,  pa%cbrnrow, &
                 pa%cfrhrow,  pa%cfhtrow,  pa%cflfrow, &
                 pa%cfrdrow,  pa%cfrgrow,  pa%cfrmrow, &
                 pa%cvglrow,  pa%cvgsrow,  pa%cvgrrow, &
                 pa%cfnlrow,  pa%cfnsrow,  pa%cfnrrow, &
                 pa%ch4hrow,  pa%ch4nrow,  pa%wfrarow, &
                 pa%cw1drow,  pa%cw2drow,  pa%fcolrow, pa%curfrow,  &
                 pa%wetfrow,  pa%wetsrow,  pa%lghtrow, &
                 pa%cfgprol,  pa%cfrvrol,  pa%cfrhrol,  pa%cfrdrol, &
                 pa%refrow, pa%refrot, pa%bcsnrow, pa%bcsnrot, depbrox, &
!
!    following are cmip6 ctem related land cover output variables
!
                 pa%brfrrow, pa%c3crrow, pa%c4crrow, pa%crpfrow, &
                 pa%c3grrow, pa%c4grrow, pa%grsfrow, pa%bdtfrow, &
                 pa%betfrow, pa%ndtfrow, pa%netfrow, pa%treerow, &
                 pa%vegfrow, pa%c3pfrow, pa%c4pfrow, pa%clndrow, &
  !
  ! For gas-phase chemistry:
                 vddprox, vdsfrox)
  !
  if (switch_gas_chem) then
     pa%vddprow = vddprox
     pa%vdsfrow = vdsfrox
  end if
  !
  shjlev(il1:il2) = shj(il1:il2,ilev)
  !=======================================================================
  !     * get mslp at this step (in mbs).
  !
  call mslp(pmsl, tref, pressg, pa%phisrow, shjlev, ilg, il1, il2)
  !===========================================================================
  !     * accumulate required diagnostic fields.
  !     * accumulate screen/annemometer level fields and update diurnal
  !     * min/max.
  !     * update diurnal temperature average with latest gt, over non-land.
  !
  do il = il1,il2
    pa%hfsrow  (il)=pa%hfsrow  (il)+hfsrol (il)*saverad
    pa%hflrow  (il)=pa%hflrow  (il)+hflrol (il)*saverad
    pa%znrow   (il)=pa%znrow   (il)+znrol  (il)*saverad
    pa%fnlarow (il)=pa%fnlarow (il)+fnrol  (il)*pa%flndrow(il)*saverad
    pa%smltrow (il)=pa%smltrow (il)+smlt   (il)*saverad
    pa%qfsrow  (il)=pa%qfsrow  (il)+qfsrol (il)*saverad
    pa%rainsrol(il)=pa%rainsrol(il)+rain   (il)*savebeg
    pa%snowsrol(il)=pa%snowsrol(il)+snow   (il)*savebeg
    !
    swmod=(sfcurow(il)**2+sfcvrow(il)**2)**0.5
    if (kount==kstart) then
      pa%srhnrow (il)=sfchrow(il)
      pa%srhxrow (il)=sfchrow(il)
      pa%stmxrow(il)=sfctrow(il)
      pa%stmnrow(il)=sfctrow(il)
      pa%swxrow (il)=swmod
      pa%swxurow(il)=sfcurow(il)
      pa%swxvrow(il)=sfcvrow(il)
    else
      if (sfchrow(il)<pa%srhnrow(il)) then
        pa%srhnrow (il)=sfchrow(il)
      end if
      if (sfchrow(il)>pa%srhxrow(il)) then
        pa%srhxrow (il)=sfchrow(il)
      end if
      pa%stmxrow(il)=max(sfctrow(il),pa%stmxrow(il))
      pa%stmnrow(il)=min(sfctrow(il),pa%stmnrow(il))
      if (swmod>pa%swxrow(il)) then
        pa%swxrow (il)=swmod
        pa%swxurow(il)=sfcurow(il)
        pa%swxvrow(il)=sfcvrow(il)
      end if
    end if
    pa%strow(il)=pa%strow(il)+sfctrow(il)*saverad
    pa%sqrow(il)=pa%sqrow(il)+sfcqrow(il)*saverad
    pa%surow(il)=pa%surow(il)+sfcurow(il)*saverad
    pa%svrow(il)=pa%svrow(il)+sfcvrow(il)*saverad
    pa%srhrow(il)=pa%srhrow(il)+sfchrow(il)*saverad
    pa%swarow (il)=pa%swarow (il)+swmod   *saverad
    pa%swarol (il)=pa%swarol (il)+swmod   *savebeg
    pa%pmslrol(il)=pa%pmslrol(il)+pmsl(il)*savebeg
    !
    pa%hfs3hrow (il)=pa%hfs3hrow (il)+hfsrol (il)*save3hr
    pa%hfl3hrow (il)=pa%hfl3hrow (il)+hflrol (il)*save3hr
    pa%st3hrow(il)  =pa%st3hrow(il)  +sfctrow(il)*save3hr
    pa%su3hrow(il)  =pa%su3hrow(il)  +sfcurow(il)*save3hr
    pa%sv3hrow(il)  =pa%sv3hrow(il)  +sfcvrow(il)*save3hr
    pa%pmsl3hrow(il)=pa%pmsl3hrow(il)+pmsl(il)*save3hr

    pa%wgl3hrow(il)=pa%wglrow(il,1)
    pa%wgf3hrow(il)=pa%wgfrow(il,1)
    pa%sq3hrow(il)=sfcqrow(il)
    pa%strol(il)=sfctrow(il)
    pa%surol(il)=sfcurow(il)
    pa%svrol(il)=sfcvrow(il)

    pa%swrol(il)   = swmod
    pa%srhrol(il)  = sfchrow(il)

    pa%qfsirol(il)  = qfsrol(il)
    pa%hflirol (il) = hflrol(il)
    pa%hfsirol (il) = hfsrol(il)
    pa%pmslirol(il) = pmsl(il)
    pa%gtrol(il)    = pa%gtrow(il)
  end do

  do mm  = 1, im
    do il = il1, il2
      pa%gtrox(il,mm) = pa%gtrox (il,mm)+pa%gtrot(il,mm) * savebeg
    end do
  end do

  if (phys_options%xtradust) then
      do il=il1,il2
        pa%zspdrow(il) = pa%zspdrow(il) + zspd(il)    * saverad
        pa%gustrow(il) = pa%gustrow(il) + gustrol(il) * saverad
        pa%vgfrrow(il) = pa%vgfrrow(il) + &
                                  (1.0 - bsfrac(il)) * pa%flndrow(il) * saverad
        pa%smfrrow(il) = pa%smfrrow(il) + smfrac(il)  * saverad
      end do
  end if

  return
  end subroutine surface

 end module surface_mod
