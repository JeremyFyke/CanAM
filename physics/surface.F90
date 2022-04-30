!> \file surface_mod.F90
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
 module surface_mod

 implicit none

 public :: surface

 contains
 subroutine surface(phys_arrays, throw, qrow, urow, vrow, xrow, sgj, shj, shxkj, &
                    pressg, hfsrol, qfsrol, hfsrot, cdmrot, qgrot, qfsrot, &
                    qgrow, cdm, cdml, cdmnl, fc, fg, fcs, fgs, bsfrac, smfrac, &
                    fwatrow, fcanrow, prerow, rain, snow, gtrowl, snorowl, fnrol, &
                    gustrol, zsnm, zspd, zspdso, zspdsbs, gtrowbs, ustarbs, &
                    radj,   dlonrow, arearow, jlat, il1, il2, ilg, iosic, &
                    kount,  gmt, savebeg, saverad, save3hr, sicn_crt, lstag)
!
  use phys_arrays_mod,  only: phys_arrays_type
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

  class(phys_arrays_type), intent(inout) :: phys_arrays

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
    fwatrow(il) = 1.0 - phys_arrays%flndrow(il) - phys_arrays%flkrrow(il) - phys_arrays%flkurow(il)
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
        sandrow(il,jj)=sandrow(il,jj)+phys_arrays%sandrot(il,nt,jj)*phys_arrays%farerot(il,nt)
        clayrow(il,jj)=clayrow(il,jj)+phys_arrays%clayrot(il,nt,jj)*phys_arrays%farerot(il,nt)
        orgmrow(il,jj)=orgmrow(il,jj)+phys_arrays%orgmrot(il,nt,jj)*phys_arrays%farerot(il,nt)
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
    if (phys_arrays%sicnrow(il) > 0.) then
      phys_arrays%slimrol(il) = phys_arrays%slimrol(il) - 4. * sbc * phys_arrays%emisrot(il,iosic)* &
                       (phys_arrays%gtrot(il,iosic)**3)*savebeg
      phys_arrays%slimrlw(il) = phys_arrays%slimrlw(il) - 4. * sbc * phys_arrays%emisrot(il,iosic)* &
                       (phys_arrays%gtrot(il,iosic)**3)*savebeg
    end if
  end do

  if (phys_options%pla .and. phys_options%pfrc) then
     depbrox(il1:il2) = phys_arrays%bcdpfrow(il1:il2)
  else
     depbrox(il1:il2) = phys_arrays%depbrow(il1:il2)
  end if
  !
  !====================================================================
  call sfcproc2 (hfsrol,hflrol,qfsrol, phys_arrays%tfxrow, phys_arrays%qfxrow, &
                 hfsrot, cdmrot, qgrot, qfsrot,          &
                 qgrow,    cdh,    cdm, efrow, phys_arrays%gsnorow, &
                 phys_arrays%rof3hrol, phys_arrays%pcpn3hrow,       &
                 fc,     fg,    fcs,    fgs,         &
                 sfctrow,sfcqrow,sfcurow,sfcvrow,sfchrow, &
                 phys_arrays%csalrol,phys_arrays%salbrol,phys_arrays%emisrow,phys_arrays%csalrot,phys_arrays%salbrot,phys_arrays%emisrot, &
                 phys_arrays%gtrot, phys_arrays%snorot,  phys_arrays%anrot,phys_arrays%rhonrot, phys_arrays%fnrot,  &
                 phys_arrays%tnrot,  phys_arrays%ttrot,  phys_arrays%tvrot, phys_arrays%wvlrot, phys_arrays%wvfrot,  phys_arrays%mvrot, &
                 phys_arrays%sicrow,  znrol,phys_arrays%sicnrow,  phys_arrays%gtrow,         &
                 phys_arrays%flndrow, phys_arrays%flkrrow, phys_arrays%flkurow, fwatrow,      &
                 phys_arrays%lrinrow, phys_arrays%lrimrow, phys_arrays%luinrow, phys_arrays%luimrow,      &
                 phys_arrays%hlakrow, phys_arrays%llakrow, phys_arrays%blakrow,               &
                 phys_arrays%ldmxrow, phys_arrays%lzicrow,                        &
                 phys_arrays%delurow, phys_arrays%dtmprow, phys_arrays%expwrow, phys_arrays%gredrow,      &
                 phys_arrays%nlklrow, phys_arrays%rhomrow, phys_arrays%t0lkrow, phys_arrays%tkelrow,      &
                 phys_arrays%tlakrow,                                 &
                 phys_arrays%flglrow, phys_arrays%fnlrow,  phys_arrays%fsglrow,               &
                 phys_arrays%hfclrow, phys_arrays%hfllrow, phys_arrays%hfslrow, phys_arrays%hmflrow,      &
                 phys_arrays%pilrow,  phys_arrays%qflrow,                         &
                 phys_arrays%algdvrot,phys_arrays%algdnrot,phys_arrays%algwvrot,phys_arrays%algwnrot, &
                 zsnm, phys_arrays%dzgrow,phys_arrays%porgrow,phys_arrays%fcaprow, &
                 phys_arrays%begirol,phys_arrays%begkrol,phys_arrays%beglrol,phys_arrays%begorol,phys_arrays%begrol, &
                 phys_arrays%bwgirol,phys_arrays%bwgkrol,phys_arrays%bwglrol,phys_arrays%bwgorol,phys_arrays%bwgrol, &
                 phys_arrays%qfslrol,phys_arrays%qfsorol, &
                 phys_arrays%rofrol, phys_arrays%rofrow, phys_arrays%roforol,phys_arrays%roforow, &
                 phys_arrays%slimrol,phys_arrays%slimrsh,phys_arrays%slimrlh, &
                 phys_arrays%qfnrol, phys_arrays%qfvfrol, &
                 phys_arrays%fsgvrow,phys_arrays%fsggrow,phys_arrays%flgvrow,&
                 phys_arrays%flggrow,phys_arrays%hfsvrow,phys_arrays%hfsgrow,&
                 phys_arrays%hmfvrow,phys_arrays%hmfnrow,phys_arrays%hfcnrow,&
                 phys_arrays%hfcvrow,phys_arrays%pivfrow,phys_arrays%pivlrow,&
                 phys_arrays%pinrow, phys_arrays%pigrow, phys_arrays%qfgrow, &
                 phys_arrays%qfnrow,phys_arrays%qfvlrow, phys_arrays%qfvfrow,&
                 phys_arrays%fsgnrow,phys_arrays%flgnrow,phys_arrays%hfsnrow,&
                 phys_arrays%rofvrow,phys_arrays%rofnrow,phys_arrays%rovgrow,&
                 phys_arrays%wtrvrow,phys_arrays%wtrnrow,phys_arrays%wtrgrow,&
                 phys_arrays%hflvrow,phys_arrays%hflnrow, &
                 phys_arrays%hflgrow,  phys_arrays%tgrot,phys_arrays%thlqrot,&
                 phys_arrays%thicrot, phys_arrays%wgfrow, phys_arrays%wglrow,&
                 phys_arrays%hfcgrow,phys_arrays%qfvgrow,phys_arrays%hmfgrow,&
                 phys_arrays%gflxrow, phys_arrays%petrow,  phys_arrays%garow,&
                 phys_arrays%rofsrow,phys_arrays%rofbrow,phys_arrays%wtabrow,&
                 phys_arrays%hblrow,&
                 phys_arrays%fcanrot,phys_arrays%alvcrot,phys_arrays%alicrot,&
                 phys_arrays%lnz0rot,phys_arrays%lamxrot,phys_arrays%lamnrot,&
                 phys_arrays%cmasrot,phys_arrays%rootrot,phys_arrays%sandrot,&
                 phys_arrays%clayrot,phys_arrays%orgmrot, &
                 phys_arrays%dlzwrot,phys_arrays%porgrot, phys_arrays%thrrot,&
                 phys_arrays%thmrot,  phys_arrays%birot,phys_arrays%psisrot, &
                 phys_arrays%grksrot,phys_arrays%thrarot,phys_arrays%hcpsrot,&
                 phys_arrays%tcsrot,phys_arrays%thfcrot,phys_arrays%psiwrot, &
                 phys_arrays%thlwrot,phys_arrays%socirot,phys_arrays%zbtwrot,&
                 phys_arrays%isndrot,phys_arrays%igdrrot, &
                 tref, uref, vref, zspd,gustrol,co2row,dlonrow, &
                 bsfrac,smfrac,gtrowl,snorowl,fnrol, &
                 zspdso,zspdsbs,gtrowbs,ustarbs,cdml,cdmnl, &
                 fcanrow,lnz0row, &
                 tsrow,qsrow,  zref,zref, &
                 prerow,   rain,   snow,phys_arrays%dpthrot, phys_arrays%drnrot, &
                 phys_arrays%tbasrot,  phys_arrays%fnrow,phys_arrays%pcpnrow, phys_arrays%pcpnrol, smlt, &
                 phys_arrays%fsfrot, phys_arrays%fdlrot, phys_arrays%fsdrot, phys_arrays%fsvrot, phys_arrays%fsirot, &
                 phys_arrays%csdrot, phys_arrays%csfrot, phys_arrays%fsgrot, phys_arrays%flgrot, &
                 phys_arrays%fvgrow, phys_arrays%fvnrow,phys_arrays%skygrow,phys_arrays%skynrow,phys_arrays%hsearol, &
                 phys_arrays%cszrol, pressg, phys_arrays%gtarow,  phys_arrays%drrow,phys_arrays%cldarol, &
                 phys_arrays%tpndrot,phys_arrays%zpndrot, phys_arrays%tavrot, &
                 phys_arrays%qavrot,phys_arrays%wsnorot,phys_arrays%tsfsrot, &
                 phys_arrays%tgrow,phys_arrays%zpndrow,phys_arrays%tbasrow, &
                 phys_arrays%anrow,  phys_arrays%tnrow,phys_arrays%rhonrow, &
                 phys_arrays%snorow,  phys_arrays%tvrow, phys_arrays%wvlrow, &
                 phys_arrays%wvfrow,  phys_arrays%ttrow, &
                 phys_arrays%mvrow,phys_arrays%wsnorow,phys_arrays%farerot, &
                 phys_arrays%fsdbrot,phys_arrays%fsfbrot,phys_arrays%fssbrot, &
                 phys_arrays%csdbrot,phys_arrays%csfbrot,phys_arrays%wrkarol, &
                 phys_arrays%wrkbrol, &
                 radj,   arearow, jlat,    il1,    il2, &
                 delt,   iday,   kstart, kount,  gmt, &
                 savebeg, saverad, save3hr, ictemmod, sicn_crt, ksalb, &
                 phys_arrays%rmatcrot,  phys_arrays%rtctmrot,  phys_arrays%ailcrot,   phys_arrays%paicrot, &
                 phys_arrays%slaicrot,  phys_arrays%fcancrot,  phys_arrays%todfcrot, &
                 phys_arrays%ailcgrot,  phys_arrays%slairot, &
                 phys_arrays%cfcanrot,  phys_arrays%calvcrot,  phys_arrays%calicrot, &
                 phys_arrays%zolncrot,  phys_arrays%cmascrot, &
                 phys_arrays%co2cg1rot, phys_arrays%co2cg2rot, phys_arrays%co2cs1rot, phys_arrays%co2cs2rot, &
                 phys_arrays%cfluxcsrot,phys_arrays%cfluxcgrot, &
                 phys_arrays%tartl,    phys_arrays%fsnowrtl, phys_arrays%tcanortl,  phys_arrays%tcansrtl, &
                 phys_arrays%tbarrtl,  phys_arrays%tbarcrtl, phys_arrays%tbarcsrtl, phys_arrays%tbargrtl, &
                 phys_arrays%tbargsrtl,phys_arrays%thliqcrtl,phys_arrays%thliqgrtl, phys_arrays%thicecrtl, &
                 phys_arrays%ancsrtl,  phys_arrays%ancgrtl,  phys_arrays%rmlcsrtl,  phys_arrays%rmlcgrtl, &
                 phys_arrays%soilcrot, phys_arrays%litrcrot, phys_arrays%rootcrot,  phys_arrays%stemcrot, &
                 phys_arrays%gleafcrot,phys_arrays%bleafcrot,phys_arrays%fallhrot,  phys_arrays%posphrot, &
                 phys_arrays%leafsrot, phys_arrays%growtrot, phys_arrays%lastrrot,  phys_arrays%lastsrot, &
                 phys_arrays%thisylrot,phys_arrays%stemhrot, phys_arrays%roothrot,  phys_arrays%tempcrot, &
                 phys_arrays%ailcbrot, phys_arrays%bmasvrot, phys_arrays%veghrot,   phys_arrays%rootdrot, &
                 phys_arrays%cvegrot,  phys_arrays%cdebrot,  phys_arrays%chumrot, &
                 phys_arrays%prefrot,  phys_arrays%newfrot,  phys_arrays%fcolrot, &
                 phys_arrays%cvegrow,  phys_arrays%cdebrow,  phys_arrays%chumrow, &
                 phys_arrays%clairow,  phys_arrays%cfnprow,  phys_arrays%cfnerow, &
                 phys_arrays%cfrvrow,  phys_arrays%cfgprow,  phys_arrays%cfnbrow, &
                 phys_arrays%cffvrow,  phys_arrays%cffdrow,  phys_arrays%cflvrow, &
                 phys_arrays%cfldrow,  phys_arrays%cflhrow,  phys_arrays%cbrnrow, &
                 phys_arrays%cfrhrow,  phys_arrays%cfhtrow,  phys_arrays%cflfrow, &
                 phys_arrays%cfrdrow,  phys_arrays%cfrgrow,  phys_arrays%cfrmrow, &
                 phys_arrays%cvglrow,  phys_arrays%cvgsrow,  phys_arrays%cvgrrow, &
                 phys_arrays%cfnlrow,  phys_arrays%cfnsrow,  phys_arrays%cfnrrow, &
                 phys_arrays%ch4hrow,  phys_arrays%ch4nrow,  phys_arrays%wfrarow, &
                 phys_arrays%cw1drow,  phys_arrays%cw2drow,  phys_arrays%fcolrow,   phys_arrays%curfrow, &
                 phys_arrays%wetfrow,  phys_arrays%wetsrow,  phys_arrays%lghtrow, &
                 phys_arrays%cfgprol,  phys_arrays%cfrvrol,  phys_arrays%cfrhrol,  phys_arrays%cfrdrol, &
                 phys_arrays%refrow, phys_arrays%refrot, phys_arrays%bcsnrow, phys_arrays%bcsnrot, depbrox, &
!
!    following are cmip6 ctem related land cover output variables
!
                 phys_arrays%brfrrow, phys_arrays%c3crrow, phys_arrays%c4crrow, phys_arrays%crpfrow, &
                 phys_arrays%c3grrow, phys_arrays%c4grrow, phys_arrays%grsfrow, phys_arrays%bdtfrow, &
                 phys_arrays%betfrow, phys_arrays%ndtfrow, phys_arrays%netfrow, phys_arrays%treerow, &
                 phys_arrays%vegfrow, phys_arrays%c3pfrow, phys_arrays%c4pfrow, phys_arrays%clndrow, &
  !
  ! For gas-phase chemistry:
                 vddprox, vdsfrox)
  !
  if (switch_gas_chem) then
     phys_arrays%vddprow = vddprox
     phys_arrays%vdsfrow = vdsfrox
  end if
  !
  shjlev(il1:il2) = shj(il1:il2,ilev)
  !=======================================================================
  !     * get mslp at this step (in mbs).
  !
  call mslp(pmsl, tref, pressg, phys_arrays%phisrow, shjlev, ilg, il1, il2)
  !===========================================================================
  !     * accumulate required diagnostic fields.
  !     * accumulate screen/annemometer level fields and update diurnal
  !     * min/max.
  !     * update diurnal temperature average with latest gt, over non-land.
  !
  do il = il1,il2
    phys_arrays%hfsrow  (il)=phys_arrays%hfsrow  (il)+hfsrol (il)*saverad
    phys_arrays%hflrow  (il)=phys_arrays%hflrow  (il)+hflrol (il)*saverad
    phys_arrays%znrow   (il)=phys_arrays%znrow   (il)+znrol  (il)*saverad
    phys_arrays%fnlarow (il)=phys_arrays%fnlarow (il)+fnrol  (il)*phys_arrays%flndrow(il)*saverad
    phys_arrays%smltrow (il)=phys_arrays%smltrow (il)+smlt   (il)*saverad
    phys_arrays%qfsrow  (il)=phys_arrays%qfsrow  (il)+qfsrol (il)*saverad
    phys_arrays%rainsrol(il)=phys_arrays%rainsrol(il)+rain   (il)*savebeg
    phys_arrays%snowsrol(il)=phys_arrays%snowsrol(il)+snow   (il)*savebeg
    !
    swmod=(sfcurow(il)**2+sfcvrow(il)**2)**0.5
    if (kount==kstart) then
      phys_arrays%srhnrow (il)=sfchrow(il)
      phys_arrays%srhxrow (il)=sfchrow(il)
      phys_arrays%stmxrow(il)=sfctrow(il)
      phys_arrays%stmnrow(il)=sfctrow(il)
      phys_arrays%swxrow (il)=swmod
      phys_arrays%swxurow(il)=sfcurow(il)
      phys_arrays%swxvrow(il)=sfcvrow(il)
    else
      if (sfchrow(il)<phys_arrays%srhnrow(il)) then
        phys_arrays%srhnrow (il)=sfchrow(il)
      end if
      if (sfchrow(il)>phys_arrays%srhxrow(il)) then
        phys_arrays%srhxrow (il)=sfchrow(il)
      end if
      phys_arrays%stmxrow(il)=max(sfctrow(il),phys_arrays%stmxrow(il))
      phys_arrays%stmnrow(il)=min(sfctrow(il),phys_arrays%stmnrow(il))
      if (swmod>phys_arrays%swxrow(il)) then
        phys_arrays%swxrow (il)=swmod
        phys_arrays%swxurow(il)=sfcurow(il)
        phys_arrays%swxvrow(il)=sfcvrow(il)
      end if
    end if
    phys_arrays%strow(il)=phys_arrays%strow(il)+sfctrow(il)*saverad
    phys_arrays%sqrow(il)=phys_arrays%sqrow(il)+sfcqrow(il)*saverad
    phys_arrays%surow(il)=phys_arrays%surow(il)+sfcurow(il)*saverad
    phys_arrays%svrow(il)=phys_arrays%svrow(il)+sfcvrow(il)*saverad
    phys_arrays%srhrow(il)=phys_arrays%srhrow(il)+sfchrow(il)*saverad
    phys_arrays%swarow (il)=phys_arrays%swarow (il)+swmod   *saverad
    phys_arrays%swarol (il)=phys_arrays%swarol (il)+swmod   *savebeg
    phys_arrays%pmslrol(il)=phys_arrays%pmslrol(il)+pmsl(il)*savebeg
    !
    phys_arrays%hfs3hrow (il)=phys_arrays%hfs3hrow (il)+hfsrol (il)*save3hr
    phys_arrays%hfl3hrow (il)=phys_arrays%hfl3hrow (il)+hflrol (il)*save3hr
    phys_arrays%st3hrow(il)  =phys_arrays%st3hrow(il)  +sfctrow(il)*save3hr
    phys_arrays%su3hrow(il)  =phys_arrays%su3hrow(il)  +sfcurow(il)*save3hr
    phys_arrays%sv3hrow(il)  =phys_arrays%sv3hrow(il)  +sfcvrow(il)*save3hr
    phys_arrays%pmsl3hrow(il)=phys_arrays%pmsl3hrow(il)+pmsl(il)*save3hr

    phys_arrays%wgl3hrow(il)=phys_arrays%wglrow(il,1)
    phys_arrays%wgf3hrow(il)=phys_arrays%wgfrow(il,1)
    phys_arrays%sq3hrow(il)=sfcqrow(il)
    phys_arrays%strol(il)=sfctrow(il)
    phys_arrays%surol(il)=sfcurow(il)
    phys_arrays%svrol(il)=sfcvrow(il)

    phys_arrays%swrol(il)   = swmod
    phys_arrays%srhrol(il)  = sfchrow(il)

    phys_arrays%qfsirol(il)  = qfsrol(il)
    phys_arrays%hflirol (il) = hflrol(il)
    phys_arrays%hfsirol (il) = hfsrol(il)
    phys_arrays%pmslirol(il) = pmsl(il)
    phys_arrays%gtrol(il)    = phys_arrays%gtrow(il)
  end do

  do mm  = 1, im
    do il = il1, il2
      phys_arrays%gtrox(il,mm) = phys_arrays%gtrox (il,mm)+phys_arrays%gtrot(il,mm) * savebeg
    end do
  end do

  if (phys_options%xtradust) then
      do il=il1,il2
        phys_arrays%zspdrow(il) = phys_arrays%zspdrow(il) + zspd(il)    * saverad
        phys_arrays%gustrow(il) = phys_arrays%gustrow(il) + gustrol(il) * saverad
        phys_arrays%vgfrrow(il) = phys_arrays%vgfrrow(il) + &
                                  (1.0 - bsfrac(il)) * phys_arrays%flndrow(il) * saverad
        phys_arrays%smfrrow(il) = phys_arrays%smfrrow(il) + smfrac(il)  * saverad
      end do
  end if

  return
  end subroutine surface

 end module surface_mod
