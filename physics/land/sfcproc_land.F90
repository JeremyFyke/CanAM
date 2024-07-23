!> \file sfcproc_land.F90
!> \brief Interface for the surface process land component.
!!
!! @author Routine author name(s)
!

  subroutine sfcproc_land(pa, hfsrol, hflrol, qfsrol, cdmrot, cdhrot,                 &
                          z0_momentum_rot, z0_heat_rot, qgrot,                        &
                          qgrow, cdhrow, cdmrow, fcrol, fgrol, fcsrol, fgsrol, znrol, &
                          sfctrow, sfctdrow, sfcqrow, sfcurow, sfcvrow, sfchrow,      &
                          hmfnrol, ulrow, vlrow, vmodl, vmodsbs, ustarbs, gustrol,    &
                          smltrol, gtrowbs, gtrowl, snorowl, co2row, bsfrac, smfrac,  &
                          fcanrow, tarow, qarow, zrfmrow, zrfhrow, presrow,           &
                          radj, arearow, dlonrow, depbrox, vddprox, vdsfrox,          &
                          zdmrow,  zdhrow, vpdrow, tadprow, padrrow, rhoarow,         &
                          rhsirow, rpcprow, trpcrow, spcprow, tspcrow, fnrol, cdml,   &
                          lfsdbrot, lfsfbrot, lfssbrot, asvdrot, asidrot,             &
                          kstart, kount, gmt, delt, iday, il1, il2, jlat,             &
                          islfd, izref, ials, savebeg, saverad, save3hr,              &
                          zsnmin, zsnmax1, zsnmax2, reff0)
  !
  use agcm_types_mod,   only: phys_arrays_type
  use agcm_types_mod,   only: phys_options
  use psizes_19,        only: ilg, im, ican, ignd, ntld, nbs, icanp1
  use chem_params_mod,  only: nvdep
  !
  implicit none
  real,    intent(in) :: delt  !< Timestep for atmospheric model \f$[seconds]\f$
  real,    intent(in) :: gmt  !< Real value of number of elapsed seconds in current day \f$[seconds]\f$
  integer, intent(in) :: iday  !< Julian calendar day of year \f$[day]\f$
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ials
  integer, intent(in) :: islfd
  integer, intent(in) :: izref
  integer, intent(in) :: jlat
  integer, intent(in) :: kount  !< Current model timestep \f$[unitless]\f$
  integer, intent(in) :: kstart  !< Timestep at start of model job \f$[unitless]\f$
  real,    intent(in) :: save3hr  !< Reciprocal of timestep interval to save 3-hour output \f$[unitless]\f$
  real,    intent(in) :: savebeg  !< Reciprocal of timestep interval to save fields for coupling \f$[unitless]\f$
  real,    intent(in) :: saverad  !< Reciprocal of timestep interval to save radiative transfer output \f$[unitless]\f$
  real,    intent(in) :: zsnmax1  !<
  real,    intent(in) :: zsnmax2  !<
  real,    intent(in) :: zsnmin   !<
  real,    intent(in) :: reff0 !< "climatological" snow grain size for land (ssa = 60 m^2/kg) \f$[unitless]\f$

  type(phys_arrays_type), intent(inout) :: pa

  real, intent(out),   dimension(ilg)  :: fcrol !< Variable description\f$[units]\f$
  real, intent(out),   dimension(ilg)  :: fgrol !< Variable description\f$[units]\f$
  real, intent(out),   dimension(ilg)  :: fgsrol !< Variable description\f$[units]\f$
  real, intent(out),   dimension(ilg)  :: fcsrol !< Variable description\f$[units]\f$
  real, intent(out),   dimension(ilg)  :: cdml !< Variable description\f$[units]\f$
  real, intent(out),   dimension(ilg)  :: vmodsbs !< Variable description\f$[units]\f$
  real, intent(out),   dimension(ilg)  :: gtrowbs !< Variable description\f$[units]\f$
  real, intent(out),   dimension(ilg)  :: ustarbs !< Variable description\f$[units]\f$

  real, intent(out),   dimension(ilg)  :: bsfrac !< Variable description\f$[units]\f$
  real, intent(out),   dimension(ilg)  :: smfrac !< Variable description\f$[units]\f$

  real, intent(in),    dimension(ilg)  :: radj   !< Latitude \f$[radians]\f$
  real, intent(in),    dimension(ilg)  :: arearow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: dlonrow !< Variable description\f$[units]\f$
  !
  real, intent(in),    dimension(ilg)  :: depbrox !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: gustrol !<
  real, intent(in),    dimension(ilg)  :: vmodl !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: co2row !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: ulrow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: vlrow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: tarow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: qarow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: zrfmrow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: zrfhrow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: presrow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: vpdrow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: tadprow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: padrrow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: rhoarow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: rpcprow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: trpcrow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: spcprow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: tspcrow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: rhsirow !< Variable description\f$[units]\f$

  real, intent(out), dimension(ilg,im) :: asvdrot !<
  real, intent(out), dimension(ilg,im) :: asidrot !<
  real, intent(out), dimension(ilg)    :: zdmrow !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg)    :: zdhrow !< Variable description\f$[units]\f$

  real, intent(out), dimension(ilg) :: hfsrol !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: hflrol !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: qfsrol !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: cdhrow !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: cdmrow !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: qgrow !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: sfctrow !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: sfctdrow !< 2 m dew point temperature \f$[units]\f$
  real, intent(out), dimension(ilg) :: sfcurow !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: sfcvrow !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: sfcqrow !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: sfchrow !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: smltrol !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: znrol !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: fnrol !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: hmfnrol !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: gtrowl !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: snorowl !< Variable description\f$[units]\f$

  real, intent(out), dimension(ilg,im) :: cdmrot !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg,im) :: cdhrot !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg,im) :: z0_momentum_rot  !< tiled surface roughness for momentum \f$[m]\f$ 
  real, intent(out), dimension(ilg,im) :: z0_heat_rot  !< tiled surface roughness for momentum \f$[m]\f$
  real, intent(out), dimension(ilg,im) :: qgrot !< Variable description\f$[units]\f$

  real, intent(out), dimension(ilg,icanp1) :: fcanrow !< Variable description\f$[units]\f$

  real, intent(in),  dimension(ilg,im,nbs) :: lfsdbrot !<
  real, intent(in),  dimension(ilg,im,nbs) :: lfsfbrot !<
  real, intent(in),  dimension(ilg,im,nbs) :: lfssbrot !<
! Gas-phase chemistry
! Dry deposition for gas-phase chemistry species:
  real, intent(inout), dimension(ilg,nvdep) :: vddprox
  real, intent(out)  , dimension(ilg)       :: vdsfrox

  real, dimension(ilg,icanp1) :: lnz0row !< Variable description\f$[units]\f$
  real, dimension(ilg) :: zbldrow !< Variable description\f$[units]\f$

  real, dimension(ilg) :: ilmorow !< Variable description\f$[units]\f$
  real, dimension(ilg) :: uerow !< Variable description\f$[units]\f$

  integer, dimension(ilg, ntld, ignd) :: lc_isndrot
  integer, dimension(ilg, ntld)       :: lc_igdrrot

  integer :: il, i
  integer :: isnoalb
  integer :: nn
  !
  !     * the following switches select different run options.
  !
  !     * itc, itcg and itg are switches to choose the iteration scheme to
  !     * be used in calculating the canopy or ground surface temperature
  !     * respectively.  if the switch is set to 1, a bisection method is
  !     * used; if to 2, the newton-raphson method is used.
  !     * these are made consistent with the choice of isfld, since
  !     * for now (subject to change by diana later) each of the two
  !     * surface flux layer schemes only support one of the iteration
  !     * methods.
  !
  integer :: itc
  integer :: itcg
  integer :: itg

  !     *  If running with ctem read through the coupler, we fool classt into
  !     *  thinking that we are not running with ctem, so that the class
  !     *  canopy resistance is used. This is done by defining locally a new
  !     *  variable ictemmodt accordingly and passing that into classt as
  !     *  ictemmod. note that for classa, we still pass in ictemmod so that
  !     *  the ctem calculations are done there.
  !     *  This approach may be revisited !! !
  integer, parameter :: ictemmod = 1

  !
  !***********************************************************************
  !     * Initializations.
  !***********************************************************************
  !
  asvdrot = 1.0
  asidrot = 1.0
  !=======================================================================
  !     * zero out rot work arrays for initialization.
  !
  cdmrot = 0.    ; cdhrot = 0. ; qgrot = 0.
  z0_momentum_rot = 0.;  z0_heat_rot = 0.
  !
  !     * zero out sampled variables which are averaging over all tiles.
  !     * note !: this is only to be done for fields not accumulated
  !     *        over saverad or other saving intervals, since
  !     *        those are zeroed out after saving !
  !
  cdhrow = 0.  ; cdmrow  = 0. ; hfsrol  = 0.  ; hflrol = 0.
  qfsrol = 0.  ; qgrow   = 0. ; smltrol = 0. ; znrol   = 0.
  sfctrow = 0. ; sfctdrow = 0. ; sfcurow = 0. ; sfcvrow = 0. ; sfcqrow = 0. ; 
  sfchrow = 0. ; fnrol = 0.   ; gtrowl  = 0. ; snorowl = 0. ; hmfnrol = 0.

  !----------------------------------------------------------------------
  !     * set blending, anemometer, and screen level heights.
  !
  zbldrow = 100.0
  zdmrow = 10.0
  zdhrow = 2.0
  !
  !-----------------------------------------------------------------------
  !        * set choice of itteration paramater based on chosen surface
  !        * layer flux scheme.
  !
  if (islfd < 2) then
    itc=1
    itg=1
    itcg=1
  else
    call xit('SFCPROC_LAND', -1)
  end if

  if (phys_options%isnoalb) then
     isnoalb = 1 ! use new snow albedo parameterization
  else
     isnoalb = 0 ! use snow albedo parameterization from class 3.6
  end if
  !
  do il=il1, il2
    if (pa%flndrow(il) == 0.) then
      do nn=1, ntld
        pa%farerot(il,nn) = 0.
        pa%gtrot  (il,nn) = 0.
        pa%snorot (il,nn) = 0.
      end do
    end if
  end do

  ! These are evaluated once at kount == kstart
  if (kount /= kstart) then
     lc_isndrot(il1:il2, :, :) = nint(pa%isndrot(il1:il2, :, :))
     lc_igdrrot(il1:il2, :)    = nint(pa%igdrrot(il1:il2, :))
  end if

  if (phys_options%agcm_classic) then

    call classic_interface(pa, hfsrol, hflrol, qfsrol, cdmrot,              &
                           qgrot, qgrow, cdhrow, cdmrow,                    &
                           fcrol, fgrol, fcsrol, fgsrol,                    &
                           sfctrow, sfcqrow, sfcurow, sfcvrow, sfchrow,     &
                           znrol, hmfnrol, ilmorow, uerow,                  &
                           ulrow, vlrow, vmodl, gustrol, co2row,            &
                           dlonrow, bsfrac, smfrac, gtrowl, snorowl, fnrol, &
                           vmodsbs, gtrowbs, ustarbs, cdml,                 &
                           fcanrow, lnz0row, tarow, qarow,                  &
                           zrfmrow, zrfhrow, smltrol, presrow,              &
                           radj, arearow, depbrox, zdmrow, zdhrow, zbldrow, &
                           vpdrow, tadprow, padrrow, rhoarow, rhsirow,      &
                           rpcprow, trpcrow, spcprow, tspcrow,              &
                           lfsdbrot, lfsfbrot, lfssbrot,                    &
                           lc_isndrot, lc_igdrrot,                          &
                           kstart, kount, gmt, delt, iday, il1, il2, jlat,  &
                           savebeg, saverad, save3hr,                       &
                           asvdrot, asidrot,                                &
			   ! For using online lightning and fire plume:
			   phys_options%lightning, phys_options%ctem_fire, phys_options%cffeps_plume)
                           ! For gas-phase chemistry, not supported yet.
			   !vddprox, vdsfrox, phys_options%gas_chem)  
			   
     ! [CW] debugging
    ! do i=il1,il2
    !   if (pa%embcrow(i) > 0.) then
    !      write(*,*) 'pa%embcrow(i) in sfcproc_land after call to classic_interface is',pa%embcrow(i)
    !   end if
    ! end do			        

  else

    call class_ctem(hfsrol, hflrol, qfsrol, pa%tfxrow, pa%qfxrow, pa%hfsrot,      &
                    cdmrot, cdhrot, z0_momentum_rot, z0_heat_rot, qgrot,          &
                    pa%qfsrot, pa%hflrot, qgrow, cdhrow, cdmrow,                  &
                    pa%gsnorow, pa%rof3hrol, fcrol, fgrol, fcsrol, fgsrol,        &
                    sfctrow, sfctdrow, sfcqrow, sfcurow, sfcvrow, sfchrow,        &
                    pa%csalrol, pa%salbrol, pa%emisrow, pa%csalrot, pa%salbrot,   &
                    pa%emisrot, pa%gtrot, pa%snorot, pa%anrot, pa%rhonrot,        &
                    pa%fnrot, pa%tnrot, pa%ttrot, pa%tvrot, pa%wvlrot, pa%wvfrot, &
                    pa%mvrot, znrol, pa%gtrow, pa%flndrow, pa%algdvrot,           &
                    pa%algdnrot,pa%algwvrot, pa%algwnrot, hmfnrol, pa%dzgrow,     &
                    pa%porgrow, pa%fcaprow, pa%beglrol, pa%begrol, pa%bwglrol,    &
                    pa%qfslrol, pa%rofrol, pa%rofrow, pa%roforol, pa%roforow,     &
                    pa%qfnrol, pa%qfvfrol, pa%fsgvrow, pa%fsggrow, pa%flgvrow,    &
                    pa%flggrow, pa%hfsvrow, pa%hfsgrow, pa%hmfvrow, pa%hmfnrow,   &
                    pa%hfcnrow, pa%pivfrow, pa%pivlrow, pa%pinrow, pa%pigrow,     &
                    pa%qfgrow, pa%qfnrow, pa%qfvlrow, pa%qfvfrow, pa%fsgnrow,     &
                    pa%flgnrow, pa%hfsnrow, pa%rofvrow, pa%rofnrow, pa%rovgrow,   &
                    pa%wtrvrow, pa%wtrnrow, pa%wtrgrow, &
                    pa%hflvrow, pa%hflnrow, pa%hflgrow, pa%tgrot, pa%thlqrot,     &
                    pa%thicrot, pa%wgfrow, pa%wglrow, pa%hfcgrow, pa%qfvgrow,     &
                    pa%hmfgrow, pa%gflxrow, pa%petrow, pa%garow, pa%rofsrow,      &
                    pa%rofbrow, pa%wtabrow, ilmorow, uerow, pa%hblrow, pa%fcanrot, &
                    pa%alvcrot, pa%alicrot, pa%lnz0rot, pa%lamxrot, pa%lamnrot,   &
                    pa%cmasrot, pa%rootrot, pa%sandrot, pa%clayrot, pa%orgmrot,   &
                    pa%dlzwrot, pa%porgrot, pa%thrrot, pa%thmrot, pa%birot,       &
                    pa%psisrot, pa%grksrot, pa%thrarot, pa%hcpsrot, pa%tcsrot,    &
                    pa%thfcrot, pa%psiwrot, pa%thlwrot, pa%socirot, pa%zbtwrot,   &
                    lc_isndrot, lc_igdrrot, ulrow, vlrow, vmodl, gustrol, co2row, &
                    dlonrow, bsfrac, smfrac, gtrowl, snorowl, fnrol, vmodsbs,     &
                    gtrowbs, ustarbs, cdml, fcanrow, lnz0row, tarow, qarow,       &
                    zrfmrow, zrfhrow, pa%pcprol, pa%dpthrot, pa%drnrot, pa%tbasrot,  &
                    pa%fnrow, smltrol, pa%fsfrot, pa%fdlrot, pa%fsvrot, pa%fsirot, &
                    pa%fsgrot, pa%flgrot, pa%fvgrow, pa%fvnrow, pa%skygrow,       &
                    pa%skynrow, pa%cszrol, presrow, pa%drrow, pa%cldarol,         &
                    pa%tpndrot, pa%zpndrot, pa%tavrot, pa%qavrot, pa%wsnorot,     &
                    pa%tsfsrot, pa%tgrow, pa%zpndrow, pa%tbasrow, pa%anrow,       &
                    pa%tnrow, pa%rhonrow, pa%snorow, pa%tvrow, pa%wvlrow, pa%wvfrow, &
                    pa%ttrow, pa%mvrow, pa%wsnorow, pa%farerot, radj, arearow,     &
                    pa%rmatcrot, pa%rtctmrot, pa%ailcrot, pa%paicrot, pa%slaicrot, &
                    pa%fcancrot, pa%todfcrot, pa%ailcgrot, pa%slairot, pa%cfcanrot,&
                    pa%calvcrot, pa%calicrot, pa%zolncrot, pa%cmascrot,            &
                    pa%co2cg1rot, pa%co2cg2rot, pa%co2cs1rot, pa%co2cs2rot,        &
                    pa%cfluxcsrot,pa%cfluxcgrot, pa%tartl, pa%fsnowrtl, pa%tcanortl, &
                    pa%tcansrtl, pa%tbarrtl, pa%tbarcrtl, pa%tbarcsrtl, pa%tbargrtl, &
                    pa%tbargsrtl, pa%thliqcrtl,pa%thliqgrtl, pa%thicecrtl,           &
                    pa%ancsrtl, pa%ancgrtl, pa%rmlcsrtl, pa%rmlcgrtl,                &
                    pa%soilcrot, pa%litrcrot, pa%rootcrot, pa%stemcrot, pa%gleafcrot,&
                    pa%bleafcrot,pa%fallhrot, pa%posphrot, pa%leafsrot, pa%growtrot, &
                    pa%lastrrot, pa%lastsrot, pa%thisylrot,pa%stemhrot, pa%roothrot, &
                    pa%tempcrot, pa%ailcbrot, pa%bmasvrot, pa%veghrot, pa%rootdrot,  &
                    pa%cvegrot, pa%cdebrot, pa%chumrot, pa%prefrot, pa%newfrot, &
                    pa%fcolrot, pa%cvegrow, pa%cdebrow, pa%chumrow, pa%clairow, &
                    pa%cfnprow, pa%cfnerow, pa%cfrvrow, pa%cfgprow, pa%cfnbrow, &
                    pa%cffvrow, pa%cffdrow, pa%cflvrow, pa%cfldrow, pa%cflhrow, &
                    pa%cbrnrow, pa%cfrhrow, pa%cfhtrow, pa%cflfrow, pa%cfrdrow, &
                    pa%cfrgrow, pa%cfrmrow, pa%cvglrow, pa%cvgsrow, pa%cvgrrow, &
                    pa%cfnlrow, pa%cfnsrow, pa%cfnrrow, pa%ch4hrow, pa%ch4nrow, &
                    pa%wfrarow, pa%cw1drow, pa%cw2drow, pa%fcolrow, pa%curfrow, &
                    pa%wetfrow, pa%wetsrow, pa%lghtrow, pa%cfgprol, pa%cfrvrol, &
                    pa%cfrhrol, pa%cfrdrol, pa%refrow, pa%refrot, pa%bcsnrow, &
                    pa%bcsnrot, depbrox, zdmrow, zdhrow, zbldrow, vpdrow, tadprow, &
                    padrrow, rhoarow, rhsirow, rpcprow, trpcrow, spcprow, tspcrow, &
                    lfsdbrot, lfsfbrot, lfssbrot, &
!
!    following are cmip6 ctem related land cover output variables
!
                    pa%brfrrow, pa%c3crrow, pa%c4crrow, pa%crpfrow, pa%c3grrow, &
                    pa%c4grrow, pa%grsfrow, pa%bdtfrow, pa%betfrow, pa%ndtfrow, &
                    pa%netfrow, pa%treerow, pa%vegfrow, pa%c3pfrow, pa%c4pfrow, &
                    pa%clndrow, &
  !
                    islfd, itc, itg, itcg, izref, ials, ictemmod, isnoalb, &
                    kstart, kount, gmt, delt, iday, il1, il2, jlat, &
                    savebeg, saverad, save3hr, asvdrot, asidrot,    &
                    zsnmin, zsnmax1, zsnmax2, reff0, &
                    !
                    ! For gas-phase chemistry, if needed:
                    vddprox, vdsfrox, phys_options%gas_chem, &
		    ! For using online lightning:
		    pa%elcgrow, phys_options%lightning, pa%popdin, &
		    ! For fire plume height:
		    pa%embcrow, pa%emocrow, pa%fienrow, pa%fabrow, phys_options%cffeps_plume, &
		    phys_options%ctem_fire, pa%embcrol, pa%emocrol, pa%fienrol)
		    
  end if
  
  ! Save isndrot and igdrrot indices
  pa%isndrot(il1:il2, :, :) = real(lc_isndrot(il1:il2, :, :))
  pa%igdrrot(il1:il2, :)    = real(lc_igdrrot(il1:il2, :))
  !
  return
  end subroutine sfcproc_land
