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
                    pressg, hfsrol, qfsrol, hfsrot, cdmrot, cdhrot, &
                    z0_momentum_rot, z0_heat_rot, qgrot, qfsrot, &
                    qgrow, cdm, cdml, cdmnl, &
                    fc, fg, fcs, fgs, bsfrac, smfrac, &
                    fwatrow, fcanrow, prerow, rain, snow, gtrowl, snorowl, fnrol, &
                    gustrol, zsnm, zspd, zspdso, zspdsbs, gtrowbs, ustarbs, &
                    radj,   dlonrow, arearow, jlat, il1, il2, ilg, iosic, &
                    kount,  gmt, savebeg, saverad, save1hr, save3hr, save6hr, &
                    sicn_crt, lstag)
!
  use agcm_types_mod,   only: phys_arrays_type
  use agcm_types_mod,   only: phys_options
  use agcm_types_mod,   only: phys_diag
  use psizes_19,        only: ilev, ntrac, im, ican, ilgm, nbs
  use times_mod,        only: delt, iday, kstart
  use phys_consts,      only: grav, rgas, sbc
  use tracers_info_mod, only: ico2
  use chem_params_mod,  only: nvdep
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
  real,    intent(in) :: save1hr !< Reciprocal of timestep interval to save 1-hour output \f$[unitless]\f$
  real,    intent(in) :: save3hr !< Reciprocal of timestep interval to save 3-hour output \f$[unitless]\f$
  real,    intent(in) :: save6hr !< Reciprocal of timestep interval to save 6-hour output \f$[unitless]\f$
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
  real, intent(out),   dimension(ilg,im)   :: cdhrot !< Variable description\f$[units]\f$
  real, intent(out),   dimension(ilg,im)   :: z0_momentum_rot  !< tiled surface roughness for momentum \f$[m]\f$
  real, intent(out),   dimension(ilg,im)   :: z0_heat_rot  !< tiled surface roughness for momentum \f$[m]\f$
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

  integer :: ksalb
  integer :: ib
  integer :: il
  integer :: mm
  real, parameter :: co2_mwg = 44.011
  !     * molecular weight of dry air for conversion between vmr and mmr.
  real, parameter :: air_mwg = 28.970
  real    :: swmod
  real,   dimension(ilg) :: cdh !<
  real,   dimension(ilg) :: depbrox !<
  real,   dimension(ilg) :: efrow !<
  real,   dimension(ilg) :: hflrol !<
  real,   dimension(ilg) :: sfctrow !< 2m temperature
  real,   dimension(ilg) :: sfctdrow !< 2m dew point temperature
  real,   dimension(ilg) :: sfcqrow !< 2m specific humidity 
  real,   dimension(ilg) :: sfchrow !< 2m relative humidity
  real,   dimension(ilg) :: sfcurow !< zonal wind component at 10 m 
  real,   dimension(ilg) :: sfcvrow !< meridional wind component at 10 m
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
  !     * Lowest-level CO2 concentration values for ctem, in ppmv.
  !
  real, dimension(ilg) :: co2row !<
  !
  ! Local gas-phase chemistry variables
  real, dimension(ilg)        :: vdsfrox
  real, dimension(ilg, nvdep) :: vddprox
  !
  real, dimension(ilg,im) :: asvdrot !<
  real, dimension(ilg,im) :: asidrot !<
  real, dimension(ilg) :: zdmrow !< Variable description\f$[units]\f$
  real, dimension(ilg) :: zdhrow !< Variable description\f$[units]\f$
  real, dimension(ilg) :: vpdrow !< Variable description\f$[units]\f$
  real, dimension(ilg) :: tadprow !< Variable description\f$[units]\f$
  real, dimension(ilg) :: padrrow !< Variable description\f$[units]\f$
  real, dimension(ilg) :: rhoarow !< Variable description\f$[units]\f$
  real, dimension(ilg) :: rpcprow !< Variable description\f$[units]\f$
  real, dimension(ilg) :: trpcrow !< Variable description\f$[units]\f$
  real, dimension(ilg) :: spcprow !< Variable description\f$[units]\f$
  real, dimension(ilg) :: tspcrow !< Variable description\f$[units]\f$
  real, dimension(ilg) :: rhsirow !< Variable description\f$[units]\f$

  !     * internal arrays to support 4-band solar.
  real, dimension(ilg,im,nbs) :: lfsdbrot !<
  real, dimension(ilg,im,nbs) :: lfsfbrot !<
  real, dimension(ilg,im,nbs) :: lfssbrot !<
  real, dimension(ilg,im,nbs) :: lcsdbrot !<
  real, dimension(ilg,im,nbs) :: lcsfbrot !<
  !
  real, dimension(ilgm) :: pregat !<  !!! Bug Alert: Really should not be here !!!
  !
  real, parameter :: zsnmin=5.e-2 !<
  real            :: zsnmax1 !<
  real, parameter :: zsnmax2=25.e-2 !<
  !
  !
  !     * if ipcp=1, the rainfall-snowfall cutoff is taken to lie at 0 c.
  !     * if ipcp=2, a linear partitioning of precipitation betweeen
  !     * rainfall and snowfall is done between 0 c and 2 c.
  !     * if ipcp=3, rainfall and snowfall are partitioned according to
  !     * a polynomial curve between o c and 6 c.
  !     * if ipcp=4, rainfall and snowfall are taken from the respective
  !     * input fields {rprerow,sprerow} passed from the physics.
  !
  integer, parameter :: ipcp  = 4
  !
  !     * if izref=1, the bottom of the atmospheric model is taken
  !     * to lie at the ground surface.
  !     * if izref=2, the bottom of the atmospheric model is taken
  !     * to lie at the local roughness height.
  integer, parameter :: izref = 2
  !
  !     * if islfd=0, drcoef is called for surface stability corrections
  !     * and the original gcm set of screen-level diagnostic calculations
  !     * is done.
  !     * if islfd=1, drcoef is called for surface stability corrections
  !     * and sldiag is called for screen-level diagnostic calculations.
  !     * if islfd=2, flxsurfz is called for surface stability corrections
  !     * and diasurf is called for screen-level diagnostic calculations.
  !
  integer, parameter :: islfd = 0
  !
  !     * if ials is zero, the values of snow albedo calculated by class is used.
  !     * if this switch is set to 1, the value of the corresponding parameter
  !     * calculated by class is overridden by a user-supplied input value.
  !     * This is useful mainly for specialized stand-alone class runs.
  !     * normally, it should be set to 0.
  integer, parameter :: ials = 0
  !
  ! define parameters for "climatological" snow grain size.  use 2 values,
  ! one for sea-ice (based on discussion with josh king, eccc) and one
  ! for all other land types.  pass them into the snow grain growth routines.
  !
  real, parameter :: reff0_land = 5.452563e-5 ! ssa = 60 m^2/kg
  real, parameter :: reff0_sea  = 1.090513e-4 ! ssa = 30 m^2/kg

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
    if (fwatrow(il) <     1.0e-6) fwatrow(il) = 0.0
    if (fwatrow(il) > 1.0-1.0e-6) fwatrow(il) = 1.0
  end do
  !
  !     * define critical threshold of sea-ice concentration above which
  !     * grid point is considered to be sea-ice.
  !
  sicn_crt=tiny(sicn_crt)
  !
  !===================================================================
  !     * calculation of reference values.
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

  if (phys_options%pla .and. phys_diag%pfrc) then
     depbrox(il1:il2) = pa%bcdpfrow(il1:il2)
  else
     depbrox(il1:il2) = pa%depbrow(il1:il2)
  end if
  !
  ! Initialize dry deposition velocities if chemistry is on
  if (phys_options%gas_chem) vddprox(:,:) = 0.0
  !
  !     * zero out fields corresponding to rot variables which are used
  !     * over both land and water.
  !
  pa%snorow = 0.  ; pa%gtrow = 0.    ; pa%anrow = 0.   ; pa%tnrow = 0.
  pa%refrow = 0.  ; pa%bcsnrow = 0.  ; pa%emisrow = 0. ; pa%rhonrow = 0.
  pa%tfxrow = 0.  ; pa%qfxrow = 0.   ; pa%salbrol = 0. ; pa%csalrol = 0.
  !
  !-----------------------------------------------------------------------
  !     * abort if ipcp/=4 (new standard).
  !
  if (ipcp /= 4) call xit('SURFACE', -1)
  !
  !     * general calculations useful over both land and water.
  !
  call classi(vpdrow, tadprow, padrrow, rhoarow, rhsirow, &
              rpcprow, trpcrow, spcprow, tspcrow, &
              tsrow, qsrow, prerow, rain, snow, pressg, &
              ipcp, ilg, il1, il2)
  !
  if (.not. phys_options%isnoalb) then
    ! put the total flux into the band mean arrays
    do mm = 1, im
      do ib = 1, nbs
        do il = il1, il2
          !
          !              * ensure positive definite.
          !
          pa%fsdrot(il,mm) = max(pa%fsdrot(il,mm),0.)
          pa%fsfrot(il,mm) = max(pa%fsfrot(il,mm),0.)
          pa%csdrot(il,mm) = max(pa%csdrot(il,mm),0.)
          pa%csfrot(il,mm) = max(pa%csfrot(il,mm),0.)
          pa%fsvrot(il,mm) = max(pa%fsvrot(il,mm),0.)
          pa%fsirot(il,mm) = max(pa%fsirot(il,mm),0.)
          !
          lfsdbrot(il,mm,ib)   = pa%fsdrot(il,mm)
          lfsfbrot(il,mm,ib)   = pa%fsfrot(il,mm)
          lcsdbrot(il,mm,ib)   = pa%csdrot(il,mm)
          lcsfbrot(il,mm,ib)   = pa%csfrot(il,mm)
          if (ib == 1) then
            lfssbrot(il,mm,ib) = pa%fsvrot(il,mm)
          else
            lfssbrot(il,mm,ib) = pa%fsirot(il,mm)
          end if
        end do
      end do
    end do
  else
    ! use the band-by-band results
    do ib = 1, nbs
      do mm = 1, im
        do il = il1, il2
          lfsdbrot(il,mm,ib) = pa%fsdbrot(il,mm,ib)
          lfsfbrot(il,mm,ib) = pa%fsfbrot(il,mm,ib)
          lcsdbrot(il,mm,ib) = pa%csdbrot(il,mm,ib)
          lcsfbrot(il,mm,ib) = pa%csfbrot(il,mm,ib)
          lfssbrot(il,mm,ib) = pa%fssbrot(il,mm,ib)
          if (pa%fsfbrot(il,mm,ib) < 0.0 &
              .or. pa%csfbrot(il,mm,ib) < 0.0) then
            write(6,*) il,ib,pa%fsdbrot(il,mm,ib),pa%fsfbrot(il,mm,ib), &
                             pa%csdbrot(il,mm,ib),pa%csfbrot(il,mm,ib)
            call xit('SURFACE', -1)
          end if
        end do
      end do
    end do
  end if
  !
  !     * accumulate the snowfall rate. use partitioned snowfall
  !     * rate from classi.
  !
  do il=il1, il2
    pa%pcpnrow(il)  = pa%pcpnrow(il)   + spcprow(il)*rhsirow(il) * saverad
    pa%pcpnrol(il)  = spcprow(il)*rhsirow(il)
  end do
  if(phys_diag%extra_diag_1h) then
    do il=il1, il2
      pa%pcpn1hrow(il)= pa%pcpn1hrow(il) + spcprow(il)*rhsirow(il) * save1hr
    end do
  end if  
  if(phys_diag%extra_diag_3h) then
    do il=il1, il2
      pa%pcpn3hrow(il)= pa%pcpn3hrow(il) + spcprow(il)*rhsirow(il) * save3hr
    end do
  end if
  if(phys_diag%extra_diag_6h) then
    do il=il1, il2
      pa%pcpn6hrow(il)= pa%pcpn6hrow(il) + spcprow(il)*rhsirow(il) * save6hr
    end do
  end if
  !
  if (phys_options%pla) then
     zsnmax1 = 20.e-2 !<
  else
     zsnmax1 = 10.e-2 !<
  end if
  !
  !***********************************************************************
  !     * land component.
  !***********************************************************************
  !
  call sfcproc_land(pa, hfsrol, hflrol, qfsrol, hfsrot, cdmrot, cdhrot,           &
                    z0_momentum_rot, z0_heat_rot, qgrot, qfsrot,                  &
                    qgrow,  cdh, cdm, efrow, fc, fg, fcs, fgs,                    &
                    sfctrow, sfctdrow, sfcqrow, sfcurow, sfcvrow, sfchrow, znrol, & 
                    zsnm, uref, vref, zspd, zspdsbs, ustarbs, gustrol, smlt,      &
                    gtrowbs, gtrowl, snorowl, co2row, bsfrac, smfrac, prerow,     &
                    fcanrow, tsrow, qsrow, zref, zref, pressg,                    &
                    radj, arearow, dlonrow, depbrox, vddprox, vdsfrox,            &
                    zdmrow, zdhrow, vpdrow, tadprow, padrrow, rhoarow,            &
                    rhsirow, rpcprow, trpcrow, spcprow, tspcrow, fnrol, cdml,     &
                    lfsdbrot, lfsfbrot, lfssbrot, asvdrot, asidrot, pregat,       &
                    kstart, kount, gmt, delt, iday, il1, il2, jlat,               &
                    islfd, izref, ials, savebeg, saverad, save3hr,                &
                    zsnmin, zsnmax1, zsnmax2, reff0_land)
  !
  !***********************************************************************
  !     * lakes component.
  !***********************************************************************
  !
  call sfcproc_lake(pa, hfsrol, hflrol, qfsrol, hfsrot, cdmrot, cdhrot,         &
                    z0_momentum_rot, z0_heat_rot, qgrot, qfsrot,                &
                    qgrow, cdh, cdm, efrow, zdmrow, zdhrow, depbrox, sfctrow,   &
                    sfctdrow, sfcqrow, sfcurow, sfcvrow, sfchrow, znrol, smlt,  &
                    uref, vref, tsrow, qsrow, zref, zref, pressg,               &
                    padrrow, rhoarow, rhsirow, rpcprow, trpcrow, spcprow, tspcrow, &
                    pregat, lfsdbrot, lfsfbrot, lfssbrot, asvdrot, asidrot,     &
                    radj, reff0_land, jlat, islfd, izref, ials, &
                    zsnmin, zsnmax1, zsnmax2, il1, il2, delt, savebeg, saverad)
  !***********************************************************************
  !     * water/ice component.
  !***********************************************************************
  !
  call sfcproc_water(pa, hfsrol, hflrol, qfsrol, hfsrot, cdmrot, cdhrot,          &
                     z0_momentum_rot, z0_heat_rot, qgrot, qfsrot,                 &
                     qgrow, cdh, cdm, efrow, prerow, snow, fwatrow, sfctrow,      &
                     sfctdrow, sfcqrow, sfcurow, sfcvrow, sfchrow, znrol, smlt,   &
                     tref, uref, vref, zspd, gustrol, tsrow, qsrow, zref, zref,   &
                     pressg, depbrox, zdmrow, zdhrow, rhsirow, spcprow,           &
                     zspdso, cdmnl, vddprox,                                      &
                     lfsdbrot, lfsfbrot, lcsdbrot, lcsfbrot, sicn_crt, reff0_sea, &
                     ksalb, zsnmin, zsnmax1, zsnmax2, jlat, islfd, il1, il2,      &
                     delt, savebeg, saverad)
  !
  !===========================================================================
  !
  if (phys_options%gas_chem) then
     pa%vddprow(il1:il2, :) = vddprox(il1:il2, :)
     pa%vdsfrow(il1:il2) = vdsfrox(il1:il2)
  end if
  !
  shjlev(il1:il2) = shj(il1:il2,ilev)
  !===========================================================================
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
    pa%stdarow(il)=pa%stdarow(il)+sfctdrow(il)*saverad
    pa%sqrow(il)=pa%sqrow(il)+sfcqrow(il)*saverad
    pa%surow(il)=pa%surow(il)+sfcurow(il)*saverad
    pa%svrow(il)=pa%svrow(il)+sfcvrow(il)*saverad
    pa%srhrow(il)=pa%srhrow(il)+sfchrow(il)*saverad
    pa%swarow (il)=pa%swarow (il)+swmod   *saverad
    pa%swarol (il)=pa%swarol (il)+swmod   *savebeg
    pa%pmslrol(il)=pa%pmslrol(il)+pmsl(il)*savebeg

    if (phys_diag%extra_diag_3h) then
      ! 3-hour output (averaged)
      pa%hfs3hrow (il)=pa%hfs3hrow (il)+hfsrol (il)*save3hr
      pa%hfl3hrow (il)=pa%hfl3hrow (il)+hflrol (il)*save3hr
      pa%st3hrow(il)  =pa%st3hrow(il)  +sfctrow(il)*save3hr
      pa%stda3hrow(il) =pa%stda3hrow(il) +sfctdrow(il)*save3hr
      pa%su3hrow(il)  =pa%su3hrow(il)  +sfcurow(il)*save3hr
      pa%sv3hrow(il)  =pa%sv3hrow(il)  +sfcvrow(il)*save3hr
      pa%swa3hrow(il) =pa%swa3hrow(il)  +swmod*save3hr
      pa%pmsl3hrow(il)=pa%pmsl3hrow(il)+pmsl(il)*save3hr
      pa%wgl3hrow(il)=pa%wglrow(il,1)
      pa%wgf3hrow(il)=pa%wgfrow(il,1)
    end if

    if (phys_diag%extra_diag_6h) then    
      ! 6-hour output (averaged)
      pa%srh6hrow(il)  =pa%srh6hrow(il)   +sfchrow(il)*save6hr
      pa%swa6hrow(il)  =pa%swa6hrow(il)   +swmod*save6hr
      pa%st6hrow(il)   =pa%st6hrow(il)    +sfctrow(il)*save6hr
      pa%gt6hrow(il)   =pa%gt6hrow(il)    +pa%gtrow(il)*save6hr
      pa%su6hrow(il)   =pa%su6hrow(il)    +sfcurow(il)*save6hr
      pa%sv6hrow(il)   =pa%sv6hrow(il)    +sfcvrow(il)*save6hr
      pa%sq6hrow(il)   =pa%sq6hrow(il)    +sfcqrow(il)*save6hr

      pa%gt6irol(il)   = pa%gtrow(il)
      pa%su6irol(il)   = sfcurow(il)
      pa%sv6irol(il)   = sfcvrow(il)

    end if

    if (phys_diag%extra_diag_1h) then    
      ! 1-hour output (averaged)
      pa%hfs1hrow (il)=pa%hfs1hrow (il)+hfsrol (il)*save1hr
      pa%hfl1hrow (il)=pa%hfl1hrow (il)+hflrol (il)*save1hr
      pa%srh1hrow(il) =pa%srh1hrow(il) +sfchrow(il)*save1hr
      pa%sq1hrow(il)  =pa%sq1hrow(il)  +sfcqrow(il)*save1hr
      pa%swa1hrow(il) =pa%swa1hrow(il) +swmod*save1hr
      pa%st1hrow(il)  =pa%st1hrow(il)  +sfctrow(il)*save1hr
      pa%gt1hrow(il)  =pa%gt1hrow(il)  +pa%gtrow(il)*save1hr
      pa%su1hrow(il)  =pa%su1hrow(il)  +sfcurow(il)*save1hr
      pa%sv1hrow(il)  =pa%sv1hrow(il)  +sfcvrow(il)*save1hr

      pa%pmsl1irol(il) = pmsl(il)
      pa%su1irol(il)  = sfcurow(il)
      pa%sv1irol(il)  = sfcvrow(il)
    end if

    pa%sq3hrow(il)=sfcqrow(il)
    pa%strol(il)=sfctrow(il)
    pa%stdarol(il)=sfctdrow(il)
    pa%surol(il)=sfcurow(il)
    pa%svrol(il)=sfcvrow(il)
    pa%sqrol(il)=sfcqrow(il)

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

  if (phys_diag%xtradust) then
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
