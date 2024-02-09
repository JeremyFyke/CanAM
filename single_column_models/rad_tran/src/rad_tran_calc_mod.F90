!>\file
!>\brief Call routines to perform the radiative transfer calculations.  This can
!! be slightly different depending on the application.
!!
!! @author Jason Cole
!

module rad_tran_calc_mod
  use strat_aerosol_mod, only: calc_strat_aerosol_optics
  use aerosols_optics_mod, only: aerosols_optics
  !use radiation_mod, only: raddriv
  implicit none

  private rt_rfmip

contains

  subroutine rad_tran_calc(cfg) ! input

    use parameters_mod, only : maxlen_char, pi

    use read_config_file_mod, only : cfg_values

    implicit none

    ! input
    type(cfg_values), intent(in) :: cfg !< Configuration

    if (cfg%input_type == 1) then ! rfmip type input
      ! read in the data from the netcdf file
      call rt_rfmip(cfg) ! input
    elseif(cfg%input_type == 2) then ! gcm input from right before raddriv
      call rt_full_gcm(cfg)
    elseif(cfg%input_type == 3) then ! global gcm input from right before raddriv
      call rt_full_gcm(cfg)
    else
      write(*,*) 'unrecognized input_type.  stopping.'
      stop
    endif ! input_type

    return
  end subroutine rad_tran_calc

  subroutine rt_rfmip(cfg) ! input

    ! Perform radiative transfer calculations for rfmip.
    ! This is a bit different than how the radiative transfer is done in
    ! CanAM as we call raddriv 3 times.
    ! 1. First as normal to get the solar fluxes < 4 microns
    ! 2. Second time to get the solar fluxes > 4 microns (thermal calculations with temperature = 0 k)
    ! 3. Third time to get thermal fluxes without solar input (cosine of solar zenith angle = 0.0)
    !
    ! Also the way the canam code is currently set up it is necessary to call raddriv 1 column
    ! at a time (this will be adjusted in the future).
    ! Ugly but declare local "column" versions of the arrays, and copy information
    ! in and out of them as needed.  This is to avoid creation of dozens of temporary
    ! arrays when the subroutine is called.

    use parameters_mod, only : maxlen_char, &
                               nbs,         &
                               nbl,         &
                               cldwatmin,   &
                               r_zero,      &
                               r_one,       &
                               pi
    use arrays_mod

    use read_config_file_mod, only : cfg_values

    use sdet_mod, only : rrsq

    implicit none

    ! input
    type(cfg_values), intent(in) :: cfg !< Configuration

    ! local
    integer, parameter :: ilg_loc = 1

    integer :: il ! Counter for columns
    integer :: l  ! Counter for vertical layers
    integer :: il1 ! Start column
    integer :: il2 ! Stop column

    logical :: lcsw ! Switch to perform solar radiative transfer calculation
    logical :: lclw ! Switch to perform thermal radiative transfer calculation
    logical :: lrefract ! Switch to account for refraction of the solar beam (.true. is yes, .false. is no)
    logical :: l_zero_lwsrc ! Switch to zero out thermal sources (.true. is yes, .false. is no).  used for offline calculations.
    integer :: nstrm  ! Switch for 2- or 4-stream radiative transfer formulation (0=pre 4-stream) \f$[unitless]\f$

    real :: solar_c ! "solar constant", aka the total solar irradiance

    real, dimension(ilg_loc) :: fsgroll
    real, dimension(ilg_loc) :: fsdroll
    real, dimension(ilg_loc) :: fsfroll
    real, dimension(ilg_loc) :: fsvroll
    real, dimension(ilg_loc) :: fsiroll
    real, dimension(ilg_loc) :: fdlroll
    real, dimension(ilg_loc) :: flgroll
    real, dimension(ilg_loc) :: fdlcroll
    real, dimension(ilg_loc) :: csbroll
    real, dimension(ilg_loc) :: clbroll
    real, dimension(ilg_loc) :: fsrroll
    real, dimension(ilg_loc) :: fsrcroll
    real, dimension(ilg_loc) :: olrroll
    real, dimension(ilg_loc) :: olrcroll
    real, dimension(ilg_loc) :: parroll
    real, dimension(ilg_loc) :: csdroll
    real, dimension(ilg_loc) :: csfroll
    real, dimension(ilg_loc) :: fsloroll
    real, dimension(ilg_loc) :: fsamroll
    real, dimension(ilg_loc) :: flamroll
    real, dimension(ilg_loc) :: fsoroll

    real, dimension(ilg_loc) :: pressgl
    real, dimension(ilg_loc) :: gtrowl
    real, dimension(ilg_loc) :: oztopl
    real, dimension(ilg_loc) :: cszrowl
    real, dimension(ilg_loc) :: vtaurowl
    real, dimension(ilg_loc) :: troprowl
    real, dimension(ilg_loc) :: emisrowl
    real, dimension(ilg_loc) :: cldtroll

    ! Real arrays of rank 3 used for raddriv call
    ! these are dimensioned (ilg,ilev,idimr)
    real, dimension(ilg_loc,cfg%ilev,cfg%idimr) :: aerinl

    ! These are dimensioned (ilgz,ilev,nbs)
    real, dimension(ilg_loc,cfg%ilev,nbs) :: sw_ext_sal
    real, dimension(ilg_loc,cfg%ilev,nbs) :: sw_ssa_sal
    real, dimension(ilg_loc,cfg%ilev,nbs) :: sw_g_sal

    ! These are dimensioned (ilgz,ilev,nbl)
    real, dimension(ilg_loc,cfg%ilev,nbl) :: lw_abs_sal

    real, dimension(ilg_loc,cfg%ilev)     :: exta055!< Aerosol extinction optical thickness \f$[1]\f$
    real, dimension(ilg_loc,cfg%ilev,nbs) :: exta   !< Aerosol shortwave extinction optical depth
    real, dimension(ilg_loc,cfg%ilev,nbs) :: exoma  !< Aerosol optical depth times SSA
    real, dimension(ilg_loc,cfg%ilev,nbs) :: exomga !< Aerosol optical depth times asymmetry factor
    real, dimension(ilg_loc,cfg%ilev,nbs) :: fa     !<
    real, dimension(ilg_loc,cfg%ilev,nbl) :: absa !< stratospheric aerosol absorption coefficient
  !
    real, dimension(ilg_loc,cfg%ilev,nbs) :: vstau !< solar stratospheric aerosol optical depth \f$[1]\f$
    real, dimension(ilg_loc,cfg%ilev,nbs) :: vsssa !< solar stratospheric aerosol single scattering albedo \f$[1]\f$
    real, dimension(ilg_loc,cfg%ilev,nbs) :: vsg   !< solar stratospheric aerosol asymmetry factor \f$[1]\f$

    real, dimension(ilg_loc,cfg%ilev,nbl) :: vsabs !< thermal stratospheric aerosol absorptance \f$[m^2/gram]\f$

    ! These are dimensioned (ilg, ilev,nxloc)
    real, dimension(ilg_loc,cfg%ilev,cfg%nxloc) :: rel_subl
    real, dimension(ilg_loc,cfg%ilev,cfg%nxloc) :: rei_subl
    real, dimension(ilg_loc,cfg%ilev,cfg%nxloc) :: clw_subl
    real, dimension(ilg_loc,cfg%ilev,cfg%nxloc) :: cic_subl

    ! These are dimensioned (ilg, im, nbs)
    real, dimension(ilg_loc,cfg%im,nbs) :: salbrotl
    real, dimension(ilg_loc,cfg%im,nbs) :: csalrotl

    ! These are dimensioned (ilg, im)
    real, dimension(ilg_loc,cfg%im) :: emisrotl

    ! Real arrays of rank 2 used for raddriv call

    ! These are dimensioned (ilg,ilev)
    real, dimension(ilg_loc,cfg%ilev)   :: hrsrowl
    real, dimension(ilg_loc,cfg%ilev)   :: hrlrowl
    real, dimension(ilg_loc,cfg%ilev)   :: hrscrowl
    real, dimension(ilg_loc,cfg%ilev)   :: hrlcrowl
    real, dimension(ilg_loc,cfg%ilev,3) :: hrsh2orowl
    real, dimension(ilg_loc,cfg%ilev,9) :: hrso3rowl
    real, dimension(ilg_loc,cfg%ilev)   :: hrsco2rowl
    real, dimension(ilg_loc,cfg%ilev)   :: hrsch4rowl
    real, dimension(ilg_loc,cfg%ilev,2) :: hrso2rowl
    real, dimension(ilg_loc,cfg%ilev,9) :: hrlh2orowl
    real, dimension(ilg_loc,cfg%ilev)   :: hrlo3rowl
    real, dimension(ilg_loc,cfg%ilev,2) :: hrlco2rowl
    real, dimension(ilg_loc,cfg%ilev)   :: hrlch4rowl
    real, dimension(ilg_loc,cfg%ilev)   :: hrln2orowl

    real, dimension(ilg_loc,cfg%ilev) :: tbndroll
    real, dimension(ilg_loc,cfg%ilev) :: ea55roll
    real, dimension(ilg_loc,cfg%ilev) :: shjl
    real, dimension(ilg_loc,cfg%ilev) :: delpl
    real, dimension(ilg_loc,cfg%ilev) :: dzl
    real, dimension(ilg_loc,cfg%ilev) :: unotndl
    real, dimension(ilg_loc,cfg%ilev) :: ozphsl ! In physici, this is (ilg,ilev+1) but only a section (ilg,ilev) is sent to raddriv
    real, dimension(ilg_loc,cfg%ilev) :: qcl
    real, dimension(ilg_loc,cfg%ilev) :: co2roxl
    real, dimension(ilg_loc,cfg%ilev) :: ch4roxl
    real, dimension(ilg_loc,cfg%ilev) :: n2oroxl
    real, dimension(ilg_loc,cfg%ilev) :: f11roxl
    real, dimension(ilg_loc,cfg%ilev) :: f12roxl
    real, dimension(ilg_loc,cfg%ilev) :: f113roxl
    real, dimension(ilg_loc,cfg%ilev) :: f114roxl
    real, dimension(ilg_loc,cfg%ilev) :: ccldl
    real, dimension(ilg_loc,cfg%ilev) :: rhcl
    real, dimension(ilg_loc,cfg%ilev) :: anul
    real, dimension(ilg_loc,cfg%ilev) :: etal

    ! These are dimensioned (ilg,lev)
    real, dimension(ilg_loc,cfg%lev) :: shtjl

    ! These are dimensioned (ilg,ilev+1)
    real, dimension(ilg_loc,cfg%lev) :: tfrowl

    ! These are dimensioned (ilg,ilev+2)
    real, dimension(ilg_loc,cfg%ilev+2) :: fsauroll
    real, dimension(ilg_loc,cfg%ilev+2) :: fsadroll
    real, dimension(ilg_loc,cfg%ilev+2) :: fscdroll
    real, dimension(ilg_loc,cfg%ilev+2) :: flauroll
    real, dimension(ilg_loc,cfg%ilev+2) :: fladroll
    real, dimension(ilg_loc,cfg%ilev+2) :: fscuroll
    real, dimension(ilg_loc,cfg%ilev+2) :: flcuroll
    real, dimension(ilg_loc,cfg%ilev+2) :: flcdroll

    ! These are dimensioned (ilg,nbs)
    real, dimension(ilg_loc,nbs) :: fsdbroll
    real, dimension(ilg_loc,nbs) :: fsfbroll
    real, dimension(ilg_loc,nbs) :: csdbroll
    real, dimension(ilg_loc,nbs) :: csfbroll
    real, dimension(ilg_loc,nbs) :: fssbroll
    real, dimension(ilg_loc,nbs) :: fsscbroll
    real, dimension(ilg_loc,nbs) :: wrkaroll
    real, dimension(ilg_loc,nbs) :: wrkbroll
    real, dimension(ilg_loc,nbs) :: salbroll
    real, dimension(ilg_loc,nbs) :: csalroll

    ! These are dimensioned (ilg,im)
    real, dimension(ilg_loc,cfg%im) :: fsgrotl
    real, dimension(ilg_loc,cfg%im) :: fsdrotl
    real, dimension(ilg_loc,cfg%im) :: fsfrotl
    real, dimension(ilg_loc,cfg%im) :: fsvrotl
    real, dimension(ilg_loc,cfg%im) :: fsirotl
    real, dimension(ilg_loc,cfg%im) :: fdlrotl
    real, dimension(ilg_loc,cfg%im) :: flgrotl
    real, dimension(ilg_loc,cfg%im) :: fdlcrotl
    real, dimension(ilg_loc,cfg%im) :: clbrotl
    real, dimension(ilg_loc,cfg%im) :: csbrotl
    real, dimension(ilg_loc,cfg%im) :: csdrotl
    real, dimension(ilg_loc,cfg%im) :: fsdbrotl
    real, dimension(ilg_loc,cfg%im) :: csfrotl
    real, dimension(ilg_loc,cfg%im) :: fsfbrotl
    real, dimension(ilg_loc,cfg%im) :: csdbrotl
    real, dimension(ilg_loc,cfg%im) :: csfbrotl
    real, dimension(ilg_loc,cfg%im) :: fssbrotl
    real, dimension(ilg_loc,cfg%im) :: fsscbrotl
    real, dimension(ilg_loc,cfg%im) :: gtrotl
    real, dimension(ilg_loc,cfg%im) :: farerotl

    ! These are dimensioned (ilg,max_sam).  Very important note:  They should be integer but they are not!!
    real, dimension(ilg_loc,cfg%max_sam) :: colnum_swl
    real, dimension(ilg_loc,cfg%max_sam) :: colnum_lwl
    real, dimension(ilg_loc,cfg%max_sam) :: colnuml

    ! these are sized (ilg,4)
    integer, dimension(ilg_loc,4) :: iseedrowl

    ! these are sized (ilg)
    integer, dimension(ilg_loc) :: ncldyl

    real :: ptoit ! Uppermost pressure in domain [pa]

    integer :: isvaodl

    real, dimension(cfg%ilev) :: temp_profile

    integer :: lev1
    common /itoplw/ lev1

    il1 = 1
    il2 = 1

    lcsw = .true.
    lclw = .true.

    do il = cfg%il1, cfg%il2
      ! Sigh, first thing is to assign the input data for this column

      solar_c  = tsi(il)

      pressgl(ilg_loc)  = pressg(il)
      gtrowl(ilg_loc)   = gtrow(il)
      oztopl(ilg_loc)   = oztop(il)
      cszrowl(ilg_loc)  = cszrow(il)
      vtaurowl(ilg_loc) = vtaurow(il)
      troprowl(ilg_loc) = troprow(il)
      emisrowl(ilg_loc) = emisrow(il)
      cldtroll(ilg_loc) = cldtrol(il)
      ncldyl(ilg_loc)   = ncldy(il)

      aerinl(ilg_loc,:,:)     = aerin(il,:,:)
      sw_ext_sal(ilg_loc,:,:) = sw_ext_sa(il,:,:)
      sw_ssa_sal(ilg_loc,:,:) = sw_ssa_sa(il,:,:)
      sw_g_sal(ilg_loc,:,:)   = sw_g_sa(il,:,:)
      lw_abs_sal(ilg_loc,:,:) = lw_abs_sa(il,:,:)
      rel_subl(ilg_loc,:,:)   = rel_sub(il,:,:)
      rei_subl(ilg_loc,:,:)   = rei_sub(il,:,:)
      clw_subl(ilg_loc,:,:)   = clw_sub(il,:,:)
      cic_subl(ilg_loc,:,:)   = cic_sub(il,:,:)
      salbrotl(ilg_loc,:,:)   = salbrot(il,:,:)
      csalrotl(ilg_loc,:,:)   = csalrot(il,:,:)

      emisrotl(ilg_loc,:)   = emisrot(il,:)
      shjl(ilg_loc,:)       = shj(il,:)
      shtjl(ilg_loc,:)      = shtj(il,:)
      dzl(ilg_loc,:)        = dz(il,:)
      unotndl(ilg_loc,:)    = unotnd(il,:)
      ozphsl(ilg_loc,:)     = ozphs(il,:)
      qcl(ilg_loc,:)        = qc(il,:)
      co2roxl(ilg_loc,:)    = co2rox(il,:)
      ch4roxl(ilg_loc,:)    = ch4rox(il,:)
      n2oroxl(ilg_loc,:)    = n2orox(il,:)
      f11roxl(ilg_loc,:)    = f11rox(il,:)
      f12roxl(ilg_loc,:)    = f12rox(il,:)
      f113roxl(ilg_loc,:)   = 0.0 !f113rox(il,:)
      f114roxl(ilg_loc,:)   = 0.0 !f114rox(il,:)
      ccldl(ilg_loc,:)      = ccld(il,:)
      rhcl(ilg_loc,:)       = rhc(il,:)
      anul(ilg_loc,:)       = anu(il,:)
      etal(ilg_loc,:)       = eta(il,:)
      tfrowl(ilg_loc,:)     = tfrow(il,:)
      gtrotl(ilg_loc,:)     = gtrot(il,:)
      farerotl(ilg_loc,:)   = farerot(il,:)
      colnum_swl(ilg_loc,:) = colnum_sw(il,:)
      colnum_lwl(ilg_loc,:) = colnum_lw(il,:)
      colnuml(ilg_loc,:)    = colnum(il,:)
      iseedrowl(ilg_loc,:)  = iseedrow(il,:)
      wrkaroll(ilg_loc,:)   = wrkarol(il,:)
      wrkbroll(ilg_loc,:)   = wrkbrol(il,:)
      salbroll(ilg_loc,:)   = salbrol(il,:)
      csalroll(ilg_loc,:)   = csalrol(il,:)

      ! Determine the lev1 for each columns
      ! Note this differs a bit from canam since there it is determined for
      ! the global vertical grid once.

      ptoit = pressgl(1)*shtj(1,1)
      temp_profile = shj(1,:)
      call toplw(temp_profile,ptoit,cfg%ilev)

      ! Evaluate the air mass path for a model layer (pressure thickness).
      do l = 1, cfg%ilev
         delpl(ilg_loc, l) = 0.0102 * pressg(il) * (shtj(il, l+1) - shtj(il, l))
      end do
      !

      ! compute the solar only
      lcsw         = .true.
      lclw         = .false.
      lrefract     = .false. ! Don't account for atmospheric refraction
      l_zero_lwsrc = .false. ! Don't zero out thermal sources

      vstau = 0.0
      vsssa = 0.0
      vsg   = 0.0
      vsabs = 0.0
      if (cfg%explvol) then
         call calc_strat_aerosol_optics(vstau, vsssa, vsg, vsabs, shtjl, dzl, pressgl, &
                                        vtaurowl, troprowl,                            &
                                        sw_ext_sal, sw_ssa_sal, sw_g_sal, lw_abs_sal,  &
                                        cfg%ivtau, il1, il2, ilg_loc, cfg%ilev, cfg%lev)
      end if
     !
     ! Evaluate the aerosols optical properties for radiative transfer
      isvaodl = 0
      call aerosols_optics(aerinl, exta055, exta, exoma, exomga, fa, absa, &
                           rhcl, delpl, cfg%pam, isvaodl, cfg%idimr, &
                           il1, il2, ilg_loc, cfg%ilev)
      ea55roll(:, :) = exta055(:, :)

      call raddriv(hrsrowl, hrlrowl, hrscrowl, hrlcrowl,                        & ! Output
                   hrsh2orowl, hrso3rowl, hrsco2rowl, hrso2rowl, hrsch4rowl,    &
                   hrlh2orowl, hrlo3rowl, hrlco2rowl, hrlch4rowl,hrln2orowl,    &
                   fsauroll,fsadroll,flauroll,fladroll,                         &
                   fscuroll,fscdroll,flcuroll,flcdroll,                         &
                   fsgroll, fsdroll, fsfroll, fsvroll, fsiroll,                 &
                   fdlroll, flgroll, fdlcroll, csbroll, clbroll,                &
                   fsrroll, fsrcroll, olrroll, olrcroll,                        &
                   parroll, csdroll, csfroll, fsloroll,                         &
                   fsamroll, flamroll, fsoroll,                                 &
                   fsdbroll, fsfbroll, csdbroll, csfbroll, fssbroll,            &
                   fsscbroll,wrkaroll,wrkbroll,                                 &
                   fsgrotl, fsdrotl, fsfrotl, fsvrotl, fsirotl,                 &
                   fdlrotl, flgrotl, fdlcrotl, csbrotl, clbrotl,                &
                   csdrotl, csfrotl, fsdbrotl, fsfbrotl,                        &
                   csdbrotl, csfbrotl, fssbrotl, fsscbrotl, tbndroll,           &
                   shtjl, tfrowl, shjl, delpl, dzl, unotndl, ozphsl,            & ! Input
                   qcl, co2roxl, ch4roxl, n2oroxl,                              &
                   f11roxl, f12roxl, f113roxl, f114roxl,                        &
                   ccldl, anul, etal, cfg%mam,                                  &
                   salbroll, csalroll, pressgl, gtrowl, oztopl, cszrowl,        &
                   solv, vstau, vsssa, vsg, vsabs,                              &
                   exta, exoma, exomga, fa, absa,                               & ! input
                   emisrowl, cldtroll,                                          &
                   rel_subl, rei_subl, clw_subl, cic_subl, ncldyl,              &
                   salbrotl, csalrotl, emisrotl, gtrotl, farerotl,              &
                   colnum_swl, colnum_lwl, colnuml, cfg%max_sam, iseedrowl,     &
                   lcsw, lclw, il1, il2, ilg_loc, cfg%ilev, cfg%lev, lev1,      &
                   cfg%nxloc, cfg%im, cldwatmin, cfg%ivers, jlat, kount,        &
                   nbl, nbs, rrsq, solar_c, pi,                                 &
                   cfg%mcica, cfg%radforce, cfg%rad_flux_profs, cfg%iactive_rt, &
                   cfg%itilerad, lrefract, l_zero_lwsrc, cfg%rad_scheme,        &
                   cfg%rad_flux_nstrm, cfg%switch_rt_column_sample)

      ! Now accumulate the appropriate output
      fsadrol(il,:) = fsadroll(1,:)
      fsaurol(il,:) = fsauroll(1,:)

      ! Compute the thermal but only with the solar source
      lcsw         = .true.
      lclw         = .true.
      lrefract     = .false. ! don't account for atmospheric refraction
      l_zero_lwsrc = .true. ! zero out thermal sources

      ! Adjust the surface emissivity to be 1-albedo.  tTis is not the way we run the
      ! model CanAM but it is consistent with the solar calculation.

      emisrowl = r_one-salbroll(1,1)
      emisrotl = r_one-salbroll(1,1)

      call raddriv(hrsrowl, hrlrowl, hrscrowl, hrlcrowl,                        & ! Output
                   hrsh2orowl, hrso3rowl, hrsco2rowl, hrso2rowl, hrsch4rowl,    &
                   hrlh2orowl, hrlo3rowl, hrlco2rowl, hrlch4rowl,hrln2orowl,    &
                   fsauroll,fsadroll,flauroll,fladroll,                         &
                   fscuroll,fscdroll,flcuroll,flcdroll,                         &
                   fsgroll, fsdroll, fsfroll, fsvroll, fsiroll,                 &
                   fdlroll, flgroll, fdlcroll, csbroll, clbroll,                &
                   fsrroll, fsrcroll, olrroll, olrcroll,                        &
                   parroll, csdroll, csfroll, fsloroll,                         &
                   fsamroll, flamroll, fsoroll,                                 &
                   fsdbroll, fsfbroll, csdbroll, csfbroll, fssbroll,            &
                   fsscbroll,wrkaroll,wrkbroll,                                 &
                   fsgrotl, fsdrotl, fsfrotl, fsvrotl, fsirotl,                 &
                   fdlrotl, flgrotl, fdlcrotl, csbrotl, clbrotl,                &
                   csdrotl, csfrotl, fsdbrotl, fsfbrotl,                        &
                   csdbrotl, csfbrotl, fssbrotl, fsscbrotl, tbndroll,           &
                   shtjl, tfrowl, shjl, delpl, dzl, unotndl, ozphsl,            & ! Input
                   qcl, co2roxl, ch4roxl, n2oroxl,                              &
                   f11roxl, f12roxl, f113roxl, f114roxl,                        &
                   ccldl, anul, etal, cfg%mam,                                 &
                   salbroll, csalroll, pressgl, gtrowl, oztopl, cszrowl,        &
                   solv, vstau, vsssa, vsg, vsabs,                              &
                   exta, exoma, exomga, fa, absa,                               & ! input
                   emisrowl, cldtroll,                                          &
                   rel_subl, rei_subl, clw_subl, cic_subl, ncldyl,              &
                   salbrotl, csalrotl, emisrotl, gtrotl, farerotl,              &
                   colnum_swl, colnum_lwl, colnuml, cfg%max_sam, iseedrowl,     &
                   lcsw, lclw, il1, il2, ilg_loc, cfg%ilev, cfg%lev, lev1,      &
                   cfg%nxloc, cfg%im, cldwatmin, cfg%ivers, jlat, kount,        &
                   nbl, nbs, rrsq, solar_c, pi,                                 &
                   cfg%mcica, cfg%radforce, cfg%rad_flux_profs, cfg%iactive_rt, &
                   cfg%itilerad, lrefract, l_zero_lwsrc, cfg%rad_scheme,        &
                   cfg%rad_flux_nstrm, cfg%switch_rt_column_sample)

      ! Now accumulate the appropriate output
      fsadrol(il,:) = fsadrol(il,:) + fladroll(1,:)
      fsaurol(il,:) = fsaurol(il,:) + flauroll(1,:)

      ! Compute the thermal without any solar (done by making cszrowl = 0.0)
      lcsw        = .true.
      lclw        = .true.
      lrefract    = .false. ! Don't account for atmospheric refraction
      l_zero_lwsrc = .false. ! Don't zero out thermal sources

      cszrowl(ilg_loc)    = r_zero
      emisrowl(ilg_loc)   = emisrow(il)
      emisrotl(ilg_loc,:) = emisrot(il,:)

      call raddriv(hrsrowl, hrlrowl, hrscrowl, hrlcrowl,                        & ! Output
                   hrsh2orowl, hrso3rowl, hrsco2rowl, hrso2rowl, hrsch4rowl,    &
                   hrlh2orowl, hrlo3rowl, hrlco2rowl, hrlch4rowl,hrln2orowl,    &
                   fsauroll,fsadroll,flauroll,fladroll,                         &
                   fscuroll,fscdroll,flcuroll,flcdroll,                         &
                   fsgroll, fsdroll, fsfroll, fsvroll, fsiroll,                 &
                   fdlroll, flgroll, fdlcroll, csbroll, clbroll,                &
                   fsrroll, fsrcroll, olrroll, olrcroll,                        &
                   parroll, csdroll, csfroll, fsloroll,                         &
                   fsamroll, flamroll, fsoroll,                                 &
                   fsdbroll, fsfbroll, csdbroll, csfbroll, fssbroll,            &
                   fsscbroll,wrkaroll,wrkbroll,                                 &
                   fsgrotl, fsdrotl, fsfrotl, fsvrotl, fsirotl,                 &
                   fdlrotl, flgrotl, fdlcrotl, csbrotl, clbrotl,                &
                   csdrotl, csfrotl, fsdbrotl, fsfbrotl,                        &
                   csdbrotl, csfbrotl, fssbrotl, fsscbrotl, tbndroll,           &
                   shtjl, tfrowl, shjl, delpl, dzl, unotndl, ozphsl,            & ! input
                   qcl, co2roxl, ch4roxl, n2oroxl,                              &
                   f11roxl, f12roxl, f113roxl, f114roxl,                        &
                   ccldl, anul, etal, cfg%mam,                                 &
                   salbroll, csalroll, pressgl, gtrowl, oztopl, cszrowl,        &
                   solv, vstau, vsssa, vsg, vsabs,                              &
                   exta, exoma, exomga, fa, absa,                               & ! input
                   emisrowl, cldtroll,                                          &
                   rel_subl, rei_subl, clw_subl, cic_subl, ncldyl,              &
                   salbrotl, csalrotl, emisrotl, gtrotl, farerotl,              &
                   colnum_swl, colnum_lwl, colnuml, cfg%max_sam, iseedrowl,     &
                   lcsw, lclw, il1, il2, ilg_loc, cfg%ilev, cfg%lev, lev1,      &
                   cfg%nxloc, cfg%im, cldwatmin, cfg%ivers, jlat, kount,        &
                   nbl, nbs, rrsq, solar_c, pi,                                 &
                   cfg%mcica, cfg%radforce, cfg%rad_flux_profs, cfg%iactive_rt, &
                   cfg%itilerad, lrefract, l_zero_lwsrc, cfg%rad_scheme,        &
                   cfg%rad_flux_nstrm, cfg%switch_rt_column_sample)

      ! Now accumulate the appropriate output
      fladrol(il,:) = fladroll(1,:)
      flaurol(il,:) = flauroll(1,:)
      hrlrow(il,:)  = hrlrowl(1,:)
    end do ! il

    return
  end subroutine rt_rfmip

  subroutine rt_full_gcm(cfg) ! Input

    ! Call radiative transfer calculations nearly identical to how it is done
    ! in  CanAM.  This is a more realistic way to test the code.

    use parameters_mod, only : maxlen_char, &
                               nbs,         &
                               nbl,         &
                               cldwatmin,   &
                               r_zero,      &
                               r_one,       &
                               pi

    use arrays_mod

    use read_config_file_mod, only : cfg_values

    use sdet_mod, only : rrsq

    implicit none

    ! input
    type(cfg_values), intent(in) :: cfg !< Configuration

    ! local
    logical :: lcsw ! Switch to perform solar radiative transfer calculation
    logical :: lclw ! Switch to perform thermal radiative transfer calculation
    logical :: lrefract ! Switch to account for refraction of the solar beam (.true. is yes, .false. is no)
    logical :: l_zero_lwsrc ! Switch to zero out thermal sources (.true. is yes, .false. is no).  used for offline calculations.
    integer :: nstrm  ! Switch for 2- or 4-stream radiative transfer formulation (0=pre 4-stream) \f$[unitless]\f$

    integer :: il ! Counter for columns
    integer :: l   ! Counter for levels

    real :: solar_c ! "solar constant", aka the total solar irradiance

    real :: ptoit ! Uppermost pressure in domain [pa]

    real, dimension(cfg%ilg,cfg%ilev)     :: delp   !< Air mass path for a model layer (Pressure thickness/grav) \f$[m]\f$

    real, dimension(cfg%ilg,cfg%ilev)     :: exta055!< Aerosol extinction optical thickness \f$[1]\f$
    real, dimension(cfg%ilg,cfg%ilev,nbs) :: exta   !< Aerosol shortwave extinction optical depth
    real, dimension(cfg%ilg,cfg%ilev,nbs) :: exoma  !< Aerosol optical depth times SSA
    real, dimension(cfg%ilg,cfg%ilev,nbs) :: exomga !< Aerosol optical depth times asymmetry factor
    real, dimension(cfg%ilg,cfg%ilev,nbs) :: fa     !<
    real, dimension(cfg%ilg,cfg%ilev,nbl) :: absa !< stratospheric aerosol absorption coefficient
  !
    real, dimension(cfg%ilg,cfg%ilev,nbs) :: vstau !< solar stratospheric aerosol optical depth \f$[1]\f$
    real, dimension(cfg%ilg,cfg%ilev,nbs) :: vsssa !< solar stratospheric aerosol single scattering albedo \f$[1]\f$
    real, dimension(cfg%ilg,cfg%ilev,nbs) :: vsg   !< solar stratospheric aerosol asymmetry factor \f$[1]\f$
    real, dimension(cfg%ilg,cfg%ilev,nbl) :: vsabs !< thermal stratospheric aerosol absorptance \f$[m^2/gram]\f$

    real, dimension(cfg%ilev) :: temp_profile

    integer :: lev1
    common /itoplw/ lev1

    ! Determine if solar and thermal radiative transfer should be done
    if (any(cszrow > r_zero)) then
      lcsw       = .true.
    else
      lcsw       = .false.
    end if
    lclw         = .true.
    lrefract     = .true.
    l_zero_lwsrc = .false.

    ! Determine lev1 (upper level for rt calculations)
    ptoit = pressg(1)*shtj(1,1)
    temp_profile = shj(1,:)
    call toplw(temp_profile,ptoit,cfg%ilev)

    do l = 1, cfg%ilev
       do il = cfg%il1, cfg%ilg
          delp(il, l) =  0.0102 * pressg(il) * (shtj(il, l+1) - shtj(il, l))
       end do
    end do

    ! Set the solar constant in w/m^2
    solar_c = 1360.747

    vstau = 0.0
    vsssa = 0.0
    vsg   = 0.0
    vsabs = 0.0
    if (cfg%explvol) then
       call calc_strat_aerosol_optics(vstau, vsssa, vsg, vsabs, shtj, dz, pressg, &
                                      vtaurow, troprow,                           &
                                      sw_ext_sa, sw_ssa_sa, sw_g_sa, lw_abs_sa,   &
                                      cfg%ivtau, cfg%il1, cfg%ilg, cfg%ilg, cfg%ilev, cfg%lev)
    end if
    !
    ! Evaluate the aerosols optical properties for radiative transfer
    call aerosols_optics(aerin, exta055, exta, exoma, exomga, fa, absa,        &
                         rhc, delp, cfg%pam, cfg%isvaod, cfg%idimr,            &
                         cfg%il1, cfg%ilg, cfg%ilg, cfg%ilev,                  &
                         exb1rol, exb2rol, exb3rol, exb4rol, exb5rol, exbtrol, &
                         odb1rol, odb2rol, odb3rol, odb4rol, odb5rol, odbtrol, &
                         ofb1rol, ofb2rol, ofb3rol, ofb4rol, ofb5rol, ofbtrol, &
                         abb1rol, abb2rol, abb3rol, abb4rol, abb5rol, abbtrol, &
                         exs1rol, exs2rol, exs3rol, exs4rol, exs5rol, exstrol, &
                         ods1rol, ods2rol, ods3rol, ods4rol, ods5rol, odstrol, &
                         ofs1rol, ofs2rol, ofs3rol, ofs4rol, ofs5rol, ofstrol, &
                         abs1rol, abs2rol, abs3rol, abs4rol, abs5rol, abstrol)
    ea55rol(:, :) = exta055(:, :)

    call raddriv(hrsrow, hrlrow, hrscrow, hrlcrow,                            & ! Output
                 hrsh2orow, hrso3row, hrsco2row, hrso2row, hrsch4row,         &
                 hrlh2orow, hrlo3row, hrlco2row, hrlch4row,hrln2orow,         &
                 fsaurol,fsadrol,flaurol,fladrol,                             &
                 fscurol,fscdrol,flcurol,flcdrol,                             &
                 fsgrol, fsdrol, fsfrol, fsvrol, fsirol,                      &
                 fdlrol, flgrol, fdlcrol, csbrol, clbrol,                     &
                 fsrrol, fsrcrol, olrrol, olrcrol,                            &
                 parrol, csdrol, csfrol, fslorol,                             &
                 fsamrol, flamrol, fsorol,                                    &
                 fsdbrol, fsfbrol, csdbrol, csfbrol, fssbrol,                 &
                 fsscbrol,wrkarol,wrkbrol,                                    &
                 fsgrot, fsdrot, fsfrot, fsvrot, fsirot,                      &
                 fdlrot, flgrot, fdlcrot, csbrot, clbrot,                     &
                 csdrot, csfrot, fsdbrot, fsfbrot,                            &
                 csdbrot, csfbrot, fssbrot, fsscbrot, tbndrol,                &
                 shtj, tfrow, shj, delp, dz, unotnd, ozphs,                   & ! Input
                 qc, co2rox, ch4rox, n2orox,                                  &
                 f11rox, f12rox, f113rox, f114rox,                            &
                 ccld, anu, eta, cfg%mam,                                     &
                 salbrol, csalrol, pressg, gtrow, oztop, cszrow,              &
                 solv, vstau, vsssa, vsg, vsabs,                              &
                 exta, exoma, exomga, fa, absa,                               & ! input
                 emisrow, cldtrol,                                            &
                 rel_sub, rei_sub, clw_sub, cic_sub, ncldy,                   &
                 salbrot, csalrot, emisrot, gtrot, farerot,                   &
                 colnum_sw, colnum_lw, colnum, cfg%max_sam, iseedrow,         &
                 lcsw, lclw, cfg%il1, cfg%ilg, cfg%ilg, cfg%ilev, cfg%lev,    &
                 lev1, cfg%nxloc, cfg%im, cldwatmin, cfg%ivers, jlat, kount,  &
                 nbl, nbs, rrsq, solar_c, pi,                                 &
                 cfg%mcica, cfg%radforce, cfg%rad_flux_profs, cfg%iactive_rt, &
                 cfg%itilerad, lrefract, l_zero_lwsrc, cfg%rad_scheme,        &
                 cfg%rad_flux_nstrm, cfg%switch_rt_column_sample)

       return
     end subroutine rt_full_gcm

end module rad_tran_calc_mod
