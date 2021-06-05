!>\file
!>\brief Call routines to perform the radiative transfer calculations.  This can
!! be slightly different depending on the application.
!!
!! @author Jason Cole
!

module rad_tran_calc_mod
  implicit none
  
  private rt_rfmip
  
contains
  
  subroutine rad_tran_calc(cfg) ! input
    
    use parameters_mod, only : maxlen_char
    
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
                               r_one
    use arrays_mod
    
    use read_config_file_mod, only : cfg_values
    
    implicit none
    
    ! input
    type(cfg_values), intent(in) :: cfg !< Configuration

    ! local
    integer, parameter :: ilg_loc = 1 
    
    integer :: il ! Counter for columns
    integer :: il1 ! Start column
    integer :: il2 ! Stop column 

    logical :: lcsw ! Switch to perform solar radiative transfer calculation
    logical :: lclw ! Switch to perform thermal radiative transfer calculation
    logical :: lrefract ! Switch to account for refraction of the solar beam (.true. is yes, .false. is no)
    logical :: l_zero_lwsrc ! Switch to zero out thermal sources (.true. is yes, .false. is no).  used for offline calculations.
    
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
    
    real, dimension(ilg_loc) :: exb1roll
    real, dimension(ilg_loc) :: exb2roll
    real, dimension(ilg_loc) :: exb3roll
    real, dimension(ilg_loc) :: exb4roll
    real, dimension(ilg_loc) :: exb5roll
    real, dimension(ilg_loc) :: exbtroll
    real, dimension(ilg_loc) :: odb1roll
    real, dimension(ilg_loc) :: odb2roll
    real, dimension(ilg_loc) :: odb3roll
    real, dimension(ilg_loc) :: odb4roll
    real, dimension(ilg_loc) :: odb5roll
    real, dimension(ilg_loc) :: odbtroll
    real, dimension(ilg_loc) :: odbvroll
    real, dimension(ilg_loc) :: ofb1roll
    real, dimension(ilg_loc) :: ofb2roll
    real, dimension(ilg_loc) :: ofb3roll
    real, dimension(ilg_loc) :: ofb4roll
    real, dimension(ilg_loc) :: ofb5roll
    real, dimension(ilg_loc) :: ofbtroll
    real, dimension(ilg_loc) :: abb1roll
    real, dimension(ilg_loc) :: abb2roll
    real, dimension(ilg_loc) :: abb3roll
    real, dimension(ilg_loc) :: abb4roll
    real, dimension(ilg_loc) :: abb5roll
    real, dimension(ilg_loc) :: abbtroll
    real, dimension(ilg_loc) :: exs1roll
    real, dimension(ilg_loc) :: exs2roll
    real, dimension(ilg_loc) :: exs3roll
    real, dimension(ilg_loc) :: exs4roll
    real, dimension(ilg_loc) :: exstroll
    real, dimension(ilg_loc) :: exs5roll
    real, dimension(ilg_loc) :: ods1roll
    real, dimension(ilg_loc) :: ods2roll
    real, dimension(ilg_loc) :: ods3roll
    real, dimension(ilg_loc) :: ods4roll
    real, dimension(ilg_loc) :: ods5roll
    real, dimension(ilg_loc) :: odstroll
    real, dimension(ilg_loc) :: odsvroll
    real, dimension(ilg_loc) :: ofs1roll
    real, dimension(ilg_loc) :: ofs2roll
    real, dimension(ilg_loc) :: ofs3roll
    real, dimension(ilg_loc) :: ofs4roll
    real, dimension(ilg_loc) :: ofstroll
    real, dimension(ilg_loc) :: ofs5roll
    real, dimension(ilg_loc) :: abs1roll
    real, dimension(ilg_loc) :: abs2roll
    real, dimension(ilg_loc) :: abs3roll
    real, dimension(ilg_loc) :: abs4roll
    real, dimension(ilg_loc) :: abs5roll
    real, dimension(ilg_loc) :: abstroll
    
    real, dimension(ilg_loc) :: pressgl
    real, dimension(ilg_loc) :: gtrowl
    real, dimension(ilg_loc) :: oztopl
    real, dimension(ilg_loc) :: cszrowl
    real, dimension(ilg_loc) :: vtaurowl
    real, dimension(ilg_loc) :: troprowl
    real, dimension(ilg_loc) :: emisrowl
    real, dimension(ilg_loc) :: cldtroll
    real, dimension(ilg_loc) :: radjl

    ! Real arrays of rank 3 used for raddriv call
    ! these are dimensioned (ilg,ilev,idimr)
    real, dimension(ilg_loc,cfg%ilev,cfg%idimr) :: aerinl

    ! These are dimensioned (ilgz,ilev,nbs)
    real, dimension(ilg_loc,cfg%ilev,nbs) :: sw_ext_sal
    real, dimension(ilg_loc,cfg%ilev,nbs) :: sw_ssa_sal
    real, dimension(ilg_loc,cfg%ilev,nbs) :: sw_g_sal
    
    ! These are dimensioned (ilgz,ilev,nbl)
    real, dimension(ilg_loc,cfg%ilev,nbl) :: lw_abs_sal
    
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
    real, dimension(ilg_loc,cfg%ilev) :: dshjl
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
    real, dimension(ilg_loc,cfg%ilev) :: wcdwl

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
    real, dimension(ilg_loc,cfg%im) :: parrotl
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

    ! these are sized (ilg,4)
    integer, dimension(ilg_loc,4) :: iseedrowl
    
    ! these are sized (ilg)
    integer, dimension(ilg_loc) :: ncldyl
    
    real :: ptoit ! Uppermost pressure in domain [pa]
    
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
      radjl(ilg_loc)    = radj(il)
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
      dshjl(ilg_loc,:)      = dshj(il,:)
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
      wcdwl(ilg_loc,:)      = wcdw(il,:)
      tfrowl(ilg_loc,:)     = tfrow(il,:)
      gtrotl(ilg_loc,:)     = gtrot(il,:)
      farerotl(ilg_loc,:)   = farerot(il,:)
      colnum_swl(ilg_loc,:) = colnum_sw(il,:)
      colnum_lwl(ilg_loc,:) = colnum_lw(il,:)
      iseedrowl(ilg_loc,:)  = iseedrow(il,:)
      wrkaroll(ilg_loc,:)   = wrkarol(il,:)
      wrkbroll(ilg_loc,:)   = wrkbrol(il,:)
      salbroll(ilg_loc,:)   = salbrol(il,:)
      csalroll(ilg_loc,:)   = csalrol(il,:)
          
      ! Determine the lev1 for each columns
      ! Note this differs a bit from canam since there it is determined for 
      ! the global vertical grid once.
      
      ptoit = pressgl(1)*shtj(1,1)
      call toplw(shtj(1,:),ptoit,cfg%ilev)

      ! compute the solar only
      lcsw         = .true.
      lclw         = .false.
      lrefract     = .false. ! Don't account for atmospheric refraction
      l_zero_lwsrc = .false. ! Don't zero out thermal sources
      
      call raddriv10(hrsrowl, hrlrowl, hrscrowl, hrlcrowl,                                & ! Output
                     hrsh2orowl, hrso3rowl, hrsco2rowl, hrso2rowl, hrsch4rowl,            &
                     hrlh2orowl, hrlo3rowl, hrlco2rowl, hrlch4rowl,hrln2orowl,            &
                     fsauroll,fsadroll,flauroll,fladroll,                                 &
                     fscuroll,fscdroll,flcuroll,flcdroll,                                 &
                     fsgroll, fsdroll, fsfroll, fsvroll, fsiroll,                         &
                     fdlroll, flgroll, fdlcroll, csbroll, clbroll,                        &
                     fsrroll, fsrcroll, olrroll, olrcroll,                                &
                     parroll, csdroll, csfroll, fsloroll,                                 &
                     fsamroll, flamroll, fsoroll,                                         &
                     fsdbroll, fsfbroll, csdbroll, csfbroll, fssbroll,                    &
                     fsscbroll,wrkaroll,wrkbroll,                                         &
                     fsgrotl, fsdrotl, fsfrotl, fsvrotl, fsirotl,                         &
                     fdlrotl, flgrotl, fdlcrotl, csbrotl, clbrotl,                        &
                     parrotl, csdrotl, csfrotl,                                           &
                     fsdbrotl, fsfbrotl, csdbrotl, csfbrotl, fssbrotl,                    &
                     fsscbrotl,tbndroll,ea55roll,                                         &
                     shtjl, tfrowl, shjl, dshjl, dzl, unotndl, ozphsl,                    & ! Input
                     qcl, co2roxl, ch4roxl, n2oroxl,                                      &
                     f11roxl, f12roxl, f113roxl, f114roxl,                                &
                     ccldl, rhcl, anul, etal, aerinl, cfg%idimr, cfg%ipam,                &
                     exb1roll,exb2roll,exb3roll,exb4roll,exb5roll,exbtroll,               & ! Diagnostic output
                     odb1roll,odb2roll,odb3roll,odb4roll,odb5roll,odbtroll,odbvroll,      &
                     ofb1roll,ofb2roll,ofb3roll,ofb4roll,ofb5roll,ofbtroll,               &
                     abb1roll,abb2roll,abb3roll,abb4roll,abb5roll,abbtroll,               &
                     exs1roll,exs2roll,exs3roll,exs4roll,exs5roll,exstroll,               &
                     ods1roll,ods2roll,ods3roll,ods4roll,ods5roll,odstroll,odsvroll,      &
                     ofs1roll,ofs2roll,ofs3roll,ofs4roll,ofs5roll,ofstroll,               &
                     abs1roll,abs2roll,abs3roll,abs4roll,abs5roll,abstroll,               &
                     cfg%isvaod,cfg%imam,                                                 &  ! Back to input
                     salbroll, csalroll, pressgl, gtrowl, oztopl, cszrowl,                &
                     solv, cfg%iexplvol, cfg%ivtau, vtaurowl, troprowl,                   &
                     sw_ext_sal, sw_ssa_sal, sw_g_sal, lw_abs_sal,                        &
                     emisrowl, cldtroll, radjl, wcdwl,                                    &
                     rel_subl, rei_subl, clw_subl, cic_subl, ncldyl,                      &
                     salbrotl, csalrotl, emisrotl, gtrotl, farerotl,                      &
                     colnum_swl, colnum_lwl, cfg%max_sam, iseedrowl,                      &
                     lcsw, lclw, il1, il2, ilg_loc, cfg%ilev, cfg%lev, cfg%nxloc, cfg%im, &
                     solar_c, cldwatmin, cfg%ivers, jlat, kount,                          &
                     cfg%mcica, cfg%iradforce, cfg%irad_flux_profs, cfg%iactive_rt,       &
                     cfg%itilerad, lrefract, l_zero_lwsrc                                 )
           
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
      
      call raddriv10(hrsrowl, hrlrowl, hrscrowl, hrlcrowl,                                & ! Output
                     hrsh2orowl, hrso3rowl, hrsco2rowl, hrso2rowl, hrsch4rowl,            &
                     hrlh2orowl, hrlo3rowl, hrlco2rowl, hrlch4rowl,hrln2orowl,            &
                     fsauroll,fsadroll,flauroll,fladroll,                                 &
                     fscuroll,fscdroll,flcuroll,flcdroll,                                 &
                     fsgroll, fsdroll, fsfroll, fsvroll, fsiroll,                         &
                     fdlroll, flgroll, fdlcroll, csbroll, clbroll,                        &
                     fsrroll, fsrcroll, olrroll, olrcroll,                                &
                     parroll, csdroll, csfroll, fsloroll,                                 &
                     fsamroll, flamroll, fsoroll,                                         &
                     fsdbroll, fsfbroll, csdbroll, csfbroll, fssbroll,                    &
                     fsscbroll,wrkaroll,wrkbroll,                                         &
                     fsgrotl, fsdrotl, fsfrotl, fsvrotl, fsirotl,                         &
                     fdlrotl, flgrotl, fdlcrotl, csbrotl, clbrotl,                        &
                     parrotl, csdrotl, csfrotl,                                           &
                     fsdbrotl, fsfbrotl, csdbrotl, csfbrotl, fssbrotl,                    &
                     fsscbrotl,tbndroll,ea55roll,                                         &
                     shtjl, tfrowl, shjl, dshjl, dzl, unotndl, ozphsl,                    & ! Input
                     qcl, co2roxl, ch4roxl, n2oroxl,                                      &
                     f11roxl, f12roxl, f113roxl, f114roxl,                                &
                     ccldl, rhcl, anul, etal, aerinl, cfg%idimr, cfg%ipam,                &
                     exb1roll,exb2roll,exb3roll,exb4roll,exb5roll,exbtroll,               & ! Diagnostic output
                     odb1roll,odb2roll,odb3roll,odb4roll,odb5roll,odbtroll,odbvroll,      &
                     ofb1roll,ofb2roll,ofb3roll,ofb4roll,ofb5roll,ofbtroll,               &
                     abb1roll,abb2roll,abb3roll,abb4roll,abb5roll,abbtroll,               &
                     exs1roll,exs2roll,exs3roll,exs4roll,exs5roll,exstroll,               &
                     ods1roll,ods2roll,ods3roll,ods4roll,ods5roll,odstroll,odsvroll,      &
                     ofs1roll,ofs2roll,ofs3roll,ofs4roll,ofs5roll,ofstroll,               &
                     abs1roll,abs2roll,abs3roll,abs4roll,abs5roll,abstroll,               &
                     cfg%isvaod,cfg%imam,                                                 &  ! Back to input
                     salbroll, csalroll, pressgl, gtrowl, oztopl, cszrowl,                &
                     solv, cfg%iexplvol, cfg%ivtau, vtaurowl, troprowl,                   &
                     sw_ext_sal, sw_ssa_sal, sw_g_sal, lw_abs_sal,                        &
                     emisrowl, cldtroll, radjl, wcdwl,                                    &
                     rel_subl, rei_subl, clw_subl, cic_subl, ncldyl,                      &
                     salbrotl, csalrotl, emisrotl, gtrotl, farerotl,                      &
                     colnum_swl, colnum_lwl, cfg%max_sam, iseedrowl,                      &
                     lcsw, lclw, il1, il2, ilg_loc, cfg%ilev, cfg%lev, cfg%nxloc, cfg%im, &
                     solar_c, cldwatmin, cfg%ivers, jlat, kount,                          &
                     cfg%mcica, cfg%iradforce, cfg%irad_flux_profs, cfg%iactive_rt,       &
                     cfg%itilerad, lrefract, l_zero_lwsrc                                 )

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
      
      call raddriv10(hrsrowl, hrlrowl, hrscrowl, hrlcrowl,                                & ! Output
                     hrsh2orowl, hrso3rowl, hrsco2rowl, hrso2rowl, hrsch4rowl,            &
                     hrlh2orowl, hrlo3rowl, hrlco2rowl, hrlch4rowl,hrln2orowl,            &
                     fsauroll,fsadroll,flauroll,fladroll,                                 &
                     fscuroll,fscdroll,flcuroll,flcdroll,                                 &
                     fsgroll, fsdroll, fsfroll, fsvroll, fsiroll,                         &
                     fdlroll, flgroll, fdlcroll, csbroll, clbroll,                        &
                     fsrroll, fsrcroll, olrroll, olrcroll,                                &
                     parroll, csdroll, csfroll, fsloroll,                                 &
                     fsamroll, flamroll, fsoroll,                                         &
                     fsdbroll, fsfbroll, csdbroll, csfbroll, fssbroll,                    &
                     fsscbroll,wrkaroll,wrkbroll,                                         &
                     fsgrotl, fsdrotl, fsfrotl, fsvrotl, fsirotl,                         &
                     fdlrotl, flgrotl, fdlcrotl, csbrotl, clbrotl,                        &
                     parrotl, csdrotl, csfrotl,                                           &
                     fsdbrotl, fsfbrotl, csdbrotl, csfbrotl, fssbrotl,                    &
                     fsscbrotl,tbndroll,ea55roll,                                         &
                     shtjl, tfrowl, shjl, dshjl, dzl, unotndl, ozphsl,                    & ! input
                     qcl, co2roxl, ch4roxl, n2oroxl,                                      &
                     f11roxl, f12roxl, f113roxl, f114roxl,                                &
                     ccldl, rhcl, anul, etal, aerinl, cfg%idimr, cfg%ipam,                &
                     exb1roll,exb2roll,exb3roll,exb4roll,exb5roll,exbtroll,               & ! diagnostic output
                     odb1roll,odb2roll,odb3roll,odb4roll,odb5roll,odbtroll,odbvroll,      &
                     ofb1roll,ofb2roll,ofb3roll,ofb4roll,ofb5roll,ofbtroll,               &
                     abb1roll,abb2roll,abb3roll,abb4roll,abb5roll,abbtroll,               &
                     exs1roll,exs2roll,exs3roll,exs4roll,exs5roll,exstroll,               &
                     ods1roll,ods2roll,ods3roll,ods4roll,ods5roll,odstroll,odsvroll,      &
                     ofs1roll,ofs2roll,ofs3roll,ofs4roll,ofs5roll,ofstroll,               &
                     abs1roll,abs2roll,abs3roll,abs4roll,abs5roll,abstroll,               &
                     cfg%isvaod,cfg%imam,                                                 &  ! back to input
                     salbroll, csalroll, pressgl, gtrowl, oztopl, cszrowl,                &
                     solv, cfg%iexplvol, cfg%ivtau, vtaurowl, troprowl,                   &
                     sw_ext_sal, sw_ssa_sal, sw_g_sal, lw_abs_sal,                        &
                     emisrowl, cldtroll, radjl, wcdwl,                                    &
                     rel_subl, rei_subl, clw_subl, cic_subl, ncldyl,                      &
                     salbrotl, csalrotl, emisrotl, gtrotl, farerotl,                      &
                     colnum_swl, colnum_lwl, cfg%max_sam, iseedrowl,                      &
                     lcsw, lclw, il1, il2, ilg_loc, cfg%ilev, cfg%lev, cfg%nxloc, cfg%im, &
                     solar_c, cldwatmin, cfg%ivers, jlat, kount,                          &
                     cfg%mcica, cfg%iradforce, cfg%irad_flux_profs, cfg%iactive_rt,       &
                     cfg%itilerad, lrefract, l_zero_lwsrc                                 )
      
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
                               r_one

    use arrays_mod
    
    use read_config_file_mod, only : cfg_values
    
    implicit none
    
    ! input
    type(cfg_values), intent(in) :: cfg !< Configuration
    
    ! local
    logical :: lcsw ! Switch to perform solar radiative transfer calculation
    logical :: lclw ! Switch to perform thermal radiative transfer calculation
    logical :: lrefract ! Switch to account for refraction of the solar beam (.true. is yes, .false. is no)
    logical :: l_zero_lwsrc ! Switch to zero out thermal sources (.true. is yes, .false. is no).  used for offline calculations.

    real :: solar_c ! "solar constant", aka the total solar irradiance

    real :: ptoit ! Uppermost pressure in domain [pa]
    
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
    call toplw(shj(1,:),ptoit,cfg%ilev)
    
    ! Set the solar constant in w/m^2
    solar_c = 1360.747
    
    call raddriv10(hrsrow, hrlrow, hrscrow, hrlcrow,                                    & ! Output
                   hrsh2orow, hrso3row, hrsco2row, hrso2row, hrsch4row,                 &
                   hrlh2orow, hrlo3row, hrlco2row, hrlch4row,hrln2orow,                 &
                   fsaurol,fsadrol,flaurol,fladrol,                                     &
                   fscurol,fscdrol,flcurol,flcdrol,                                     &
                   fsgrol, fsdrol, fsfrol, fsvrol, fsirol,                              &
                   fdlrol, flgrol, fdlcrol, csbrol, clbrol,                             &
                   fsrrol, fsrcrol, olrrol, olrcrol,                                    &
                   parrol, csdrol, csfrol, fslorol,                                     &
                   fsamrol, flamrol, fsorol,                                            &
                   fsdbrol, fsfbrol, csdbrol, csfbrol, fssbrol,                         &
                   fsscbrol,wrkarol,wrkbrol,                                            &
                   fsgrot, fsdrot, fsfrot, fsvrot, fsirot,                              &
                   fdlrot, flgrot, fdlcrot, csbrot, clbrot,                             &
                   parrot, csdrot, csfrot,                                              &
                   fsdbrot, fsfbrot, csdbrot, csfbrot, fssbrot,                         &
                   fsscbrot,tbndrol,ea55rol,                                            &
                   shtj, tfrow, shj, dshj, dz, unotnd, ozphs,                           & ! Input
                   qc, co2rox, ch4rox, n2orox,                                          &
                   f11rox, f12rox, f113rox, f114rox,                                    &
                   ccld, rhc, anu, eta, aerin, cfg%idimr, cfg%ipam,                     &
                   exb1rol,exb2rol,exb3rol,exb4rol,exb5rol,exbtrol,                     & ! Diagnostic output
                   odb1rol,odb2rol,odb3rol,odb4rol,odb5rol,odbtrol,odbvrol,             &
                   ofb1rol,ofb2rol,ofb3rol,ofb4rol,ofb5rol,ofbtrol,                     &
                   abb1rol,abb2rol,abb3rol,abb4rol,abb5rol,abbtrol,                     &
                   exs1rol,exs2rol,exs3rol,exs4rol,exs5rol,exstrol,                     &
                   ods1rol,ods2rol,ods3rol,ods4rol,ods5rol,odstrol,odsvrol,             &
                   ofs1rol,ofs2rol,ofs3rol,ofs4rol,ofs5rol,ofstrol,                     &
                   abs1rol,abs2rol,abs3rol,abs4rol,abs5rol,abstrol,                     &
                   cfg%isvaod,cfg%imam,                                                 & ! Back to input
                   salbrol, csalrol, pressg, gtrow, oztop, cszrow,                      &
                   solv, cfg%iexplvol, cfg%ivtau, vtaurow, troprow,                     &
                   sw_ext_sa, sw_ssa_sa, sw_g_sa, lw_abs_sa,                            &
                   emisrow, cldtrol, radj, wcdw,                                        &
                   rel_sub, rei_sub, clw_sub, cic_sub, ncldy,                           &
                   salbrot, csalrot, emisrot, gtrot, farerot,                           &
                   colnum_sw, colnum_lw, cfg%max_sam, iseedrow,                         &
           lcsw, lclw, cfg%il1, cfg%ilg, cfg%ilg, cfg%ilev, cfg%lev, cfg%nxloc, cfg%im, &
                   solar_c, cldwatmin, cfg%ivers, jlat, kount,                          &
                   cfg%mcica, cfg%iradforce, cfg%irad_flux_profs, cfg%iactive_rt,       &
                   cfg%itilerad, lrefract, l_zero_lwsrc                                 )    

       return
     end subroutine rt_full_gcm
     
end module rad_tran_calc_mod