!>\file
!>\brief Read CanAM's physical parameters and other configuration namelists from gem_settings
!!
!! @author D. Akingunola (Spring, 2021)
!
 integer function canam_nml(F_namelist, lun_out)
   use em_scenarios_defs
   use phys_parm_defs
   implicit none
!
   character(len=*), intent(in) :: F_namelist
   integer,          intent(in) :: lun_out
!
!  Local variable declarations
!
   integer   :: nml_read_status, istatus
   integer   :: nml_funit, nrec, err
   character(len=128) :: line
   integer, external  :: fnom, fclos
!
!    Assign default values for the em_scenario_cfgs namelist variables

   !-- Default aerosol scenario parameter
   aerosol_scn_mode = 0
   !-- Default CO2 emissions flag
   co2_scn_mode = -1
   !-- Default ozone scenario parameter
   ozone_scn_mode = 0
   !-- Default stratospheric aerosol scenario parameter, file type, and year offset
   vtau_scn_mode = -1
   vtaufile_type = 2
   vtau_offset_year = 0

   !-- Default GHG scenario parameter
    ghg_co2_scn_mode = 0
    ghg_ch4_scn_mode = 0
    ghg_n2o_scn_mode = 0
    ghg_f11_scn_mode = 0
    ghg_f12_scn_mode = 0
   ghg_f113_scn_mode = 0
   ghg_f114_scn_mode = 0
   !--- Default GHG scenario offsets
    ghg_co2_scn_offset = 0.d0
    ghg_ch4_scn_offset = 0.d0
    ghg_n2o_scn_offset = 0.d0
    ghg_f11_scn_offset = 0.d0
    ghg_f12_scn_offset = 0.d0
   ghg_f113_scn_offset = 0.d0
   ghg_f114_scn_offset = 0.d0

   !--- Set the physical parameter defaults
   pp_solar_const = 1361.0                   ! Units => W/m^2
   pp_rdm_num_pert = 0                       ! Unitless
   pp_mam_damp_gw_time = 1209600.0           ! Units => Seconds
   pp_vtau_background = 1.0E-4               ! Unitless (pre-CMIP6 value)
   pp_ext_sa_background = 14.0E-5            ! Units => m^-1
   pp_e_folding_strat_aerosol = 31536000.0   ! Units => seconds

   !--- Set the default switches
   switch_use_tke = .false.
   switch_decay_strat_aerosol = .false. ! Default is .false., no decay.
   switch_solar_refraction = .true.     ! Default is .true., refract direct-beam in solar radiative transfer
   switch_zero_thermal_source = .false. ! Default is .false., include thermal sources in thermal radiative transfer
   switch_gas_chem = .false.            ! Default F: do not run gas chemistry

   !--- Set the adjustable parameter defaults
   ap_uicefac = 4200.0
   ap_facaut = 0.1203704
   ap_facacc = 15.0
   ap_cdnc_fac = 100.0
   ap_cdnc_exp = 0.2
   ap_cdnc_scale = 0.6
   ap_ct = 1.00E-3
   ap_scale_scmbf = 0.03
   ap_weight = 0.75
   ap_fmax = 0.0002
   ap_alf = 5.0E8
   ap_taus1 = 21600.0
   ap_c0fac = 0.02
   ap_rkxmin = 0.1
   ap_rkmn = 0.1
   ap_rkhmin = 0.1
   ap_rkqmin = 0.1
   ap_xlmin = 10.0
   ap_almc_min = 600.0
   ap_csigma = 0.2
   ap_scale_cvsg = 3.0E-3
   ap_drngat = 0.1

!  Return +1 if canam_nml works properly, else return -1
!
   canam_nml = -1
   nml_funit = 0
!
!  Attempt to open gem_settings.nml file -> ABORT if cannot
!
   err = fnom(nml_funit, F_namelist, 'SEQ+OLD' , nrec)
   if (err < 0) then
      call xit('CANAM_NML', -1)
   end if
!
!  Read the em_scenario_cfgs input namelist
!
   rewind(nml_funit)
   read(nml_funit, nml = em_scenario_cfgs, iostat = nml_read_status)
   if (canam_nml_check('em_scenario_cfgs', nml_read_status, nml_funit, lun_out) < 0) then
      canam_nml = -1
      return
   end if
!
   !--- determine irefyra from value in namelist.
   irefyra = 0
   if (aerosol_scn_mode < 0)  then
      irefyra = (abs(aerosol_scn_mode)) / 100
   end if

   !--- determine irefyre from value in namelist.
   irefyre = 0
   if (co2_scn_mode < 0) then
      irefyre = (abs(co2_scn_mode)) / 100
      irefmne = -1
   else if (co2_scn_mode > 0) then
      irefyre = (abs(co2_scn_mode)) / 100
      irefmne = abs(mod(co2_scn_mode, 100))
   end if

   !--- determine irefyro from value in namelist.
   irefyro = 0
   if (ozone_scn_mode < 0)  then
      irefyro = (abs(ozone_scn_mode)) / 100
   end if
!
   !--- determine irefyrv from value in namelist.
   irefyrv = 0
   if (vtau_scn_mode < 0) then
      irefyrv = (abs(vtau_scn_mode)) / 100
      irefmnv = -1
   else if (vtau_scn_mode > 0) then
      irefyrv = (abs(vtau_scn_mode)) / 100
      irefmnv = abs(mod(vtau_scn_mode, 100))
   end if

   !--- Set "ivtau" based on vtaufile_type
   ivtau = vtaufile_type

   !--- Set "ioffyrv"  based on vtau_offset_year
   ioffyrv = vtau_offset_year

   !--- If any of the "ghg_*_scn_mode" parameters are non zero then
   !--- interpolation is required, and data must be read from a file
   !--- otherwise do not interpolate and it is not necessary to read from a file.

   interp_ghgts = any([ghg_co2_scn_mode, ghg_ch4_scn_mode, ghg_n2o_scn_mode,  &
                       ghg_f11_scn_mode, ghg_f12_scn_mode, ghg_f113_scn_mode, &
                       ghg_f114_scn_mode] /= 0)

   if (lun_out > 0) then
      write(lun_out, *) 'Final read for em_scenario_cfgs namelist:'
      write(lun_out, nml = em_scenario_cfgs)
   end if
!
!  Read the phys_parm input namelist
!
   rewind(nml_funit)
   read(nml_funit, nml = phys_parm, iostat = nml_read_status)
   if (canam_nml_check('phys_parm', nml_read_status, nml_funit, lun_out) < 0) then
      canam_nml = -1
      return
   end if
!
   if (lun_out > 0) then
      write(lun_out, *) 'Final read for phys_parm namelist:'
      write(lun_out, nml = phys_parm)
   end if
!
!  Read the switches input namelist
!
   rewind(nml_funit)
   read(nml_funit, nml = switches, iostat = nml_read_status)
   if (canam_nml_check('switches', nml_read_status, nml_funit, lun_out) < 0) then
      canam_nml = -1
      return
   end if
!
   if (lun_out > 0) then
      write(lun_out, *) 'Final read for switches namelist:'
      write(lun_out, nml = switches)
   end if
!
!  Read the adjustable parameters input namelist
!
   rewind(nml_funit)
   read(nml_funit, nml = adjustable_parm, iostat = nml_read_status)
   if (canam_nml_check('adjustable_parm', nml_read_status, nml_funit, lun_out) < 0) then
      canam_nml = -1
      return
   end if

!
   if (lun_out > 0) then
      write(lun_out, *) 'Final read for adjustable_parm namelist:'
      write(lun_out, nml = adjustable_parm)
   end if
!
!     * transfer GHG emission scenarios namelist parameters from gem_settings to those
!     * used in CanESM spectral core.
   call ghg_nml_compat()

   canam_nml = 1
   err = fclos(nml_funit)
   return

 contains

   integer function canam_nml_check(nml_S, read_status, funit, ounit)
      implicit none
      integer,          intent(in) :: funit, ounit  !
      integer,          intent(in) :: read_status
      character(len=*), intent(in) :: nml_S

      integer :: nml_read_status
      integer, external :: fclos

      canam_nml_check = 1

      if (read_status > 0) then
         if (ounit > 0) then
            write(ounit, *) ' Error in reading namelist ', trim(nml_S), ' in canam_nml.F90'
            write(ounit, *) ' Read status = ', read_status
            backspace(funit)
            read(funit, '(A)') line
            write(ounit, *) 'Invalid line in ', trim(nml_S), ' namelist is: ', trim(line)
         end if
         err = fclos(funit)
         canam_nml_check = -1
         return
      else if (read_status < 0) then
         write (ounit, *) ' No ', trim(nml_S), ' found in gem_settings --> ABORT ALL!!!!'
         canam_nml_check = -1
         err = fclos(funit)
         return
      end if

      return
   end function canam_nml_check

   subroutine ghg_nml_compat()
!
      implicit none
!
!Author
!          M. Lazare (October 2010)
!
!Object
!          Converts namelists read in from gem_settings.nml into
!          namelist files consistent with CCCma routines, for GHG transient forcing.
!
!Arguments
!
!          - Input -
!
!          - Input/Output -
!
!
!Notes
!
!*
!
      integer :: iu
      integer, external :: newunit
!--------------------------------------------------------

      iu=newunit(0)
      open(iu,file='GHG_CONFIG',form='formatted')

      write (iu,6002) ghg_co2_scn_offset   ,   &
                      ghg_ch4_scn_offset   ,   &
                      ghg_n2o_scn_offset   ,   &
                      ghg_f11_scn_offset   ,   &
                      ghg_f12_scn_offset   ,   &
                      ghg_f113_scn_offset  ,   &
                      ghg_f114_scn_offset  ,   &
                      ghg_co2_scn_mode     ,   &
                      ghg_ch4_scn_mode     ,   &
                      ghg_n2o_scn_mode     ,   &
                      ghg_f11_scn_mode     ,   &
                      ghg_f12_scn_mode     ,   &
                      ghg_f113_scn_mode    ,   &
                      ghg_f114_scn_mode

 6002 format("&ghg_config" /                  &
       "  co2_scn_offset = ",I8,/             &
       "  ch4_scn_offset = ",I8,/             &
       "  n2o_scn_offset = ",I8,/             &
       "  f11_scn_offset = ",I8,/             &
       "  f12_scn_offset = ",I8,/             &
       " f113_scn_offset = ",I8,/             &
       " f114_scn_offset = ",I8,/             &
       "  co2_scn_mode = ",I8,/               &
       "  ch4_scn_mode = ",I8,/               &
       "  n2o_scn_mode = ",I8,/               &
       "  f11_scn_mode = ",I8,/               &
       "  f12_scn_mode = ",I8,/               &
       " f113_scn_mode = ",I8,/               &
       " f114_scn_mode = ",I8,/               &
       "/")
      close(iu)

      return
   end subroutine ghg_nml_compat

 end function canam_nml
