!>\file
!>\brief Read and process input namelist configuration for aerosols, CO2, ozone,
!>       stratospheric aerosols, and GHG emission scenario parameters
!!
!! @author D. Akingunola (Spring, 2021)
!
! * Apr/2024 -  K. Dube   Added new variables for gas-phase chemistry input
!
 subroutine init_em_scenarios(nml_funit, mynode)
   use em_scenarios_defs
   implicit none
!
   integer, intent(in) :: mynode
   integer, intent(in) :: nml_funit
!
!  Local variable declarations
! 
   integer   :: nml_read_status
   integer   :: em_aerosol(3) ! Array to hold all of the aerosol scenario modes
   character(len=128) :: line
!
!    Assign default values for the em_scenario_cfgs namelist variables

   !-- Default aerosols emission scenario parameter
   em_aerosol_scn_mode = 0
   em_aerosol_bc_scn_mode = 99999
   em_aerosol_oc_scn_mode = 99999
   em_aerosol_sulf_scn_mode = 99999
   ind_bc = 1
   ind_oc = 2
   ind_sulf = 3

   !-- Default (surface anthropogenic) CO2 emissions flag
   em_co2_scn_mode = -1
   !-- Default ozone scenario parameter
   conc_ozone_scn_mode = 0
   !-- Default stratospheric aerosols scenario parameter, file type, and year offset
   vtau_scn_mode = -1
   vtaufile_type = 2
   vtau_offset_year = 0
   !-- Default (surface anthropogenic) CH4 emissions flag
   em_ch4_scn_mode = -1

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

   ! Default values for alternate ODS emissions used when gas-phase chem is on
   ods_mode = 0
   ods_offset = 0.d0

!  Read the em_scenario_cfgs input namelist
!
   rewind(nml_funit)
   read(nml_funit, nml = em_scenario_cfgs, iostat = nml_read_status)
   if (em_nml_check('em_scenario_cfgs', nml_read_status, nml_funit, mynode) < 0) then
      if (mynode == 0) then
         write(6,*) "WARNING: Unable to read em_scenario_cfgs namelist from", &
     &                  " MODL.DAT - using the default values."
      end if
      return
   end if
!
   !--- determine irefyra from value in namelist.
   irefyra = 0
   em_aerosol=[em_aerosol_bc_scn_mode, em_aerosol_oc_scn_mode, &
               em_aerosol_sulf_scn_mode]

   ! If the BC, OC and sulfate emissions scenes are not set, then use the 
   ! scene for all aerosol emissions.
   where (em_aerosol == 99999)
      em_aerosol = em_aerosol_scn_mode
   endwhere
   ! If the value of the scene is less than zero and written as -YYYYMM,
   ! extract the year from the integer.
   where (em_aerosol < 0)
      irefyra = (abs(em_aerosol)) / 100
   endwhere

   !--- determine irefyre and irefmne from value in namelist.
   irefyre = 0
   irefmne = 0
   if (em_co2_scn_mode < 0) then
      irefyre = (abs(em_co2_scn_mode)) / 100
      irefmne = -1
   else if (em_co2_scn_mode > 0) then
      irefyre = (abs(em_co2_scn_mode)) / 100
      irefmne = abs(mod(em_co2_scn_mode, 100))
   end if

   !--- determine irefyro from value in namelist.
   irefyro = 0
   if (conc_ozone_scn_mode < 0)  then
      irefyro = (abs(conc_ozone_scn_mode)) / 100
   end if
!
   !--- determine irefyrv and irefmnv from value in namelist.
   irefyrv = 0
   irefmnv = 0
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

   !--- determine irefyr_ch4 from value in namelist.
   irefyr_ch4 = 0
   if (em_ch4_scn_mode < 0) then
      irefyr_ch4 = (abs(em_ch4_scn_mode)) / 100
   end if

   !--- If any of the "ghg_*_scn_mode" parameters are non-zero, then
   !--- interpolation is required, and data must be read from a file.
   !--- Otherwise do not interpolate and do not read from a file.

   interp_ghgts = any([ghg_co2_scn_mode, ghg_ch4_scn_mode, ghg_n2o_scn_mode,  &
                       ghg_f11_scn_mode, ghg_f12_scn_mode, ghg_f113_scn_mode, &
                       ghg_f114_scn_mode] /= 0)

   if (mynode == 0) then
      write(6, *) 'Final read for em_scenario_cfgs namelist:'
      write(6, nml = em_scenario_cfgs)
   end if
!
   return

 contains

   integer function em_nml_check(nml_S, read_status, funit, onode)
      implicit none
      integer,          intent(in) :: funit, onode  !
      integer,          intent(in) :: read_status
      character(len=*), intent(in) :: nml_S

      em_nml_check = 1

      if (read_status > 0) then
         if (onode == 0) then
            write(6, *) ' Error in reading namelist ', trim(nml_S), ' in init_em_scenarios.F90'
            write(6, *) ' Read status = ', read_status
            backspace(funit)
            read(funit, '(A)') line
            write(6, *) 'Invalid line in ', trim(nml_S), ' namelist is: ', trim(line)
         end if
         em_nml_check = -1
         return
      else if (read_status < 0) then
         if (onode == 0) write (6, *) ' No ', trim(nml_S), ' found in MODL.DAT --> ABORT ALL!!!!'
         em_nml_check = -1
         return
      end if

      return
   end function em_nml_check

 end subroutine init_em_scenarios
