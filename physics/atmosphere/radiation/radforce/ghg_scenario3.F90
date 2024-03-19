!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine ghg_scenario3(nrf, solar_c_t, rmco2, rmch4, rmn2o, rmf11, rmf12, &
                         rmf113, rmf114, &
                         rmso4, rmssa, rmssc, rmdua, rmduc, rmbco, rmbcy, rmoco, rmocy, &
                         rmai, rmso4i, rmoci, rmbci, rmoc, rmbc, rmdu, rmss)
  
  !     * set ghg concentrations etc, depending on rf_scenario
  !     * and the value of the loop counter nrf.
  
  use rad_force2,  only : rf_scenario
  use radcons_mod, only : solar_c, co2_ppm, ch4_ppm, n2o_ppm, f11_ppm, f12_ppm, &
                          f113_ppm, f114_ppm
  implicit none
  !
  integer, intent(in) :: nrf !< Variable description\f$[units]\f$
  !     * output GHG concentrations (mixing ratios) based on scenario requested:
  real, intent(out) :: rmco2  !<
  real, intent(out) :: rmch4  !<
  real, intent(out) :: rmn2o  !<
  real, intent(out) :: rmf11  !<
  real, intent(out) :: rmf12  !<
  real, intent(out) :: rmf113 !<
  real, intent(out) :: rmf114 !<
  !
  !     * output aerosol values based on scenario requested:
  !
  real, intent(out) :: rmso4
  real, intent(out) :: rmssa
  real, intent(out) :: rmssc
  real, intent(out) :: rmdua
  real, intent(out) :: rmduc
  real, intent(out) :: rmbco
  real, intent(out) :: rmbcy
  real, intent(out) :: rmoco
  real, intent(out) :: rmocy
  !
  !     * output based on pam aerosol model.
  !
  real, intent(out) :: rmai
  real, intent(out) :: rmso4i
  real, intent(out) :: rmoci
  real, intent(out) :: rmbci
  real, intent(out) :: rmoc
  real, intent(out) :: rmbc
  real, intent(out) :: rmdu
  real, intent(out) :: rmss
  !==================================================================
  ! physical (adjustable) parameters
  !
  ! define and document here any adjustable parameters.
  ! this should be variable described using the doxygen format above as
  ! well as a description of its minimum/default/maximum.
  !
  ! here is an example,
  !
  ! real :: beta !< This is the adjustable factor for computing liquid cloud effective radius \f$[]\f$
  !           !! It is compute differently when using bulk or PAM aerosols.
  !           !! For bulk aerosols its minimum/default/maximum is (1.0/1.3/1.5).
  !==================================================================
  !
  real :: ch4_ppm_t
  real :: co2_ppm_t
  real :: f113_ppm_t
  real :: f114_ppm_t
  real :: f11_ppm_t
  real :: f12_ppm_t
  real :: n2o_ppm_t
  real, intent(out) :: solar_c_t
  !
  !=================================================================
  !     * initialize output trace GHG gas and aerosol values so always exist regardless
  !     * of chosen scenario.
  !
  solar_c_t = solar_c
  co2_ppm_t = co2_ppm
  ch4_ppm_t = ch4_ppm
  n2o_ppm_t = n2o_ppm
  f11_ppm_t = f11_ppm
  f12_ppm_t = f12_ppm
  f113_ppm_t = f113_ppm
  f114_ppm_t = f114_ppm
  !
  rmso4      = 1.0
  rmbco      = 1.0
  rmbcy      = 1.0
  rmoco      = 1.0
  rmocy      = 1.0
  rmssa      = 1.0
  rmssc      = 1.0
  rmdua      = 1.0
  rmduc      = 1.0
  !
  !     * default parameters for pam aerosol model.
  !
  rmai       = 1.0     ! internally mixed aerosol (accumulation mode)
  rmso4i     = 0.0     ! int. mixed, without sulphate
  rmoci      = 0.0     ! int. mixed, without organic carbon
  rmbci      = 0.0     ! int. mixed, without black carbon
  rmoc       = 1.0     ! externally mixed organic carbon
  rmbc       = 1.0     ! externally mixed black carbon
  rmdu       = 1.0     ! externally mixed mineral dust
  rmss       = 1.0     ! externally mixed sea salt
  !
  if (trim(adjustl(rf_scenario)) == '2xCO2') then
    if (nrf == 1) then
      !--- 2x co2
      co2_ppm_t = 2.0 * co2_ppm
    else
      write(6,6010) nrf
      call xit('ghg_scenario3', - 1)
    end if
  else if (trim(adjustl(rf_scenario)) == '4xCO2') then
    if (nrf == 1) then
      !--- 4x co2
      co2_ppm_t = 4.0 * co2_ppm
    else
      write(6,6010) nrf
      call xit('ghg_scenario3', - 2)
    end if
  else if (trim(adjustl(rf_scenario)) == '2x4xCO2') then
    if (nrf == 1) then
      !--- 2x co2
      co2_ppm_t = 2.0 * co2_ppm
    else if (nrf == 2) then
      !--- 4x co2
      co2_ppm_t = 4.0 * co2_ppm
    else
      write(6,6010) nrf
      call xit('ghg_scenario3', - 2)
    end if
  else if (trim(adjustl(rf_scenario)) == 'CFMIPA') then
    if (nrf == 1) then
      !--- 2x co2
      solar_c_t = solar_c
      co2_ppm_t = 2.0 * co2_ppm
    else if (nrf == 2) then
      !--- increased solar constant
      solar_c_t = 1.025 * solar_c
    else if (nrf == 3) then
      !--- no cfcs
      solar_c_t = solar_c
      f11_ppm_t = 0.0
      f12_ppm_t = 0.0
      f113_ppm_t = 0.0
      f114_ppm_t = 0.0
    else
      write(6,6010) nrf
      call xit('ghg_scenario3', - 3)
    end if
  else if (trim(adjustl(rf_scenario)) == 'AERORF') then
    if  (nrf == 1) then
      !--- zero out  so4 sulfate
      rmso4  = 0.0
      rmbco  = 1.0
      rmbcy  = 1.0
      rmoco  = 1.0
      rmocy  = 1.0
      rmssa  = 1.0
      rmssc  = 1.0
      rmdua  = 1.0
      rmduc  = 1.0
    else if (nrf == 2) then
      !--- zero out  ss seasalt
      rmssa  = 0.0
      rmssc  = 0.0
      rmso4  = 1.0
      rmbco  = 1.0
      rmbcy  = 1.0
      rmoco  = 1.0
      rmocy  = 1.0
      rmdua  = 1.0
      rmduc  = 1.0
    else if (nrf == 3) then
      !--- zero out  du dust
      rmdua  = 0.0
      rmduc  = 0.0
      rmso4  = 1.0
      rmbco  = 1.0
      rmbcy  = 1.0
      rmoco  = 1.0
      rmocy  = 1.0
      rmssa  = 1.0
      rmssc  = 1.0
    else if (nrf == 4) then
      !--- zero out  bc black carbon
      rmbco  = 0.0
      rmbcy  = 0.0
      rmso4  = 1.0
      rmoco  = 1.0
      rmocy  = 1.0
      rmssa  = 1.0
      rmssc  = 1.0
      rmdua  = 1.0
      rmduc  = 1.0
    else if (nrf == 5) then
      !--- zero out  oc organic carbon
      rmoco  = 0.0
      rmocy  = 0.0
      rmso4  = 1.0
      rmbco  = 1.0
      rmbcy  = 1.0
      rmssa  = 1.0
      rmssc  = 1.0
      rmdua  = 1.0
      rmduc  = 1.0
    else if (nrf == 6) then
      !--- zero out  all aerosols
      rmso4  = 0.0
      rmbco  = 0.0
      rmbcy  = 0.0
      rmoco  = 0.0
      rmocy  = 0.0
      rmssa  = 0.0
      rmssc  = 0.0
      rmdua  = 0.0
      rmduc  = 0.0
    else
      write(6,6010) nrf
      call xit('ghg_scenario3', - 5)
    end if
  else if (trim(adjustl(rf_scenario)) == 'PAMRF') then
    if (nrf == 1) then
      !--- zero out all aerosols
      rmso4i     = 0.0
      rmoci      = 0.0
      rmbci      = 0.0
      rmoc       = 0.0
      rmbc       = 0.0
      rmdu       = 0.0
      rmss       = 0.0
    else if (nrf == 2) then
      !--- include all aerosols
      rmso4i     = 1.0
      rmoci      = 1.0
      rmbci      = 1.0
      rmoc       = 1.0
      rmbc       = 1.0
      rmdu       = 1.0
      rmss       = 1.0
    else if (nrf == 3) then
      !--- zero out ss seasalt
      rmso4i     = 1.0
      rmoci      = 1.0
      rmbci      = 1.0
      rmoc       = 1.0
      rmbc       = 1.0
      rmdu       = 1.0
      rmss       = 0.0
    else if (nrf == 4) then
      !--- zero out du dust
      rmso4i     = 1.0
      rmoci      = 1.0
      rmbci      = 1.0
      rmoc       = 1.0
      rmbc       = 1.0
      rmdu       = 0.0
      rmss       = 1.0
    else if (nrf == 5) then
      !--- zero out fossil and biofuel aerosols
      rmso4i     = 0.0
      rmoci      = 0.0
      rmbci      = 0.0
      rmoc       = 0.0
      rmbc       = 0.0
      rmdu       = 1.0
      rmss       = 1.0
    else if (nrf == 6) then
      !--- zero out internally mixed mode
      rmso4i     = 0.0
      rmoci      = 0.0
      rmbci      = 0.0
      rmoc       = 1.0
      rmbc       = 1.0
      rmdu       = 1.0
      rmss       = 1.0
    else if (nrf == 7) then
      !--- zero out so4 sulfate
      rmso4i     = 0.0
      rmoci      = 1.0
      rmbci      = 1.0
      rmoc       = 1.0
      rmbc       = 1.0
      rmdu       = 1.0
      rmss       = 1.0
    else if (nrf == 8) then
      !--- zero out bc black carbon
      rmso4i     = 1.0
      rmoci      = 1.0
      rmbci      = 0.0
      rmoc       = 1.0
      rmbc       = 0.0
      rmdu       = 1.0
      rmss       = 1.0
    else if (nrf == 9) then
      !--- zero out oc organic carbon
      rmso4i     = 1.0
      rmoci      = 0.0
      rmbci      = 1.0
      rmoc       = 0.0
      rmbc       = 1.0
      rmdu       = 1.0
      rmss       = 1.0
    else
      write(6,6010) nrf
      call xit('ghg_scenario', - 6)
    end if
  else if (trim(adjustl(rf_scenario)) == 'TEST' .or. &
          trim(adjustl(rf_scenario)) == 'RT_TEST' .or. &  
          trim(adjustl(rf_scenario)) == 'VOL' .or. &
          trim(adjustl(rf_scenario)) == 'GHAN') then
    if (nrf == 1) then
      ! Default values for all GHG gases
      co2_ppm_t  = co2_ppm
    else
      write(6,6010) nrf
      call xit('ghg_scenario3', - 8)
    end if
  else if (trim(adjustl(rf_scenario)) == '4XCO2_GHAN') then
    if (nrf == 1) then
      !--- 4xco2
      co2_ppm_t = 4.0 * co2_ppm
    else if (nrf == 2) then
      !--- ghan
      ! Default values for all GHG gases
      co2_ppm_t = co2_ppm
    else
      write(6,6010) nrf
      call xit('ghg_scenario3', - 9)
    end if
  else
    write(6,6020) trim(rf_scenario)
    call xit('ghg_scenario3', - 10)
  end if
  !
  ! set mass mixing ratios for trace species concentrations (as done in set_mmr).
  !
  rmco2  =  co2_ppm_t  * 1.5188126
  rmch4  =  ch4_ppm_t  * 0.5522955
  rmn2o  =  n2o_ppm_t  * 1.5188126
  rmf11  =  f11_ppm_t  * 4.7418019
  rmf12  =  f12_ppm_t  * 4.1736279
  rmf113 =  f113_ppm_t * 6.4704867
  rmf114 =  f114_ppm_t * 5.6920953

  !-----------------------------------------------------------------
6010 format('ghg_scenario2: nrf is out of range. nrf = ',i5)
6020 format('ghg_scenario2: unknown rf scenario :: ',a10)
  !
  return
end subroutine ghg_scenario3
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
!! Changes made before git 2018 and git version control can be found \ref ghg_scenario3_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file 
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!! 
!!<table> 
!!<caption id="ghg_scenario3_change_log">Changelog for ghg_scenario3</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>			<th>User</th>				<th><b>Comments</b></th>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>June 24,2013</td>		<td>K. von Salzen</td>			<td>New version for gcm17:										<br>
!!									    <ul><li>Add option for pam aerosol module.									</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Oct. 02,2012</td>		<td>J. Cole</td>			<td>Modified (upwardly compatible):									<br>
!!									    <ul><li>Add "test" scenario.										</li>
!!										<li>Initialize output aerosol values so always exist regardless of scenario chosen.			</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>April 29,2012</td>		<td>Y. Peng</td>			<td>Previous version ghg_scenario2 for gcm16:								<br>
!!									    <ul><li>Add "aerorf" aerosol forcing definitions.								</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>March 03,2008</td>		<td>L. Solheim <br> M. Lazare</td>	<td>Previous version ghg_scenario for gcm15h/i. 							<br>
!!										    Set ghg concentrations etc, depending on rf_scenario and the value of the loop counter nrf.		</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>

