!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine ghg_scenario3(rf_scenario,nrf,curr_ghg,nghg)
  !
  !     * june  24, 2013 - k.vonsalzen. new version for gcm17:
  !     *                               - add option for pam
  !     *                                 aerosol module.
  !     * oct   02, 2012 - j.cole.    modified (upwardly
  !     *                             compatible):
  !     *                             - add "test" scenario.
  !     *                             - initialize output aerosol
  !     *                               values so always exist
  !     *                               regardless of scenario
  !     *                               chosen.
  !     * april 29, 2012 - y.peng.    previous version ghg_scenario2
  !     *                             for gcm16:
  !     *                             - add "aerorf" aerosol
  !     *                               forcing definitions.
  !     * march 03, 2008 - l.solheim/ previous version
  !     *                  m.lazare.  ghg_scenario for gcm15h/i.
  !
  !     * set ghg concentrations etc, depending on rf_scenario
  !     * and the value of the loop counter nrf.
  !
  implicit none
  !
  !--- current values of time dependent ghg constituents
  real, intent(in), dimension(nghg) :: curr_ghg !< Variable description\f$[units]\f$
  !
  character(len = 10), intent(inout) :: rf_scenario  !< Variable description\f$[units]\f$
  integer, intent(in) :: nrf !< Variable description\f$[units]\f$
  integer, intent(in) :: nghg !< Variable description\f$[units]\f$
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
  !     * input ppm values from radcons subroutine:
  !
  real :: solar_c
  real :: co2_ppm
  real :: ch4_ppm
  real :: n2o_ppm
  real :: f11_ppm
  real :: f12_ppm
  real :: f113_ppm
  real :: f114_ppm
  common /radcon/ solar_c, co2_ppm, ch4_ppm, n2o_ppm, f11_ppm, &
                 f12_ppm, f113_ppm, f114_ppm
  !
  !     * output ppm values based on scenario requested:
  !
  real :: solar_c_t
  real :: co2_ppm_t
  real :: ch4_ppm_t
  real :: n2o_ppm_t
  real :: f11_ppm_t
  real :: f12_ppm_t
  real :: f113_ppm_t
  real :: f114_ppm_t
  common /radcon_t/ solar_c_t, co2_ppm_t, ch4_ppm_t, n2o_ppm_t, &
                   f11_ppm_t, f12_ppm_t, f113_ppm_t, f114_ppm_t
  !$omp threadprivate (/radcon_t/)
  !
  !     * output aerosol values based on scenario requested:
  !
  real :: rmso4
  real :: rmssa
  real :: rmssc
  real :: rmdua
  real :: rmduc
  real :: rmbco
  real :: rmbcy
  real :: rmoco
  real :: rmocy
  common /tracea / rmso4,rmssa,rmssc,rmdua,rmduc, &
                  rmbco,rmbcy,rmoco,rmocy
  !$omp threadprivate (/tracea/)
  !
  !     * output based on pam aerosol model.
  !
  real :: rmai
  real :: rmso4i
  real :: rmoci
  real :: rmbci
  real :: rmoc
  real :: rmbc
  real :: rmdu
  real :: rmss
  common /pamscl/ rmai, rmso4i, rmoci, rmbci, rmoc, rmbc, rmdu, rmss
  !$omp threadprivate (/pamscl/)
  !=================================================================
  !     * initialize output aerosol values so always exist regardless
  !     * of chosen scenario.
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
      ch4_ppm_t = ch4_ppm
      n2o_ppm_t = n2o_ppm
      f11_ppm_t = f11_ppm
      f12_ppm_t = f12_ppm
      f113_ppm_t = f113_ppm
      f114_ppm_t = f114_ppm
    else
      write(6,6010) nrf
      call xit('ghg_scenario3', - 1)
    end if
  else if (trim(adjustl(rf_scenario)) == '4xCO2') then
    if (nrf == 1) then
      !--- 4x co2
      co2_ppm_t = 4.0 * co2_ppm
      ch4_ppm_t = ch4_ppm
      n2o_ppm_t = n2o_ppm
      f11_ppm_t = f11_ppm
      f12_ppm_t = f12_ppm
      f113_ppm_t = f113_ppm
      f114_ppm_t = f114_ppm
    else
      write(6,6010) nrf
      call xit('ghg_scenario3', - 2)
    end if
  else if (trim(adjustl(rf_scenario)) == '2x4xCO2') then
    if (nrf == 1) then
      !--- 2x co2
      co2_ppm_t = 2.0 * co2_ppm
      ch4_ppm_t = ch4_ppm
      n2o_ppm_t = n2o_ppm
      f11_ppm_t = f11_ppm
      f12_ppm_t = f12_ppm
      f113_ppm_t = f113_ppm
      f114_ppm_t = f114_ppm
    else if (nrf == 2) then
      !--- 4x co2
      co2_ppm_t = 4.0 * co2_ppm
      ch4_ppm_t = ch4_ppm
      n2o_ppm_t = n2o_ppm
      f11_ppm_t = f11_ppm
      f12_ppm_t = f12_ppm
      f113_ppm_t = f113_ppm
      f114_ppm_t = f114_ppm
    else
      write(6,6010) nrf
      call xit('ghg_scenario3', - 2)
    end if
  else if (trim(adjustl(rf_scenario)) == 'CFMIPA') then
    if (nrf == 1) then
      !--- 2x co2
      solar_c_t = solar_c
      co2_ppm_t = 2.0 * co2_ppm
      ch4_ppm_t = ch4_ppm
      n2o_ppm_t = n2o_ppm
      f11_ppm_t = f11_ppm
      f12_ppm_t = f12_ppm
      f113_ppm_t = f113_ppm
      f114_ppm_t = f114_ppm
    else if (nrf == 2) then
      !--- increased solar constant
      solar_c_t = 1.025 * solar_c
      co2_ppm_t = co2_ppm
      ch4_ppm_t = ch4_ppm
      n2o_ppm_t = n2o_ppm
      f11_ppm_t = f11_ppm
      f12_ppm_t = f12_ppm
      f113_ppm_t = f113_ppm
      f114_ppm_t = f114_ppm
    else if (nrf == 3) then
      !--- no cfcs
      solar_c_t = solar_c
      co2_ppm_t = co2_ppm
      ch4_ppm_t = ch4_ppm
      n2o_ppm_t = n2o_ppm
      f11_ppm_t = 0.0
      f12_ppm_t = 0.0
      f113_ppm_t = 0.0
      f114_ppm_t = 0.0
    else
      write(6,6010) nrf
      call xit('ghg_scenario3', - 3)
    end if
  else if (trim(adjustl(rf_scenario)) == 'SRESA1B' .or. &
          trim(adjustl(rf_scenario)) == 'SRESA2'  .or. &
          trim(adjustl(rf_scenario)) == 'SRESB1') then
    !--- these are scenarios used in the ipcc ar4 report.
    !--- note: when these scenario runs were done using gcm13
    !--- aerosol forcing was included via a kludge that used a
    !--- time dependent aerosol loading pattern to modify surface
    !--- reflectance in the short wave. the code to implement
    !--- this kludge was not ported to gcm15.
    if (nrf == 1) then
      !--- set ghg concentrations to scenario values
      co2_ppm_t = curr_ghg(1)
      ch4_ppm_t = curr_ghg(2)
      n2o_ppm_t = curr_ghg(3)
      f11_ppm_t = curr_ghg(4)
      f12_ppm_t = curr_ghg(5)
      f113_ppm_t = f113_ppm
      f114_ppm_t = f114_ppm
    else
      write(6,6010) nrf
      call xit('ghg_scenario3', - 4)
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
          trim(adjustl(rf_scenario)) == 'VOL' .or. &
          trim(adjustl(rf_scenario)) == 'GHAN') then
    if (nrf == 1) then
      co2_ppm_t  = co2_ppm
      ch4_ppm_t  = ch4_ppm
      n2o_ppm_t  = n2o_ppm
      f11_ppm_t  = f11_ppm
      f12_ppm_t  = f12_ppm
      f113_ppm_t = f113_ppm
      f114_ppm_t = f114_ppm
    else
      write(6,6010) nrf
      call xit('ghg_scenario3', - 8)
    end if
  else if (trim(adjustl(rf_scenario)) == '4XCO2_GHAN') then
    if (nrf == 1) then
      !--- 4xco2
      co2_ppm_t = 4.0 * co2_ppm
      ch4_ppm_t = ch4_ppm
      n2o_ppm_t = n2o_ppm
      f11_ppm_t = f11_ppm
      f12_ppm_t = f12_ppm
      f113_ppm_t = f113_ppm
      f114_ppm_t = f114_ppm
    else if (nrf == 2) then
      !--- ghan
      co2_ppm_t = co2_ppm
      ch4_ppm_t = ch4_ppm
      n2o_ppm_t = n2o_ppm
      f11_ppm_t = f11_ppm
      f12_ppm_t = f12_ppm
      f113_ppm_t = f113_ppm
      f114_ppm_t = f114_ppm
    else
      write(6,6010) nrf
      call xit('ghg_scenario3', - 9)
    end if
  else
    write(6,6020) trim(rf_scenario)
    call xit('ghg_scenario3', - 10)
  end if
  !-----------------------------------------------------------------
6010 format('ghg_scenario2: nrf is out of range. nrf = ',i5)
6020 format('ghg_scenario2: unknown rf scenario :: ',a10)
  return
end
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
