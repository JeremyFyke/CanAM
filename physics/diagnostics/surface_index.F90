!> \file surface_index
!> This module contanins calcualtions for different surface humand indices 
!> such as heat index or wind-chill
!!
!! @author Carsten Abraham
!
module surface_index
  
  use unit_conversions, only: Kelvin_to_Fahrenheit, &  ! Conversion function for Kelvin to Fahrenheit
                              Kelvin_to_Celsius, &     ! Conversion function for Kelvin to Celsius
                              speed_mps_to_kmh         ! Conversion function for speeds from m/s to km/h

  use phys_consts, only: eps1                          ! Ratio of molecular weight of water vapour to dry air 
  use nan_artihmetic, only:  max2_ignore_nan, &        ! Function to return the maximum of two inputs ignoring NaNs
                             min2_ignore_nan           ! Function to return the minimum of two inputs ignoring NaNs
  use, intrinsic :: ieee_arithmetic

  implicit none
  private

  ! Publically available functions. Most functions are kept private as they use 
  ! special NaN values which can interfere with calcualtions if used incorrectly 
  public :: surface_index_diag

contains

  subroutine surface_index_diag(pa,surface_pressure,ilg,il1,il2,saverad)
    !> Wrapper subroutine to modify daily mins and maxs of 
    !> surface indices for human comfort/stress
    
    use agcm_types_mod,  only: phys_arrays_type  !> derived type of physics variables
    use agcm_types_mod,  only: phys_diag         !> derived type for physical diagnostics
    use intervals,       only: lsday_prev        !> logical for start of 24hr- interval

    implicit none 
    class(phys_arrays_type), intent(inout) :: pa    !> derived type for physical arrays
    
    ! Array dimension information
    integer, intent(in) :: il1   !< Index of first atmospheric column for calculations \f$[unitless]\f$
    integer, intent(in) :: il2   !< Index of last atmospheric column for calculations \f$[unitless]\f$
    integer, intent(in) :: ilg   !< Total number of atmospheric columns \f$[unitless]\f$
    
    ! Input arrays from the dynamical core 
    real, intent(in), dimension(ilg) :: surface_pressure   !< Surface pressure \f$[Pa]\f$
 
    ! Averaging information for output 
    real, intent(in)   :: saverad   ! Daily averaging increment for averaging 

    ! * temporary work numbers to hold information of functions 
    real :: tmp_wet_bulb_globe_temp_2m ! Temporary wet bulb 2m temperature 
    real :: tmp_noaa_heat_index        ! Temporary noaa heat index
    real :: tmp_eccc_wind_chill        ! Temporary for wind chill 
    real :: tmp_eccc_humidx            ! Temporary for ECCC HUMIDX

    ! * Iteration integers 
    integer :: i   ! Iteration integer for atmospheric columns  


    ! Surface index calculations requested according with the formulas for CMIP7
    if (phys_diag%switch_human_surface_index_cmip) then
      if (lsday_prev) then
         pa%srfcindex01row(il1:il2) = -9999.0
         pa%srfcindex03row(il1:il2) = -9999.0
      end if
      do i=il1,il2
        ! Calculting the wet bulb globe temperature at 2m 
        tmp_wet_bulb_globe_temp_2m = wet_bulb_globe_temp_2m(pa%strol(i), pa%sqrol(i), surface_pressure(i))
        ! Calculating NOAA heat index from 2m temperature and relative humidity (including conversion to %)
        tmp_noaa_heat_index = NOAA_heat_index_2m(pa%strol(i),100*pa%srhrol(i))
        ! Saving values to the appropriate arrays 
        pa%srfcindex01row(i) = max2_ignore_nan(pa%srfcindex01row(i),tmp_noaa_heat_index)
        pa%srfcindex02row(i) = pa%srfcindex02row(i) + tmp_wet_bulb_globe_temp_2m * saverad
        pa%srfcindex03row(i) = max(pa%srfcindex03row(i), tmp_wet_bulb_globe_temp_2m)
      end do 
    end if 

    ! Surface index calculations requested according with the formulas for ECCC
    if (phys_diag%switch_human_surface_index_eccc) then 
      if (lsday_prev) then
         pa%srfcindex04row(il1:il2) = -9999.0
         pa%srfcindex05row(il1:il2) = 9999.0
      end if
      do i=il1,il2
        ! Calculting the ECCC HUMIDX
        tmp_eccc_humidx = humidex_index(pa%strol(i),pa%stdarol(i))
        ! Calculating the wind chill 
        tmp_eccc_wind_chill = wind_chill_index(pa%strol(i),pa%swrol(i))
        ! Saving values to the approproate arrays  
        pa%srfcindex04row(i) = max2_ignore_nan(pa%srfcindex04row(i),tmp_eccc_humidx)
        pa%srfcindex05row(i) = min2_ignore_nan(pa%srfcindex05row(i),tmp_eccc_wind_chill)
      end do 
    end if  

    return   

  end subroutine surface_index_diag

  !> Compute the 2m daily NOAA heat index as defined in CMIP7-data request
  !> The formula is only valid for temperatures >= 299.817 K (~80°F).
  !> Below this threshold, the function returns NaN.
  !> @param Tk Temperature in Kelvin
  !> @param RH Relative humidity in percent (%)
  !> @return Heat index 
  pure elemental function NOAA_heat_index_2m(Tk, RH) result(T_hi_f)
    implicit none
    real, intent(in) :: Tk       ! Temperature in Kelvin
    real, intent(in) :: RH       ! Relative humidity (%)
    real :: T_f                  ! Temperature in Fahrenheit
    real :: T_hi_f               ! Heat index in Fahrenheit

    real :: T_f_squared          ! squared Temperature in Fahrenheit for faster
                                 ! performance 
    real :: RH_squared           ! squared relative humidity for faster performancs
    
    ! Check threshold: if temperature is below 80°F (~299.817 K)
    if (Tk < 299.817) then
      T_hi_f = ieee_value(0.0, ieee_quiet_nan)
    else  
    
      ! Convert Kelvin to Fahrenheit
      T_f = Kelvin_to_Fahrenheit(Tk)
  
      ! Precomputed values 
      T_f_squared = T_f * T_f
      RH_squared = RH * RH 
  
      ! NOAA heat index formula in Fahrenheit as defined in 
      ! CMIP-7 data request
      T_hi_f = -42.379 + 2.04901523*T_f + 10.14333127*RH &
                 - 0.22475541*T_f*RH - 6.83783e-3*T_f_squared &
                 - 5.481717e-2*RH_squared + 1.22874e-3*T_f_squared*RH &
                 + 8.5282e-4*T_f*RH_squared - 1.99e-6*T_f_squared*RH_squared
    end if    
      
  end function NOAA_heat_index_2m


  !> Compute 2m Wet Bulb Globe Temperature (WBGT) 
  !> as defined in CMIP-7 data-request
  !> @param T_C Air temperature in Celsius at 2 m
  !> @param huss Specific humidity at 2 m (kg/kg)
  !> @param P Surface pressure in Pa
  !> @return WBGT in degrees Celsius
  pure elemental function wet_bulb_globe_temp_2m(Tk, huss, surface_pressure) result(wbgt)
    implicit none
    real, intent(in) :: Tk               ! Temperature in Kelvin
    real, intent(in) :: huss             ! Specific humidity (kg/kg)
    real, intent(in) :: surface_pressure ! Surface pressure in Pa
    real :: Tc                           ! Temperature in Celsius
    real :: e                            ! Vapor pressure (Pa)
    real :: wbgt                         ! WBGT in Celsius

    ! Convert temperature in Kelvin to Celcius
    Tc = Kelvin_to_Celsius(Tk)

    ! Compute vapor pressure e
    e = huss * surface_pressure * eps1

    ! Compute WBGT as defined in CMIP-7 data request 
    wbgt = 0.567 * Tc + 0.393 * (e/100.0) + 3.94

  end function wet_bulb_globe_temp_2m



  !===========================
  ! Humidex as calculated within ECCC (checked: 2026-03-30)
  !===========================
  pure elemental function humidex_index(Tair_K, Tdew_K) result(H)
    implicit none
    real, intent(in) :: Tair_K    ! Air temperature in Kelvin
    real, intent(in) :: Tdew_K    ! Dewpoint temperature in Kelvin
    real :: H                     ! Humidex in Celsius
    real :: Tair_C, e, h_add

    ! Function-local parameters
    real, parameter :: HUMIDEX_CONST = 0.5555
    real, parameter :: VP_CONST = 5417.7530
    real, parameter :: MIN_HUMIDEX_TEMP = 293.15  ! ~20°C in Kelvin


    if (Tair_K < MIN_HUMIDEX_TEMP) then 
      H = ieee_value(0.0, ieee_quiet_nan)
    else
      Tair_C = Kelvin_to_Celsius(Tair_K)  ! Convert air temperature to Celsius      
      e = 6.11 * exp(VP_CONST * ((1.0/273.15) - (1.0/Tdew_K)))
      h_add = HUMIDEX_CONST * (e - 10.0)
      H = Tair_C + h_add
    end if
  end function humidex_index


  !===========================
  ! Wind Chill as calculated within ECCC (checked: 2026-03-30)
  !===========================
  pure elemental function wind_chill_index(Tair_K, V10m_mps) result(W)
    implicit none
    real, intent(in) :: Tair_K     ! Air temperature in Kelvin
    real, intent(in) :: V10m_mps   ! Wind speed at 10 m in m/s
    real :: W                      ! Wind Chill in Celsius
    real :: Tair_C, V10m_kmh, Vpow

    ! Function-local parameters
    real, parameter :: MIN_WINDCHILL_TEMP = 273.15 ! 0°C in Kelvin
    real, parameter :: MIN_WINDCHILL_SPEED1 = 5.0  ! km/h
    real, parameter :: MIN_WINDCHILL_SPEED2 = 0.0  ! km/h

    ! Temperature threshold early exit 
    if (Tair_K > MIN_WINDCHILL_TEMP) then 
      W = ieee_value(0.0, ieee_quiet_nan)
      return 
    end if 

    Tair_C = Kelvin_to_Celsius(Tair_K)   ! Convert air temperature to Celsius
    V10m_kmh = speed_mps_to_kmh(V10m_mps)      ! Convert wind speed to km/h

    ! Branch structure to determine windchill calculations depending on wind speed
    if (V10m_kmh >= MIN_WINDCHILL_SPEED1) then
      Vpow = V10m_kmh**0.16
      W = 13.12 + 0.6215*Tair_C - 11.37*Vpow + 0.3965*Tair_C*Vpow
    else if (V10m_kmh > MIN_WINDCHILL_SPEED2) then
      W = Tair_C + ((-1.59 + 0.1345*Tair_C)/5.0) * V10m_kmh
    else
      W = Tair_C  ! Calm conditions which are very unlikely 
    end if
  end function wind_chill_index

end module surface_index
