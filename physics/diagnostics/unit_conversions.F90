!> \file unit_conversion
!> This module contains functions to convert physical units into each other
!> for instance Kelvin to Celsius or Fahrenheit, or speeds to different units. 

module unit_conversions
  use phys_consts, only: tfrez   ! freezing point of water
  
  implicit none
  private

  ! Functions to convert temperatures into different units
  public :: Kelvin_to_Celsius, Celsius_to_Kelvin
  public :: Kelvin_to_Fahrenheit, Fahrenheit_to_Kelvin
  public :: Celsius_to_Fahrenheit, Fahrenheit_to_Celsius

  ! Functions to convert wind speed into different units
  public :: speed_mps_to_kmh, speed_mps_to_mph
  public :: speed_kmh_to_mps, speed_mph_to_mps
  public :: speed_kmh_to_mph, speed_mph_to_kmh

  !===========================
  ! Module-level constants
  !===========================
  ! For temperature conversion
  real, parameter, private :: F_to_C = 5.0/9.0  ! Fahrenheit to Celsius slope in conversion
  real, parameter, private :: C_to_F = 9.0/5.0  ! Celsius to Fahrenheit slope in conversion 
  real, parameter, private :: F_offset = 32.0   ! Fahrenheit offset for 0 Celsius

  ! For speed conversions
  real, parameter, private :: MPS_TO_KMH = 3.6
  real, parameter, private :: MPS_TO_MPH = 2.2369362920544
  real, parameter, private :: KMH_TO_MPS = 1.0 / MPS_TO_KMH
  real, parameter, private :: MPH_TO_MPS = 1.0 / MPS_TO_MPH
  real, parameter, private :: KMH_TO_MPH = MPS_TO_MPH / MPS_TO_KMH
  real, parameter, private :: MPH_TO_KMH = MPS_TO_KMH / MPS_TO_MPH  

contains

  !=========================== 
  ! Temperature converions 
  !===========================

  !===========================
  ! Kelvin <-> Celsius
  !===========================

  pure elemental function Kelvin_to_Celsius(Tk) result(Tc)
    implicit none
    real, intent(in) :: Tk      ! Temperature in Kelvin
    real :: Tc                  ! Temperature in Celsius
    Tc = Tk - tfrez
  end function Kelvin_to_Celsius

  pure elemental function Celsius_to_Kelvin(Tc) result(Tk)
    implicit none
    real, intent(in) :: Tc      ! Temperature in Celsius
    real :: Tk                  ! Temperature in Kelvin
    Tk = Tc + tfrez
  end function Celsius_to_Kelvin

  !===========================
  ! Celsius <-> Fahrenheit
  !===========================

  pure elemental function Celsius_to_Fahrenheit(Tc) result(Tf)
    implicit none
    real, intent(in) :: Tc      ! Temperature in Celsius
    real :: Tf                  ! Temperature in Fahrenheit
    Tf = Tc * C_to_F + F_offset
  end function Celsius_to_Fahrenheit

  pure elemental function Fahrenheit_to_Celsius(Tf) result(Tc)
    implicit none
    real, intent(in) :: Tf      ! Temperature in Fahrenheit
    real :: Tc                  ! Temperature in Celsius
    Tc = (Tf - F_offset) * F_to_C
  end function Fahrenheit_to_Celsius

  !===========================
  ! Kelvin <-> Fahrenheit
  !===========================

  pure elemental function Kelvin_to_Fahrenheit(Tk) result(Tf)
    implicit none
    real, intent(in) :: Tk      ! Temperature in Kelvin
    real :: Tf                  ! Temperature in Fahrenheit
    Tf = (Tk - tfrez) * C_to_F + F_offset
  end function Kelvin_to_Fahrenheit

  pure elemental function Fahrenheit_to_Kelvin(Tf) result(Tk)
    implicit none
    real, intent(in) :: Tf      ! Temperature in Fahrenheit
    real :: Tk                  ! Temperature in Kelvin
    Tk = (Tf - F_offset) * F_to_C + tfrez
  end function Fahrenheit_to_Kelvin

  !===========================
  ! Speed converions
  !===========================

  !===========================
  ! m/s <-> km/h
  !===========================

  pure elemental function speed_mps_to_kmh(speed) result(kmh)
    implicit none
    real, intent(in) :: speed
    real :: kmh
    kmh = speed * MPS_TO_KMH
  end function speed_mps_to_kmh

  pure elemental function speed_kmh_to_mps(speed) result(mps)
    implicit none
    real, intent(in) :: speed
    real :: mps
    mps = speed * KMH_TO_MPS
  end function speed_kmh_to_mps
  
  !===========================
  ! m/s <-> mph
  !===========================

  pure elemental function speed_mps_to_mph(speed) result(mph)
    implicit none
    real, intent(in) :: speed
    real :: mph
    mph = speed * MPS_TO_MPH
  end function speed_mps_to_mph
  
  pure elemental function speed_mph_to_mps(speed) result(mps)
    implicit none
    real, intent(in) :: speed
    real :: mps
    mps = speed * MPH_TO_MPS
  end function speed_mph_to_mps

  !===========================
  ! km/h <-> mph
  !===========================

  pure elemental function speed_kmh_to_mph(speed) result(mph)
    implicit none
    real, intent(in) :: speed
    real :: mph
    mph = speed * KMH_TO_MPH
  end function speed_kmh_to_mph

  pure elemental function speed_mph_to_kmh(speed) result(kmh)
    implicit none
    real, intent(in) :: speed
    real :: kmh
    kmh = speed * MPH_TO_KMH
  end function speed_mph_to_kmh

end module unit_conversions
