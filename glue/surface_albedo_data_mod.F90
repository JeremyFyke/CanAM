 module surface_albedo_data
  implicit none
  ! This module contains the data for the general surface albedo, as well
  ! as the snow albedo and tranmissivity lookup tables.
  
  ! Lookup table for surface albedo that has dependence on optical depth, 
  ! zenith angle, windspeed and ocean chlorophyl for each of 4 solar bands.

  !--- table dimensions
  ! nb ...number of bands
  !       4 currently 0.20-0.69, 0.69-1.19, 1.19-2.38, 2.38-4.00 um
  ! nt ...number of aerosol/cloud optical depths
  ! ns ...number of solar zenith angles
  ! nw ...number of wind speeds
  ! nc ...number of chlorophyll concentration values
  integer, parameter :: nsbnd = 4
  integer, parameter :: nchlp = 5
  integer, parameter :: nsza  = 15
  integer, parameter :: naopt = 16
  integer, parameter :: nwnds = 7
  !
  !       * salbcom communicates info about the type of surface albedo
  !       * calculation to be used. currently
  !       * ksalb = 0...surface albedo is calculated in class_
  !       * ksalb = 1...surface albedo is calculated from a lookup table
  !       * ksalb = 2...surface albedo is calculated from a formula
  integer :: ksalb
  !
  !       * surface albedo lookup table used when ksalb=1
  real, dimension(nsbnd, nchlp, nwnds, nsza, naopt) :: albedo_table
  integer :: init_table = 0
    !       * salbcom communicates info about the type of surface albedo
    !       * calculation to be used. currently
    !       * ksalb = 0...surface albedo is calculated in class_
    !       * ksalb = 1...surface albedo is calculated from a lookup table
    !       * ksalb = 2...surface albedo is calculated from a formula
  ! Lookup tables for each band in the CCCma solar radiative transfer model
  ! for snow albedo and tranmissivity. 
  ! For both variables there are two tables one for incident direct beam radiation
  ! and diffuse radiation.  The tables are a function of the cosine of solar zenith angle,
  ! underlying surface albedo, snow water equivalent, snow grain size and black carbon
  ! concentration.  The data in the file has been unrolled into a 1xn vector
  ! of values which needs to be reshaped into five dimensional arrays. 
  
  !--- Table dimensions
  ! nsmu ... number of cosine of the solar zenith angle
  ! nsfa ... number of surface albedos
  ! nbc  ... number of black carbon concentrations
  ! nsgs ... number of snow grain sizes
  ! nswe ... number of snow water equivalents
  ! nbnd ... number of solar radiation bands

  integer, parameter :: nsmu = 10
  integer, parameter :: nsfa = 11
  integer, parameter :: nbc  = 20
  integer, parameter :: nsgs = 10
  integer, parameter :: nswe = 11
  integer, parameter :: nbnd = 4
  
  ! need four look up tables.
  real, dimension(nbc,nswe,nsgs,nsmu,nsfa,nbnd) :: albdif
  real, dimension(nbc,nswe,nsgs,nsmu,nsfa,nbnd) :: albdir
  real, dimension(nbc,nswe,nsgs,nsmu,nsfa,nbnd) :: trandif
  real, dimension(nbc,nswe,nsgs,nsmu,nsfa,nbnd) :: trandir
  
  integer :: snow_alb_lut_init  = 0
  integer :: snow_tran_lut_init = 0
  
 end module surface_albedo_data
