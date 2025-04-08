subroutine classic_init(nu,varname,pak,iyear,nlon,nlat,ijpak)
  !
  !     * Oct 18, 2023 - E.Chan.   New routine to read in CLASSIC input from files for a specific year.
  !                                Variables supported include population density, 
  !                                nitrogen fertilizer and deposition.
  !
  !                                Note that this routine assumes that the input file contains
  !                                data spanning the years 1850 to 2014, which are
  !                                explicitly checked in the code, so these may need to be changed
  !                                if more years are added to the input file.
  !        
  !                                Note also that the relevant switches are read in from
  !                                the classic_settings file.
  !
  !     * Read in population density, nitrogen fertilizer or deposition.
  !
  use classicParams, only : c_switch
  !
  implicit none
  !
  real, intent(out), dimension(ijpak) :: pak
  !
  character(*), intent(in) :: varname
  !
  integer, intent(in) :: nu
  integer, intent(in) :: iyear
  integer, intent(in) :: nlon
  integer, intent(in) :: nlat
  integer, intent(in) :: ijpak
  !
  !     * local data.
  !
  integer :: timestamp
  integer :: nc4to8
  integer :: fixed_year
  logical :: switch
  !
  !----------------------------------------------------------------------

  ! Get the switch that controls reading input for either the current year or for a fixed year.

  select case (varname)
  case ('POPD')
    switch=c_switch%transientPOPD
    fixed_year=c_switch%fixedYearPOPD
  case ('NFER')
    if (.not. c_switch%Ncycle_on) return
    switch=c_switch%transientFER
    fixed_year=c_switch%fixedYearFER
  case ('NDEP')
    if (.not. c_switch%Ncycle_on) return
    switch=c_switch%transientDEP
    fixed_year=c_switch%fixedYearDEP
  end select

  ! Timestamps are YYYYMM where MM=01 for all years.

  if (switch) then
    ! Current year.
    timestamp = iyear * 100 + 1 
  else
    ! Fixed year.
    timestamp = fixed_year * 100 + 1
  end if

  ! If any time stamp is greater than 210001 than set it to
  ! 210001 so that after 2100 the values DON'T CHANGE.

  if (timestamp > 210001) then
    timestamp = 210001
  end if

  ! If any time stamp is less than 185001 then set it to
  ! 185001 so that before 1850 the values read are for 1850.

  if (timestamp < 185001) then
    timestamp = 185001
  end if

  call getggbx(pak,nc4to8(varname),nu,nlon,nlat,timestamp,1)

  close(nu)

  return
end subroutine classic_init
