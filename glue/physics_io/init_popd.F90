subroutine init_popd(nupopd,popdpak,iyear,nlon,nlat,ijpak,gg)
  !
  !     * Jun 21, 2023 - E.Chan.   New routine to read in CLASSIC population density for the given year.
  !
  !                                Note that this routine assumes that the input file contains
  !                                data spanning the years 1850 to 2014, which are
  !                                explicitly checked in the code, so these may need to be changed
  !                                if more years are added to the input file.
  !        
  !                                Note also that transientPOPD and fixedYearPOPD is read in from
  !                                the classic_settings file.
  !
  !     * Read in population density.
  !
  use ctemStateVars, only : c_switch
  !
  implicit none
  !
  real, intent(out), dimension(ijpak) :: popdpak
  !
  real, intent(in) :: gg( * )
  !
  integer, intent(in) :: nupopd
  integer, intent(in) :: iyear
  integer, intent(in) :: nlon
  integer, intent(in) :: nlat
  integer, intent(in) :: ijpak
  !
  !     * local data.
  !
  integer :: timestamp
  integer :: nc4to8
  !
  !----------------------------------------------------------------------
  !
  !     * Timestamps are YYYYMM where MM=01 for all years.
  !
  if (c_switch%transientPOPD) then
    ! Get current year population density.
    timestamp = iyear * 100 + 1 
  else
    ! Get population density a particular year, lndcvrmod.
    timestamp = c_switch%fixedYearPOPD * 100 + 1   ! 1 for Jan
  end if
   
  ! If any time stamp is greater than 201401 than set it to
  ! 201401 so that after 2014 the density DOESN'T CHANGE.
   
  if (timestamp > 201401) then
    timestamp = 201401
  end if
   
  ! If any time stamp is less than 185001 then set it to
  ! 185001 so that before 1850 the density used is that of 1850.
   
  if (timestamp < 185001) then
    timestamp = 185001
  end if

  call getggbx(popdpak,nc4to8("POPD"),nupopd,nlon,nlat,timestamp,1,gg)
   
  close(nupopd)

  return
end
