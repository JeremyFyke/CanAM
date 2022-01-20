subroutine init_pfts(nlu,newfrac,prefrac,iyear, &
                     lndcvrmod,lndcvr_offset, &
                     lctem,icc,ntld,nlon,nlat,ijpak,gg)
  !
  !     * Oct 26, 2021 - E.Chan.   New routine based on ctem_init.F90 to read in 
  !                                CLASSIC plant functional types (fractional coverage
  !                                for each PFT) for both the current and the next year.
  !
  !                                Note that this routine assumes that the input file contains
  !                                annual PFTs spanning the years 1850 to 2015, which are 
  !                                explicitly checked in the code, so these may need to be changed
  !                                if more years are added to the input file.
  implicit none
  !
  integer, intent(in) :: nlu ! i/o unit number for file that contains land cover + may be other variables
  !
  !     * output fields:
  !
  real, intent(inout), dimension(ijpak,ntld,icc) :: newfrac
  real, intent(in), dimension(ijpak,ntld,icc) :: prefrac
  !
  !     * rest.
  !
  integer, intent(in), dimension(icc) :: lctem

  !integer*4 :: mynode
  !common /mpinfo/ mynode
  !
  !     * i/o work array.
  !
  real, intent(in) :: gg( * )
  !
  integer, intent(in) :: iyear ! compressed time year    (... -2, -1, 0, 1, 2....)
  !
  integer, intent(in) :: lndcvrmod
  integer, intent(in) :: lndcvr_offset
  integer :: timestamp1
  integer :: timestamp2
  integer :: nc4to8
  integer, intent(in) :: ijpak
  integer, intent(in) :: ntld
  integer :: k
  integer :: m
  integer, intent(in) :: nlon
  integer, intent(in) :: nlat
  integer, intent(in) :: icc
  !
  !-----------------------------------------------------------------------------
  !     * Timestamps are YYYYMM where MM=01 for all years.
  !
  if (lndcvrmod == 12345) then
    !
    timestamp1 = (iyear + lndcvr_offset) * 100 + 1 ! current year land cover
    timestamp2 = timestamp1 + 100                  ! next year land cover
  else
    !
    !        *  Get land cover for the particular year, lndcvrmod. 
    !        *  Both time stamps are same because when running CLASSIC for a
    !        *  GIVEN YEAR OVER AND OVER AGAIN WE DON'T WANT ANY LAND USE CHANGE
    !        *  to be happening.
    !
    timestamp1 = lndcvrmod * 100 + 1   ! 1 for Jan
    timestamp2 = timestamp1
  end if
  !
  !     * If any time stamp is greater than 201501 than set it to
  !     * 201501 so that after 2015 the land cover * DOESN'T CHANGE.
  !
  if (timestamp1 > 201501) then
    timestamp1 = 201501
  end if
  if (timestamp2 > 210012) then
    timestamp2 = 210012
  end if
  !
  !     * If any time stamp is less than 185001 then set it to
  !     * 185001 so that before 1850 the land cover used is that of 1850.
  !
  if (timestamp1 < 185001) then
    timestamp1 = 185001
  end if
  if (timestamp2 < 185001) then
    timestamp2 = 185001
  end if
  !
  !     * Extract land cover data for the current and the next year.
  !
  rewind nlu
  do k = 1, icc
    do m = 1, ntld
      call getggbx(prefrac(1,m,k),nc4to8("FRAC"),nlu,nlon,nlat, &
                   timestamp1,lctem(k),gg)
    end do
  end do
  !
  if (lndcvrmod == 12345 .and. timestamp1 /= timestamp2) then
    do k = 1, icc
      do m = 1, ntld
        call getggbx(newfrac(1,m,k),nc4to8("FRAC"),nlu,nlon,nlat, &
                     timestamp2,lctem(k),gg)
      end do
    end do
  else
    newfrac(:,:,:) = prefrac(:,:,:)
  end if

  return
end
