subroutine getcteman2(nuan,wetfpat,wetspat,lightpak,soilphpak, &
                      nlon,nlat,ijpak)
  !
  !     * Jun 19/2023 - E.Chan. Revised to read all 12 months of lightning LGT1 
  !
  !     * Nov 02/2021 - E.Chan. Based on getcteman and revised to 
  !                             read input consistent with CLASSIC:
  !                               - 8 slope-based wetland fractions 
  !                               - wetland fractions may be tiled
  !
  !     * feb 26/2018 - v.arora remove reading of wetf (prescribed
  !                             wetland fraction and set it to zero)
  !                             read in lightning lgt1 (lis/otd lightning)
  !
  !     * feb 23/2018 - v.arora remove reading of prob. of fire
  !                             due to humans & fire extn. prob.
  !
  !     * mar 01/2016 - m.lazare. new version for gcm19:
  !     *                         read in ctem invariant fields.
  !
  !     * read in ctem invariant fields.
  !
  use psizes_19, only : ntld, nslopes

  implicit none
  !
  !     * fields read:
  !
  real, intent(out), dimension(ijpak,ntld)         :: wetfpat
  real, intent(out), dimension(ijpak,ntld,nslopes) :: wetspat
  real, intent(out), dimension(ijpak,12)           :: lightpak
  real, intent(out), dimension(ijpak)              :: soilphpak
  !
  integer, intent(in) :: nlon
  integer, intent(in) :: nlat
  integer, intent(in) :: ijpak
  integer, intent(in) :: nuan
  !
  !     * local data.
  !
  integer :: l,m,n
  integer :: lindex(nslopes)
  integer :: nc4to8
  integer :: machine
  integer :: intsize
  integer :: ibuf
  integer :: idat
  integer :: maxx
  logical :: ok
  real :: light2pak(ijpak,12)

  common /icom/ ibuf(8),idat(1)
  common /machtyp/ machine, intsize
  !----------------------------------------------------------------------
  maxx = ( nlon * nlat + 8) * machine
  !
  !     * read some time-invariant quantities from ctems an file, nucteman
  !
  !     * specified wetland fraction.
  !
  !     call recget(nuan,nc4to8("LABL"),-1,nc4to8("LABL"),-1,ibuf,maxx,ok)
  !     call getggbx(wetfpak,nc4to8("WETF"),nuan,nlon,nlat,1,1)
  !     IF (.NOT. OK) CALL XIT('GETCTEMAN',-3)
  wetfpat(:,:) = 0

  !
  !     * Slope based wetland fraction. Note that there are 2 superlabels.
  !
  call recget(nuan,nc4to8("LABL"), - 1,nc4to8("LABL"), - 1,ibuf,maxx,ok)
  call recget(nuan,nc4to8("LABL"), - 1,nc4to8("LABL"), - 1,ibuf,maxx,ok)
  if (.not. ok) call xit('GETCTEMAN2', - 1)

  ! Construct level indices to support reading in of tiled input
  ! (similar to what is done in hydlabt).

  if (ntld==1) then
    do l=1,nslopes
      lindex(l)=l
    end do
  else
    n=0
    do l=1,nslopes
      do m=1,ntld
        n         = n+1
        lindex(n) = 1000*l + m
      end do
    end do
  end if

  ! Read fractions.

  do l = 1, nslopes
    do m = 1, ntld
      call getggbx(wetspat(1,m,l),nc4to8("WETS"),nuan,nlon,nlat,1,lindex(l))
    end do
  end do

  ! Read lightning frequency for all 12 months.

  call recget(nuan,nc4to8("LABL"), - 1,nc4to8("LABL"), - 1,ibuf,maxx,ok)
  if (.not. ok) call xit('GETCTEMAN2', - 2)

  do n = 1, 12
    call getggbx(lightpak(1,n),nc4to8("LGT1"),nuan,nlon,nlat,n,1)
  end do

  ! Read the second lightning frequency data into a dummy location
  call recget(nuan,nc4to8("LABL"), - 1,nc4to8("LABL"), - 1,ibuf,maxx,ok)
  if (.not. ok)                           call xit('GETCTEMAN2', - 5)

  do n = 1, 12
    call getggbx(light2pak(1,n),nc4to8("LGT2"),nuan,nlon,nlat,n,1)
  end do

  ! Read in soil ph
  call recget(nuan,nc4to8("LABL"), - 1,nc4to8("LABL"), - 1,ibuf,maxx,ok)
  if (.not. ok)                           call xit('GETCTEMAN2', - 5)
  call getggbx(soilphpak,nc4to8("SOPH"),nuan,nlon,nlat,1,1)

  close(nuan)

  return
end
