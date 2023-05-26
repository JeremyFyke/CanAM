!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine gettemi2 (eairpak, esfcpak, ebiopak, eshipak, estkpak, efirpak, &
                     eairpal, esfcpal, ebiopal, eshipal, estkpal, efirpal, &
                     airlbl,  sfclbl,  biolbl,  shplbl,  stklbl,  firlbl,  &
                     nlon,nlat,incd,irefyr,kount,ijpak,nuan)
  !
  !     * april 17, 2015 - m.lazare.     cosmetic revision (same name kept)
  !     *                                to have "keeptim" common block
  !     *                                definition line in upper case,
  !     *                                so that "myrssti" does not conflict
  !     *                                with the cpp directive (compiler
  !     *                                warnings generated).
  !     * jun 18/2013 - k.vonsalzen. new version for gcm17+:
  !     *                            - add {sbio,sshi,obio,oshi,bbio,bshi}.
  !     * apr 20/2010 - k.vonsalzen. previous version gettem for gcm15i+.
  !
  !     * read-in transient emission data.
  !
  use msizes, only: ilat
  implicit none
  integer, intent(in) :: ijpak
  integer, intent(in) :: incd
  integer, intent(in) :: irefyr
  integer, intent(in) :: kount  !< Current model timestep \f$[unitless]\f$
  integer, intent(in) :: nlat
  integer, intent(in) :: nlon
  integer, intent(in) :: nuan

  !
  !     * 2d emission fields.
  !
  real, intent(inout), dimension(ijpak) :: eairpak !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: eairpal !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: esfcpak !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: esfcpal !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: ebiopak !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: ebiopal !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: eshipak !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: eshipal !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: estkpak !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: estkpal !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: efirpak !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: efirpal !< Variable description\f$[units]\f$
  !
  character(len=4), intent(in) :: airlbl !< Field label\f$[dimensionless]\f$
  character(len=4), intent(in) :: sfclbl !< Field label\f$[dimensionless]\f$
  character(len=4), intent(in) :: biolbl !< Field label\f$[dimensionless]\f$
  character(len=4), intent(in) :: shplbl !< Field label\f$[dimensionless]\f$
  character(len=4), intent(in) :: stklbl !< Field label\f$[dimensionless]\f$
  character(len=4), intent(in) :: firlbl !< Field label\f$[dimensionless]\f$
  !
  !     * work space
  !
  !--- mynode used to control i/o to stdout
  integer*4 :: mynode
  common /mpinfo/ mynode

  !--- local
  integer :: ib2p
  integer :: ib2n
  integer :: ijpakx
  integer :: ii
  integer, external :: nc4to8
  real :: w1
  real :: w2

  !----------------------------------------------------------------------
  !
  if (mynode == 0) then
    write(6, * )'    GETTEM: NEW CHEMISTRY FORCING REQUIRED'
  end if

  ijpakx = (nlon - 1) * ilat

  call transients_io_params(irefyr, 0, ib2n, ib2p, w1, w2, "GETTEM  ", .false.)
  !
  !     * get new boundary fields for next mid-month day.
  !
  if (incd == 0) then
    !
    !       * model is stationary.
    !
    if (kount == 0) then
      !
      !         * start-up time. read-in fields for average of month.
      !         * initialize target fields as well, although not used.
      !
      call getggbx(eairpal,nc4to8(airlbl),nuan,nlon,nlat,ib2n,1)
      call getggbx(esfcpal,nc4to8(sfclbl),nuan,nlon,nlat,ib2n,1)
      call getggbx(ebiopal,nc4to8(biolbl),nuan,nlon,nlat,ib2n,1)
      call getggbx(eshipal,nc4to8(shplbl),nuan,nlon,nlat,ib2n,1)
      call getggbx(estkpal,nc4to8(stklbl),nuan,nlon,nlat,ib2n,1)
      call getggbx(efirpal,nc4to8(firlbl),nuan,nlon,nlat,ib2n,1)

      do ii = 1,ijpakx
        eairpak(ii) = w1 * eairpal(ii) + w2 * eairpak(ii)
        esfcpak(ii) = w1 * esfcpal(ii) + w2 * esfcpak(ii)
        ebiopak(ii) = w1 * ebiopal(ii) + w2 * ebiopak(ii)
        eshipak(ii) = w1 * eshipal(ii) + w2 * eshipak(ii)
        estkpak(ii) = w1 * estkpal(ii) + w2 * estkpak(ii)
        efirpak(ii) = w1 * efirpal(ii) + w2 * efirpak(ii)
      end do
    end if
    !
  else
    !
    !       * the model is moving.
    !
    if (kount == 0) then
      !
      !         * start-up time. get fields for previous and target mid-month days.
      !
      rewind nuan
      call getggbx(eairpak,nc4to8(airlbl),nuan,nlon,nlat,ib2p,1)
      call getggbx(esfcpak,nc4to8(sfclbl),nuan,nlon,nlat,ib2p,1)
      call getggbx(ebiopak,nc4to8(biolbl),nuan,nlon,nlat,ib2p,1)
      call getggbx(eshipak,nc4to8(shplbl),nuan,nlon,nlat,ib2p,1)
      call getggbx(estkpak,nc4to8(stklbl),nuan,nlon,nlat,ib2p,1)
      call getggbx(efirpak,nc4to8(firlbl),nuan,nlon,nlat,ib2p,1)
      !
      rewind nuan
      call getggbx(eairpal,nc4to8(airlbl),nuan,nlon,nlat,ib2n,1)
      call getggbx(esfcpal,nc4to8(sfclbl),nuan,nlon,nlat,ib2n,1)
      call getggbx(ebiopal,nc4to8(biolbl),nuan,nlon,nlat,ib2n,1)
      call getggbx(eshipal,nc4to8(shplbl),nuan,nlon,nlat,ib2n,1)
      call getggbx(estkpal,nc4to8(stklbl),nuan,nlon,nlat,ib2n,1)
      call getggbx(efirpal,nc4to8(firlbl),nuan,nlon,nlat,ib2n,1)
      !
      do ii = 1,ijpakx
        eairpak(ii) = w1 * eairpal(ii) + w2 * eairpak(ii)
        esfcpak(ii) = w1 * esfcpal(ii) + w2 * esfcpak(ii)
        ebiopak(ii) = w1 * ebiopal(ii) + w2 * ebiopak(ii)
        eshipak(ii) = w1 * eshipal(ii) + w2 * eshipak(ii)
        estkpak(ii) = w1 * estkpal(ii) + w2 * estkpak(ii)
        efirpak(ii) = w1 * efirpal(ii) + w2 * efirpak(ii)
      end do
    else
      !
      !         * this is in the middle of a run.
      !
      rewind nuan
      !
      call getggbx(eairpal,nc4to8(airlbl),nuan,nlon,nlat,ib2n,1)
      call getggbx(esfcpal,nc4to8(sfclbl),nuan,nlon,nlat,ib2n,1)
      call getggbx(ebiopal,nc4to8(biolbl),nuan,nlon,nlat,ib2n,1)
      call getggbx(eshipal,nc4to8(shplbl),nuan,nlon,nlat,ib2n,1)
      call getggbx(estkpal,nc4to8(stklbl),nuan,nlon,nlat,ib2n,1)
      call getggbx(efirpal,nc4to8(firlbl),nuan,nlon,nlat,ib2n,1)
    end if
  end if

  return
end subroutine gettemi2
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
