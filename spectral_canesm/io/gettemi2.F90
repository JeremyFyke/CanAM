!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine gettemi2 (sairpak,ssfcpak,sbiopak,sshipak, &
                     sstkpak,sfirpak,sairpal,ssfcpal, &
                     sbiopal,sshipal,sstkpal,sfirpal, &
                     oairpak,osfcpak,obiopak,oshipak, &
                     ostkpak,ofirpak,oairpal,osfcpal, &
                     obiopal,oshipal,ostkpal,ofirpal, &
                     bairpak,bsfcpak,bbiopak,bshipak, &
                     bstkpak,bfirpak,bairpal,bsfcpal, &
                     bbiopal,bshipal,bstkpal,bfirpal, &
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
  real, intent(inout), dimension(ijpak) :: sairpak !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: sairpal !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: ssfcpak !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: ssfcpal !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: sbiopak !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: sbiopal !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: sshipak !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: sshipal !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: sstkpak !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: sstkpal !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: sfirpak !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: sfirpal !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: oairpak !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: oairpal !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: osfcpak !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: osfcpal !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: obiopak !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: obiopal !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: oshipak !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: oshipal !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: ostkpak !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: ostkpal !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: ofirpak !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: ofirpal !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: bairpak !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: bairpal !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: bsfcpak !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: bsfcpal !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: bbiopak !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: bbiopal !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: bshipak !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: bshipal !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: bstkpak !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: bstkpal !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: bfirpak !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ijpak) :: bfirpal !< Variable description\f$[units]\f$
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
      call getggbx(sairpal,nc4to8("SAIR"),nuan,nlon,nlat,ib2n,1)
      call getggbx(ssfcpal,nc4to8("SSFC"),nuan,nlon,nlat,ib2n,1)
      call getggbx(sbiopal,nc4to8("SBIO"),nuan,nlon,nlat,ib2n,1)
      call getggbx(sshipal,nc4to8("SSHP"),nuan,nlon,nlat,ib2n,1)
      call getggbx(sstkpal,nc4to8("SSTK"),nuan,nlon,nlat,ib2n,1)
      call getggbx(sfirpal,nc4to8("SFIR"),nuan,nlon,nlat,ib2n,1)
      call getggbx(bairpal,nc4to8("BAIR"),nuan,nlon,nlat,ib2n,1)
      call getggbx(bsfcpal,nc4to8("BSFC"),nuan,nlon,nlat,ib2n,1)
      call getggbx(bbiopal,nc4to8("BBIO"),nuan,nlon,nlat,ib2n,1)
      call getggbx(bshipal,nc4to8("BSHP"),nuan,nlon,nlat,ib2n,1)
      call getggbx(bstkpal,nc4to8("BSTK"),nuan,nlon,nlat,ib2n,1)
      call getggbx(bfirpal,nc4to8("BFIR"),nuan,nlon,nlat,ib2n,1)
      call getggbx(oairpal,nc4to8("OAIR"),nuan,nlon,nlat,ib2n,1)
      call getggbx(osfcpal,nc4to8("OSFC"),nuan,nlon,nlat,ib2n,1)
      call getggbx(obiopal,nc4to8("OBIO"),nuan,nlon,nlat,ib2n,1)
      call getggbx(oshipal,nc4to8("OSHP"),nuan,nlon,nlat,ib2n,1)
      call getggbx(ostkpal,nc4to8("OSTK"),nuan,nlon,nlat,ib2n,1)
      call getggbx(ofirpal,nc4to8("OFIR"),nuan,nlon,nlat,ib2n,1)

      do ii = 1,ijpakx
        sairpak(ii) = w1 * sairpal(ii) + w2 * sairpak(ii)
        ssfcpak(ii) = w1 * ssfcpal(ii) + w2 * ssfcpak(ii)
        sbiopak(ii) = w1 * sbiopal(ii) + w2 * sbiopak(ii)
        sshipak(ii) = w1 * sshipal(ii) + w2 * sshipak(ii)
        sstkpak(ii) = w1 * sstkpal(ii) + w2 * sstkpak(ii)
        sfirpak(ii) = w1 * sfirpal(ii) + w2 * sfirpak(ii)
        oairpak(ii) = w1 * oairpal(ii) + w2 * oairpak(ii)
        osfcpak(ii) = w1 * osfcpal(ii) + w2 * osfcpak(ii)
        obiopak(ii) = w1 * obiopal(ii) + w2 * obiopak(ii)
        oshipak(ii) = w1 * oshipal(ii) + w2 * oshipak(ii)
        ostkpak(ii) = w1 * ostkpal(ii) + w2 * ostkpak(ii)
        ofirpak(ii) = w1 * ofirpal(ii) + w2 * ofirpak(ii)
        bairpak(ii) = w1 * bairpal(ii) + w2 * bairpak(ii)
        bsfcpak(ii) = w1 * bsfcpal(ii) + w2 * bsfcpak(ii)
        bbiopak(ii) = w1 * bbiopal(ii) + w2 * bbiopak(ii)
        bshipak(ii) = w1 * bshipal(ii) + w2 * bshipak(ii)
        bstkpak(ii) = w1 * bstkpal(ii) + w2 * bstkpak(ii)
        bfirpak(ii) = w1 * bfirpal(ii) + w2 * bfirpak(ii)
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
      call getggbx(sairpak,nc4to8("SAIR"),nuan,nlon,nlat,ib2p,1)
      call getggbx(ssfcpak,nc4to8("SSFC"),nuan,nlon,nlat,ib2p,1)
      call getggbx(sbiopak,nc4to8("SBIO"),nuan,nlon,nlat,ib2p,1)
      call getggbx(sshipak,nc4to8("SSHP"),nuan,nlon,nlat,ib2p,1)
      call getggbx(sstkpak,nc4to8("SSTK"),nuan,nlon,nlat,ib2p,1)
      call getggbx(sfirpak,nc4to8("SFIR"),nuan,nlon,nlat,ib2p,1)
      call getggbx(bairpak,nc4to8("BAIR"),nuan,nlon,nlat,ib2p,1)
      call getggbx(bsfcpak,nc4to8("BSFC"),nuan,nlon,nlat,ib2p,1)
      call getggbx(bbiopak,nc4to8("BBIO"),nuan,nlon,nlat,ib2p,1)
      call getggbx(bshipak,nc4to8("BSHP"),nuan,nlon,nlat,ib2p,1)
      call getggbx(bstkpak,nc4to8("BSTK"),nuan,nlon,nlat,ib2p,1)
      call getggbx(bfirpak,nc4to8("BFIR"),nuan,nlon,nlat,ib2p,1)
      call getggbx(oairpak,nc4to8("OAIR"),nuan,nlon,nlat,ib2p,1)
      call getggbx(osfcpak,nc4to8("OSFC"),nuan,nlon,nlat,ib2p,1)
      call getggbx(obiopak,nc4to8("OBIO"),nuan,nlon,nlat,ib2p,1)
      call getggbx(oshipak,nc4to8("OSHP"),nuan,nlon,nlat,ib2p,1)
      call getggbx(ostkpak,nc4to8("OSTK"),nuan,nlon,nlat,ib2p,1)
      call getggbx(ofirpak,nc4to8("OFIR"),nuan,nlon,nlat,ib2p,1)
      !
      rewind nuan
      call getggbx(sairpal,nc4to8("SAIR"),nuan,nlon,nlat,ib2n,1)
      call getggbx(ssfcpal,nc4to8("SSFC"),nuan,nlon,nlat,ib2n,1)
      call getggbx(sbiopal,nc4to8("SBIO"),nuan,nlon,nlat,ib2n,1)
      call getggbx(sshipal,nc4to8("SSHP"),nuan,nlon,nlat,ib2n,1)
      call getggbx(sstkpal,nc4to8("SSTK"),nuan,nlon,nlat,ib2n,1)
      call getggbx(sfirpal,nc4to8("SFIR"),nuan,nlon,nlat,ib2n,1)
      call getggbx(bairpal,nc4to8("BAIR"),nuan,nlon,nlat,ib2n,1)
      call getggbx(bsfcpal,nc4to8("BSFC"),nuan,nlon,nlat,ib2n,1)
      call getggbx(bbiopal,nc4to8("BBIO"),nuan,nlon,nlat,ib2n,1)
      call getggbx(bshipal,nc4to8("BSHP"),nuan,nlon,nlat,ib2n,1)
      call getggbx(bstkpal,nc4to8("BSTK"),nuan,nlon,nlat,ib2n,1)
      call getggbx(bfirpal,nc4to8("BFIR"),nuan,nlon,nlat,ib2n,1)
      call getggbx(oairpal,nc4to8("OAIR"),nuan,nlon,nlat,ib2n,1)
      call getggbx(osfcpal,nc4to8("OSFC"),nuan,nlon,nlat,ib2n,1)
      call getggbx(obiopal,nc4to8("OBIO"),nuan,nlon,nlat,ib2n,1)
      call getggbx(oshipal,nc4to8("OSHP"),nuan,nlon,nlat,ib2n,1)
      call getggbx(ostkpal,nc4to8("OSTK"),nuan,nlon,nlat,ib2n,1)
      call getggbx(ofirpal,nc4to8("OFIR"),nuan,nlon,nlat,ib2n,1)
      !
      do ii = 1,ijpakx
        sairpak(ii) = w1 * sairpal(ii) + w2 * sairpak(ii)
        ssfcpak(ii) = w1 * ssfcpal(ii) + w2 * ssfcpak(ii)
        sbiopak(ii) = w1 * sbiopal(ii) + w2 * sbiopak(ii)
        sshipak(ii) = w1 * sshipal(ii) + w2 * sshipak(ii)
        sstkpak(ii) = w1 * sstkpal(ii) + w2 * sstkpak(ii)
        sfirpak(ii) = w1 * sfirpal(ii) + w2 * sfirpak(ii)
        oairpak(ii) = w1 * oairpal(ii) + w2 * oairpak(ii)
        osfcpak(ii) = w1 * osfcpal(ii) + w2 * osfcpak(ii)
        obiopak(ii) = w1 * obiopal(ii) + w2 * obiopak(ii)
        oshipak(ii) = w1 * oshipal(ii) + w2 * oshipak(ii)
        ostkpak(ii) = w1 * ostkpal(ii) + w2 * ostkpak(ii)
        ofirpak(ii) = w1 * ofirpal(ii) + w2 * ofirpak(ii)
        bairpak(ii) = w1 * bairpal(ii) + w2 * bairpak(ii)
        bsfcpak(ii) = w1 * bsfcpal(ii) + w2 * bsfcpak(ii)
        bbiopak(ii) = w1 * bbiopal(ii) + w2 * bbiopak(ii)
        bshipak(ii) = w1 * bshipal(ii) + w2 * bshipak(ii)
        bstkpak(ii) = w1 * bstkpal(ii) + w2 * bstkpak(ii)
        bfirpak(ii) = w1 * bfirpal(ii) + w2 * bfirpak(ii)
      end do
    else
      !
      !         * this is in the middle of a run.
      !
      rewind nuan
      !
      call getggbx(sairpal,nc4to8("SAIR"),nuan,nlon,nlat,ib2n,1)
      call getggbx(ssfcpal,nc4to8("SSFC"),nuan,nlon,nlat,ib2n,1)
      call getggbx(sbiopal,nc4to8("SBIO"),nuan,nlon,nlat,ib2n,1)
      call getggbx(sshipal,nc4to8("SSHP"),nuan,nlon,nlat,ib2n,1)
      call getggbx(sstkpal,nc4to8("SSTK"),nuan,nlon,nlat,ib2n,1)
      call getggbx(sfirpal,nc4to8("SFIR"),nuan,nlon,nlat,ib2n,1)
      call getggbx(bairpal,nc4to8("BAIR"),nuan,nlon,nlat,ib2n,1)
      call getggbx(bsfcpal,nc4to8("BSFC"),nuan,nlon,nlat,ib2n,1)
      call getggbx(bbiopal,nc4to8("BBIO"),nuan,nlon,nlat,ib2n,1)
      call getggbx(bshipal,nc4to8("BSHP"),nuan,nlon,nlat,ib2n,1)
      call getggbx(bstkpal,nc4to8("BSTK"),nuan,nlon,nlat,ib2n,1)
      call getggbx(bfirpal,nc4to8("BFIR"),nuan,nlon,nlat,ib2n,1)
      call getggbx(oairpal,nc4to8("OAIR"),nuan,nlon,nlat,ib2n,1)
      call getggbx(osfcpal,nc4to8("OSFC"),nuan,nlon,nlat,ib2n,1)
      call getggbx(obiopal,nc4to8("OBIO"),nuan,nlon,nlat,ib2n,1)
      call getggbx(oshipal,nc4to8("OSHP"),nuan,nlon,nlat,ib2n,1)
      call getggbx(ostkpal,nc4to8("OSTK"),nuan,nlon,nlat,ib2n,1)
      call getggbx(ofirpal,nc4to8("OFIR"),nuan,nlon,nlat,ib2n,1)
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
