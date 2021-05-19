subroutine sdmap(fil1,fil2,fiddn,fifrc,fivolw,fivola,fiphic,volgf, &
                 piddn,pifrc,piwetrc,pimas,pipsi,ilga,leva)
  !-----------------------------------------------------------------------
  !     purpose:
  !     --------
  !     mapping of pla size distribution onto picewise linear size
  !     distribution with doubling of volume between section boundaries
  !     for coagulation calculations.
  !
  !     history:
  !     --------
  !     * feb 10/2010 - k.vonsalzen   newly installed.
  !
  !-----------------------------------------------------------------------
  !
  use sdparm
  use fpdef
  !
  implicit none
  integer :: ik
  integer, intent(in) :: ilga
  integer :: is
  integer :: isc
  integer :: ist
  integer :: itri
  integer, intent(in) :: leva
  real :: r03
  !
  real, intent(in), dimension(ilga,leva,isaint) :: piddn !<
  real, intent(in), dimension(ilga,leva,isaint) :: piwetrc !<
  real, intent(in), dimension(ilga,leva,isaint) :: pimas !<
  real, intent(in), dimension(ilga,leva,isaint) :: pipsi !<
  real, intent(in), dimension(ilga,leva,isaint,kint) :: pifrc !<
  real(r8), intent(inout), dimension(ilga,leva,isfint) :: fil1 !<
  real(r8), intent(inout), dimension(ilga,leva,isfint) :: fil2 !<
  real, intent(out), dimension(ilga,leva) :: volgf !<
  real, intent(out), dimension(ilga,leva,isfint) :: fiddn !<
  real, intent(out), dimension(ilga,leva,isfint) :: fiphic !<
  real, intent(out), dimension(ilga,leva,isfintb) :: fivolw !<
  real, intent(out), dimension(ilga,leva,isfint,kint) :: fifrc !<
  real, intent(out), dimension(ilga,leva,isftri) :: fivola !<
  real, dimension(ilga,leva,isftri) :: term !<
  real, dimension(ilga,leva,isftri) :: fiphia0 !<
  real, dimension(ilga,leva) :: totm !<
  real, dimension(ilga,leva) :: totx !<
  real, dimension(ilga,leva) :: grwthf !<
  real, dimension(ilga,leva) :: dphit !<
  logical, dimension(ilga,leva) :: kok !<
  !
  !-----------------------------------------------------------------------
  !     * mass-weighted particle size growth factor. in the following,
  !     * it is applied to all size sections so that there are no
  !     * overlapping size sections for the wet size distribution. note
  !     * that the code currently does not permit different growth
  !     * factors for individual sections.
  !
  totm = 0.
  totx = 0.
  kok = .true.
  do is = 1,isaint
    where (abs(pipsi(:,:,is) - yna) > ytiny)
      totx(:,:) = totx(:,:) + max(piwetrc(:,:,is)/pidryrc(is),1.) &
                  * pimas(:,:,is)
      totm(:,:) = totm(:,:) + pimas(:,:,is)
    else where
      kok(:,:) = .false.
    end where
  end do
  grwthf = 1.
  where (totm > max(totx/ylarge,ytiny) .and. totx > ytiny &
      .and. kok)
    grwthf = max(totx/totm,1.)
  end where
  !
  dphit = log(grwthf)
  volgf = grwthf ** 3.
  !
  !     * particle size at lower boundary of each section and section
  !     * width.
  !
  do is = 1,isfintb
    fivolw(:,:,is) = fidryvb(is) * volgf(:,:)
  end do
  do is = 1,isfint
    fil1  (:,:,is) = fil1(:,:,is)/volgf(:,:)
    fil2  (:,:,is) = fil2(:,:,is)/volgf(:,:) ** 2
    fiphic(:,:,is) = fiphi(is)%vl + dphit(:,:) + .5 * coagp%dpstar
  end do
  !
  !     * copy pla parameters into corresponding arrays for coagulation
  !     * calculations.
  !
  isc = 0
  do is = 1,isaint
    do ist = 1,coagp%isec
      isc = isc + 1
      fiddn (:,:,isc)  = piddn (:,:,is)
      fifrc (:,:,isc,:) = pifrc (:,:,is,:)
    end do
  end do
  itri = 0
  do is = 1,isfint
    do ik = 1,is
      itri = itri + 1
      fiphia0(:,:,itri) = fiphib0(is,ik) + dphit(:,:)
    end do
  end do
  term = 3. * fiphia0
  fivola = exp(term)
  r03 = r0 ** 3
  fivola = r03 * fivola
  !
end subroutine sdmap
