subroutine cornmi (resm,resn,corm,corn,bnum,bmass,drydn, &
                   ismin,ismax,phiss,dphis,ilga,leva,isec)
  !-----------------------------------------------------------------------
  !     purpose:
  !     --------
  !     check and correct number and mass in each section of the size
  !     disributions in order to avoid invalid inputs to microphysics
  !     and/or chemistry calculations. this subroutine should be used
  !     for internally mixed aerosol species. in contrast to externally
  !     mixed aerosol, this subroutine will adjust the aerosol number
  !     concentration, if necessary.
  !
  !     history:
  !     --------
  !     * mar 08/2007 - k.vonsalzen   split code for ext. and int.
  !     *                             mixtures (based on cornm)
  !     * apr 07/2006 - k.vonsalzen   completely revised for use with
  !     *                             internally and externally mixed
  !     *                             types of aerosols.
  !     * dec 11/2005 - k.vonsalzen   new.
  !
  !-----------------------------------------------------------------------
  !
  use sdparm
  !
  implicit none
  real :: acnst
  real :: amasst
  real :: anumt
  integer :: iboff
  integer :: il
  integer :: is
  integer :: l
  real :: onethird
  real :: r0p
  real :: rat0
  real :: ratr
  real :: termt
  !
  real, intent(out), dimension(ilga,leva) :: resm !<
  real, intent(out), dimension(ilga,leva) :: resn !<
  real, intent(out), dimension(ilga,leva) :: corm !<
  real, intent(out), dimension(ilga,leva) :: corn !<
  real, intent(inout), dimension(ilga,leva,isec) :: bnum !<
  real, intent(inout), dimension(ilga,leva,isec) :: bmass !<
  real, intent(in), dimension(ilga,leva,isec) :: drydn !<
  real, intent(in), dimension(isec) :: phiss !<
  real, intent(in), dimension(isec) :: dphis !<
  integer, intent(in), dimension(isec) :: ismin !<
  integer, intent(in), dimension(isec) :: ismax !<
  integer, intent(in) :: ilga !<
  integer, intent(in) :: leva !<
  integer, intent(in) :: isec !<
  real, allocatable, dimension(:,:,:) :: anum !<
  real, allocatable, dimension(:,:,:) :: amass !<
  real, allocatable, dimension(:,:,:) :: phihat !<
  real, allocatable, dimension(:,:,:) :: arg !<
  real, allocatable, dimension(:,:,:) :: term !<
  real, parameter :: yscal = 1.e+09 !<
  !
  !-----------------------------------------------------------------------
  !     * allocate work arrays.
  !
  allocate(anum  (ilga,leva,isec))
  allocate(amass (ilga,leva,isec))
  allocate(phihat(ilga,leva,isec))
  allocate(arg   (ilga,leva,isec))
  allocate(term  (ilga,leva,isec))
  !
  !-----------------------------------------------------------------------
  !     * initializations.
  !
  onethird = 1./3.
  r0p = r0 ** 3
  acnst = ycnst * r0p * yscal
  resn = 0.
  resm = 0.
  corn = 0.
  corm = 0.
  !
  !-----------------------------------------------------------------------
  !     * make sure there are only positive values for number and mass
  !     * in each section. also make sure that number and mass fall
  !     * into the correct section by checking whether the ratio
  !     * mass/number is in the correct range, i.e. the maximum and
  !     * minimum possible particle sizes for delta-function size
  !     * distributions are not smaller or bigger than the particle size
  !     * range defined by the boundaries of the sections. remove or
  !     * add number in case there is no physical solution.
  !
  arg = yna
  term = acnst * drydn * bnum
  amass = bmass * yscal
  where (bnum > ytiny .and. bmass > ytiny &
      .and. term > max(amass/ylarge,ytiny) )
    arg = amass/term
  end where
  anum = 0.
  amass = 0.
  where (abs(arg - yna) <= ytiny)
    arg = 1.
    anum = bnum
    amass = bmass
    bnum = 0.
    bmass = 0.
  end where
  do is = 1,isec
    resn(:,:) = resn(:,:) + anum (:,:,is)
    resm(:,:) = resm(:,:) + amass(:,:,is)
  end do
  corn = corn + resn
  corm = corm + resm
  phihat = onethird * log(arg)
  !
  !-----------------------------------------------------------------------
  !     * residuals.
  !
  anum = 0.
  amass = 0.
  do is = 1,isec
    do l = 1,leva
      do il = 1,ilga
        if (bnum(il,l,is) > ytiny .and. bmass(il,l,is) > ytiny) then
          rat0 = (phihat(il,l,is) - phiss(is))/dphis(is)
          iboff = int(rat0)
          if (rat0 < 0. ) iboff = iboff - 1
          if (iboff /= 0) then
            amasst = bmass(il,l,is)
            if (iboff > 0) then
              ratr = ysec
            else
              ratr = 1. - ysec
            end if
            anumt = amasst * yscal/(acnst * drydn(il,l,is) &
                    * exp(3. * (ratr * dphis(is) + phiss(is))))
            termt = acnst * drydn(il,l,is) * anumt
            if ( .not.(anumt > ytiny &
                .and. termt > max(amasst * yscal/ylarge,ytiny)) ) then
              anumt = 0.
              amasst = 0.
              resn(il,l) = resn(il,l) + bnum (il,l,is)
              resm(il,l) = resm(il,l) + bmass(il,l,is)
            end if
            corn(il,l) = corn(il,l) - (anumt - bnum (il,l,is))
            corm(il,l) = corm(il,l) - (amasst - bmass(il,l,is))
            bnum (il,l,is) = anumt
            bmass(il,l,is) = amasst
          end if
        end if
      end do
    end do
  end do
  !
  !-----------------------------------------------------------------------
  !     * deallocate work arrays.
  !
  deallocate(anum)
  deallocate(amass)
  deallocate(phihat)
  deallocate(arg)
  deallocate(term)
  !
end subroutine cornmi
