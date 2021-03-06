subroutine dunnepar(sclncl,adu,cnh3n,cnh3ch,rkbn,rkbch,rktn,rktch, &
                    dualfa,prion,ta,rh,rhoa,h2so4,nh3,yscale, &
                    ym3tocm3,ysdunne,ilga,leva)
  !
  use sdparm
  use sdphys
  use fpdef
  !
  implicit real (a - h,o - z), integer (i - n)
  !
  real, intent(out), dimension(20) :: adu !<
  real(r8), intent(out), dimension(ilga,leva) :: cnh3n !<
  real(r8), intent(out), dimension(ilga,leva) :: cnh3ch !<
  real(r8), intent(out), dimension(ilga,leva) :: rkbn !<
  real(r8), intent(out), dimension(ilga,leva) :: rkbch !<
  real(r8), intent(out), dimension(ilga,leva) :: rktn !<
  real(r8), intent(out), dimension(ilga,leva) :: rktch !<
  real(r8), intent(out), dimension(ilga,leva) :: dualfa !<
  real(r8), intent(out), dimension(ilga,leva) :: prion !<
  real(r8), intent(out), dimension(ilga,leva) :: sclncl !<
  real(r8), intent(in), dimension(ilga,leva) :: h2so4 !<
  real, intent(in), dimension(ilga,leva) :: ta !<
  real, intent(in), dimension(ilga,leva) :: rh !<
  real, intent(in), dimension(ilga,leva) :: rhoa !<
  real, intent(in), dimension(ilga,leva) :: nh3 !<
  real, intent(in) :: yscale !<
  integer, intent(in) :: ilga !<
  integer, intent(in) :: leva !<
  real, dimension(:,:), allocatable :: temp !<
  real, dimension(:,:), allocatable :: aird !<
  real, dimension(:,:), allocatable :: nh3p !<
  real, dimension(:,:), allocatable :: h2so4p !<
  real, intent(out) :: ym3tocm3 !<
  real, intent(out) :: ysdunne !<
  !
  !-----------------------------------------------------------------------
  !
  ym3tocm3 = 1.e+06
  ysdunne = 1.e-06
  !
  !     * allocate work arrays.
  !
  allocate(temp(ilga,leva))
  allocate(aird(ilga,leva))
  allocate(nh3p(ilga,leva))
  allocate(h2so4p(ilga,leva))
  !
  !     * collection of parameters in nucleation parameterization.
  !
  adu = (/3.95451,9.702973,12.62259, - 0.007066146,182.4495,1.203451, &
        - 4.188065,9.003471,636801.6,2.891024, - 11.48166,25.49469, &
        0.1810722,3.373738,4.071246, - 23.8002,37.03029,0.227413, &
        206.9792,3.138719 /)
  temp = ta/1000.
  !
  !     * number density of air (molecules/cm3).
  !
  aird = rhoa * avo/wa/ym3tocm3
  !
  !     * scale ammonia concentration to convert from volume mixing ratio
  !     * to 10e6*molecules/cm3
  !
  nh3p = nh3 * aird * ysdunne
  !
  !     * scale sulphuric acid concentration to convert from fmol/m3
  !     * to 10e6*molecules/cm3
  !
  h2so4p = h2so4 * (avo/(yscale * ym3tocm3)) * ysdunne
  !
  !     * coefficients in dunne's parameterization.
  !
  cnh3n = adu(9) * (nh3p ** (1 - adu(8))) &
          / (1 + adu(9) * (nh3p ** (1 - adu(8))) * (h2so4p ** adu(10)) )
  cnh3ch = adu(19) * (nh3p ** (1 - adu(15))) &
           / (1 + adu(19) * (nh3p ** (1 - adu(15))) * (h2so4p ** adu(20)) )
  rkbn = exp(adu(2) - exp(adu(3) * (temp - adu(4))))
  rkbch = exp(adu(11) - exp(adu(12) * (temp - adu(13))))
  rktn = (exp(adu(5) - exp(adu(6) * (temp - adu(7))))) * cnh3n * &
         (nh3p / 100.) ** adu(8) * 100 ** adu(8)
  rktch = (exp(adu(16) - exp(adu(17) * (temp - adu(18))))) * cnh3ch * &
          (nh3p ** adu(15))
  !
  !     * ion-ion recombination rate (brasseur and chattel).
  !
  dualfa = 6.e-08 * sqrt(300./ta) + 6.e-26 * aird * (300./ta) ** 4.
  !
  !     * ion production rate (ion pairs/cm3/sec).
  !
  prion = 5.
  !
  !     * nucleation rate scaling parameter to account for dependency
  !     * on relative humidity.
  !
  sclncl = (1. + 1.5 * (rh - 0.38) + 0.045 * ((rh - 0.38) ** 3) * (ta - 208.) ** 2)
  sclncl = max(sclncl,0.)
  !
  !     * deallocate work arrays.
  !
  deallocate(temp)
  deallocate(aird)
  deallocate(nh3p)
  deallocate(h2so4p)
  !
end subroutine dunnepar
