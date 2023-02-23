!> \lightning.F90
!> \This subroutine uses atmospheric variables (cape, lcl, and r) to calculate lightning occurrence,
!>  flashrate, and if gas_chem turned on, NOx emissions (3-D and vertically integrated).
!!
!! @author Cynthia Whaley
!
! This subroutine is called by conv17.F90 when switch_lightning=.true.

subroutine lightning (capeg,lclg,emlngat,elnigat,flshgat,cgfgat,pg, &
                      qhg,qsg,ilev,ilg,lengath,dp,jt,jb,msg,du,radj, &
                      r,rs,pgatlclg,pl,switch_gas_chem,phis)

  use phys_consts, only : grav, pi

  implicit none

  integer, intent(in) :: lengath  !< Index of last gathered atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilev !< Number of vertical levels \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: msg  !< ??
  logical, intent(in) :: switch_gas_chem  !< ??
  real, intent(in), dimension(ilg) :: capeg   !< gathered values of convective available potential energy (capep) \f$[J/kg]\f$
  integer, intent(in), dimension(ilg)   :: lclg  !< gathered values of base level index of deep cumulus convection.\f$[unitless]\f$
  real,    intent(in), dimension(ilg,ilev) :: dp  !< pressure thickness of each level\f$[mb]\f$
  real,    intent(in), dimension(ilg,ilev) :: du  !< detrainment of updraft\f$[1/mb]\f$
  integer, intent(in), dimension(ilg)      :: jt  !< level index of cloud-top\f$[unitless]\f$
  integer, intent(in), dimension(ilg)      :: jb  !< level index of cloud-base\f$[unitless]\f$

  real, intent(in), dimension(ilg,ilev) :: qhg !< gathered values of specific humidity\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: qsg !< gathered values of saturation mixing ratio\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: pg  !< gathered pressure\f$[mb]\f$
  real, intent(in), dimension(ilg)      :: radj !< latitude \f$[radians]\f$
  real, intent(in), dimension(ilg)      :: phis !< surface geopotential \f$[m2/sec2]\f$

  real, intent(out), dimension(ilg) :: flshgat !< lightning flash rate\f$[flashes/cm^2/sec]\f
  real, intent(out), dimension(ilg) :: cgfgat  !< cloud-to-ground fraction\f$[unitless]\f$
  real, intent(out), dimension(ilg) :: elnigat !< vertically integrated NOx emission\f$[molec/cm^2/sec]\f$
  real, intent(out), dimension(ilg,ilev) :: emlngat !< 3-D lightning NOx emission \f$[molec/cm^2/sec]\f$

 ! want to output these variables for debugging purposes:
  real, intent(out), dimension(ilg) :: r          !< the column saturation fraction
  real, intent(out), dimension(ilg) :: rs         !< standardized gathered r (humidity)
  real, intent(out), dimension(ilg) :: pgatlclg   !< pressure level at LCL \f$[mb]\f
  real, intent(out), dimension(ilg) :: pl         !< probability of lightning occurrence \f$[unitless]\f$

  ! internal work fields:
  real, dimension(ilg) :: dtrsum  ! needed for NOx emission calculation. Sum of du*dp.
  real, dimension(ilg) :: dtrdp   ! summed up pressure levels within the cloud
  real, dimension(ilg) :: cwv     ! needed to calculate r
  real, dimension(ilg) :: cwv_sat ! needed to calculate r
  real, dimension(ilg) :: capes   ! standardized gathered cape
  real, dimension(ilg) :: lcls    ! standardized gathered lower condensation level (mb)
  real, dimension(ilg) :: litmod
  real, dimension(ilg) :: ele     ! surface elevation in masl from phis
  integer, dimension(ilg) :: litocc  !< lightning occurrence\f$[unitless]\f
  
  integer :: i
  integer :: k
  ! -- specify the NOx yield (moles N) for cloud-to-ground and cloud-to-cloud lightning flashes
  real, parameter :: cgenox = 360.0
  real, parameter :: ccenox = 180.0
  real :: cgrate
  real :: ccrate
  real :: lat        ! latitude in degrees, calculated from radj
  real :: tenox
  real :: prc1
  real :: stdcape
  real :: stdlcl
  real :: stdr
  real :: sum_r
  real :: sum_capeg
  real :: sum_pgatlclg

  ! Coefficients for the lightning equation from Etton-Bohm et al (2021):
  real :: b0 = -6.137 ! old: -6.35088918
  real :: b1 = 0.898  ! old: 0.779
  real :: b2 = -1.480 ! old: -1.303
  real :: b3 = 1.291  ! old: 1.230
  real :: b4 = -0.422 ! old: -0.360
  real :: b5 = -0.032 ! old: -0.050
  real :: b6 = -0.116 ! old: -0.167

  ! initialize some arrays
  do i=1,lengath
    elnigat(i)=0.0
    dtrsum(i)=0.0
    dtrdp(i)=0.0
    r(i)=0.0
    rs(i)=0.0
    litmod(i)=0.0
    flshgat(i)=0.0
    pl(i)=0.0
    cwv(i)=0.0
    cwv_sat(i)=0.0
  enddo

  do k=msg+1,ilev
    do i=1,lengath
      emlngat(i,k) = 0.0
    enddo
  enddo

  ! calculate the elevation of the topography in masl
  do i=1, lengath
    ele(i) = phis(i)/grav
  enddo

  ! this 2-D field of pressure levels at LCL height. Called "LCL" in lightning model documentation
  do i=1,lengath
    if ((lclg(i) > 0) .and. (lclg(i) < ilg)) then
      pgatlclg(i) = pg(i,lclg(i))
    else
      pgatlclg(i) = 0.0
    end if
  enddo

  ! calculate r, the column saturation fraction - a measure of how humid the column is
  ! relative to its saturation specific humidity. r = sum(qh*dp)/sum(qs*dp)
  do i=1,lengath
     do k=msg+1,ilev-1
        cwv(i) = cwv(i) + qhg(i,k)*dp(i,k)
        cwv_sat(i) = cwv_sat(i) + qsg(i,k)*dp(i,k)
     enddo
  enddo
  do i=1,lengath
     r(i) = cwv(i)/cwv_sat(i)
  enddo

  if (lengath > 1) then
     sum_r        = sum(r(1:lengath))
     sum_capeg    = sum(capeg(1:lengath))
     sum_pgatlclg = sum(pgatlclg(1:lengath))

     ! standardize the input variables, cape, p(lcl), and r (add an 's'):

     ! 1. calculate the standard deviations (std):
     stdcape = stdev(lengath, capeg)
     stdr = stdev(lengath, r)
     stdlcl = stdev(lengath, pgatlclg)

     ! 2. for each variable, subtract off the avg and divide by the std:
     do i=1,lengath
       capes(i) = (capeg(i) - (sum_capeg / lengath)) / stdcape
       lcls(i) = (pgatlclg(i) - (sum_pgatlclg / lengath)) / stdlcl
       rs(i) = (r(i) - (sum_r / lengath)) / stdr
     enddo

  else ! lengath == 1
     capes = 0.0
     lcls  = 0.0
     rs    = 0.0
  end if
  
  ! calculate probability of lightning occurence for each model grid box (horizontally) from Etton-Bohm et al (2021).
  ! Then compute lightning flash rate (flshgat in flashes/sec/km^2) from the probability occurence result
  ! (pl), based on observed mean ISS LIS flash rate and occurrence:
  do i=1,lengath
     litmod(i) = b0 + b1*capes(i) + b2*lcls(i) + b3*rs(i) + b4*capes(i)*lcls(i) + &
                 b5*capes(i)*rs(i) + b6*lcls(i)*rs(i)
     pl(i) = exp(litmod(i)) / (1.0 + exp(litmod(i)))
     
     if (ele(i)>1500) then    ! set an upper limit in the mountains (if topography > 1500 m)
        pl(i)=min(pl(i),0.051)
     endif   
     
     if (pl(i) > 0.05 .and. capeg(i) > 0.) then  ! if probability is > 0.05 and cape > 0, then lightning flash occurs:
        litocc(i)=1
        flshgat(i)=pl(i)*100.0	! roughly 1% (0.01) flash occurance probability corresponds with ~1(or 20) flashes/year/km^2 in the LIS obs.
     else
        litocc(i)=0
        flshgat(i)=0.0
     endif
  enddo


  ! from total flashrate, set a fraction to cloud-to-ground and the rest cloud-to-cloud.
  ! Note, global average c-to-g is 25% with 50% at high-lats and 10% in tropics. To be adjusted with a parameterization later.
  do i=1,lengath
     lat = radj(i) * 180.0 / pi  ! convert radians to degrees
     if (abs(lat) > 55) then
        cgfgat(i) = 0.5
     else if (abs(lat) < 15) then
        cgfgat(i) = 0.1
     else
        cgfgat(i) = 0.25
     endif
  enddo

 ! if (switch_gas_chem) then
    ! From here, this is the code from the old LFLASH subroutine for calculating NOx
    ! emissions from lightning flash rate, from Dave Plummer:

    ! -- convert the flash rate to a NOx emission and distribute the NOx vertically
    do k=msg+1,ilev
       do i=1,lengath
          if (du(i,k) > 0.0) dtrsum(i) = dtrsum(i) + du(i,k)*dp(i,k)
          if (k >= jt(i) .and. k <= jb(i)) dtrdp(i) = dtrdp(i) + dp(i,k)
       enddo
    enddo

    ! -- constant to convert the pressure thickness (dp in mb) to a thickness expressed as the
    !    number of moles of air per cm^2 in the layer
    prc1 = 1.0E-02/(grav*0.02897)

    ! -- put 65% of lightning NOx into the layers where the convective
    !    updraft detrains
    ! -- put 25% evenly over the depth of the convection
    ! -- put 10% in the layer where the downdraft detrains

    do i=1,lengath
       if(flshgat(i) > 0.0) then
          cgrate = flshgat(i)
          ccrate = flshgat(i)/cgfgat(i) - flshgat(i)
          tenox = cgrate*cgenox + ccrate*ccenox
          do k=msg+1,ilev
            emlngat(i,k) = 0.65*tenox*du(i,k)/(dtrsum(i)*prc1)
            if(k >= jt(i) .and. k <= jb(i)) then
              emlngat(i,k) = emlngat(i,k) + 0.25*tenox/(dtrdp(i)*prc1)
            endif
          enddo
          emlngat(i,jb(i)) = emlngat(i,jb(i)) + 0.10*tenox/(dp(i,jb(i))*prc1)
       endif
    enddo

    ! -- save a diagnostic 2-D field of lightning NOx emission
    do k=msg+1,ilev
       do i=1,lengath
          elnigat(i) = elnigat(i) + emlngat(i,k)*dp(i,k)
       enddo
    enddo

 ! endif

  return

  contains

  ! The progressive sum of squares of deviations from the current average is stored in sumxx.
  ! This algorithm is due to Robert Jennrich of BMDP.
  real function stdev(num, arr)
    implicit none

    integer, intent(in) :: num
    real, dimension(num), intent(in) :: arr

    integer :: ii
    real :: dev
    real :: aver
    real :: sumxx

    aver = 0.0
    sumxx = 0.0
    do ii = 1, num
       dev = arr(ii) - aver
       aver = aver + dev / real(ii)
       sumxx = sumxx + dev * (arr(ii) - aver)
    end do
    stdev = sqrt(sumxx / (num - 1))

    return
  end function stdev

end subroutine lightning
