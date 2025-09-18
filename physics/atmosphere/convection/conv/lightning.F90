!> \lightning.F90
!> \This subroutine uses atmospheric variables (cape, lcl, and r) to calculate lightning occurrence,
!>  flashrate, and if gas_chem turned on, NOx emissions (3-D and vertically integrated).
!!
!! @author Cynthia Whaley
!
! This subroutine is called by conv17.F90 when switch_lightning=.true.

subroutine lightning (cape,lcl,emlngat,elnigat,flshgat,cgfgat,p, &
                      qh,qs,ilev,ilg,il1,il2,dp,jt,jb,msg,du,radj, &
                      r,rs,patlcl,pl,switch_gas_chem,phis,pressg)

  use phys_consts, only : grav, pi

  implicit none

  integer, intent(in) :: il1  !< Index of the first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilev !< Number of vertical levels \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: msg  !< ??
  logical, intent(in) :: switch_gas_chem  !< ??
  real, intent(in), dimension(ilg) :: cape   !< convective available potential energy (capex) \f$[J/kg]\f$
  integer, intent(in), dimension(ilg)   :: lcl  !< base level index of deep cumulus convection (lifting condensation level)\f$[unitless]\f$
  real,    intent(in), dimension(ilg,ilev) :: dp  !< pressure thickness of each level\f$[mb]\f$
  real,    intent(in), dimension(ilg,ilev) :: du  !< detrainment of updraft\f$[1/mb]\f$
  integer, intent(in), dimension(ilg)      :: jt  !< level index of cloud-top\f$[unitless]\f$
  integer, intent(in), dimension(ilg)      :: jb  !< level index of cloud-base\f$[unitless]\f$
  real,    intent(in), dimension(ilg)      :: pressg  !< surface pressure \f$[Pa]\f$

  real, intent(in), dimension(ilg,ilev) :: qh !< specific humidity\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: qs !< saturation mixing ratio from cond11 \f$[g/g]\f$
  real, intent(in), dimension(ilg,ilev) :: p  !< pressure\f$[mb]\f$
  real, intent(in), dimension(ilg)      :: radj !< latitude \f$[radians]\f$
  real, intent(in), dimension(ilg)      :: phis !< surface geopotential \f$[m2/sec2]\f$

  real, intent(out), dimension(ilg) :: flshgat !< lightning flash rate\f$[flashes/cm^2/sec]\f
  real, intent(out), dimension(ilg) :: cgfgat  !< cloud-to-ground fraction\f$[unitless]\f$
  real, intent(out), dimension(ilg) :: elnigat !< vertically integrated NOx emission\f$[molec/cm^2/sec]\f$
  real, intent(out), dimension(ilg,ilev) :: emlngat !< 3-D lightning NOx emission \f$[molec/cm^2/sec]\f$

 ! want to output these variables for debugging purposes:
  real, intent(out), dimension(ilg) :: r          !< the column saturation fraction
  real, intent(out), dimension(ilg) :: rs         !< standardized gathered r (humidity)
  real, intent(out), dimension(ilg) :: patlcl     !< pressure level at LCL \f$[mb]\f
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
  real :: sum_cape
  real :: sum_patlcl

  ! Coefficients for the lightning equation from Etton-Bohm et al (2021):
  real :: b0 = -6.137 ! old: -6.35088918
  real :: b1 = 0.898  ! old: 0.779
  real :: b2 = -1.480 ! old: -1.303
  real :: b3 = 1.291  ! old: 1.230
  real :: b4 = -0.422 ! old: -0.360
  real :: b5 = -0.032 ! old: -0.050
  real :: b6 = -0.116 ! old: -0.167

  ! initialize some arrays
  do i=il1,il2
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
    patlcl(i)=pressg(i)*0.01 ! changed from 0.0 to surface pressure in mb (pressg given in Pa)
  enddo

  do k=1,ilev
    do i=il1,il2
      emlngat(i,k) = 0.0
    enddo
  enddo

  ! calculate the elevation of the topography in masl
  do i=il1,il2
    ele(i) = phis(i)/grav
  enddo

  ! this 2-D field of pressure levels at LCL height. Called "LCL" in lightning model documentation
  do i=il1,il2
    if ((lcl(i) > 10) .and. (lcl(i) < ilev)) then
      patlcl(i) = p(i,lcl(i))
    else
      ! last vertical level (i=ilev) is at the surface
      patlcl(i) = pressg(i)*0.01   ! changed from 0.0. pressg is in Pa, so *0.01 to get in mb like p.
      write(6,*) "lcl is betwen 0 and 10 at i=",i
    end if
  enddo

  ! calculate r, the column saturation fraction - a measure of how humid the column is
  ! relative to its saturation specific humidity. r = sum(qh*dp)/sum(qs*dp)
  do i=il1,il2
    do k=1,ilev
       cwv(i) = cwv(i) + qh(i,k)*dp(i,k)
       cwv_sat(i) = cwv_sat(i) + qs(i,k)*dp(i,k)
    enddo
  enddo
  
  do i=il1,il2
     if (cwv_sat(i) .gt. 0.0) then
       r(i) = cwv(i)/cwv_sat(i)
     else
       r(i) = 0.
     endif
  enddo

    ! [CW]: future work, write rnew, plcl, and capx into the restart files, so that the global mean
    !       and global std of each can be computed on an annual basis for long term trends. For now,  
    !       use present day values:
    ! sum_r      = sum(r(il1:il2))
    ! sum_cape   = sum(cape(il1:il2))
    ! sum_patlcl = sum(patlcl(il1:il2))
   !! present day values:
    sum_r = 0.75
    sum_cape = 37.
    sum_patlcl = 900.

     ! standardize the input variables, cape, p(lcl), and r (add an 's'):

     ! 1. calculate the standard deviations (std):
    ! stdcape = stdev((il2-il1+1), cape)
    ! stdr = stdev((il2-il1+1), r)
    ! stdlcl = stdev((il2-il1+1), patlcl)
   !! present day values:
    stdcape = 74.
    stdr = 0.25
    stdlcl = 99.

     ! 2. for each variable, subtract off the avg and divide by the std:
     ! Note: a latitude-based scaling factor for cape is included to account for the standardization
     ! only occurring over a subset of the whole globe.
     do i=il1,il2
       lat = radj(i) * 180.0 / pi  ! convert radians to degrees
       if (stdcape > 0.) then
       !  capes(i) = (cape(i) - (sum_cape / (il2-il1+1))) / stdcape *(2*exp(-((abs(lat)-9)**2/(47**2))))
       ! For now, 'sum_' is actually the mean: 
         capes(i) = (cape(i) - sum_cape) / stdcape
       else
         capes(i) = 0.0
       end if
       if (stdlcl > 0.) then
        ! lcls(i) = (patlcl(i) - (sum_patlcl / (il2-il1+1))) / stdlcl
         lcls(i) = (patlcl(i) - sum_patlcl) / stdlcl
       else
         lcls(i) = 0
       end if
       if (stdr > 0.) then 
        ! rs(i) = (r(i) - (sum_r / (il2-il1+1))) / stdr
         rs(i) = (r(i) - sum_r) / stdr
       else
         rs(i) = 0
       end if
     enddo
  
  ! calculate probability of lightning occurence for each model grid box (horizontally) from Etton-Bohm et al (2021).
  ! Then compute lightning flash rate (flshgat in flashes/sec/km^2) from the probability occurence result
  ! (pl), based on observed mean ISS LIS flash rate and occurrence:
  do i=il1,il2
     if (ele(i)<1500.) then
        litmod(i) = b0 + b1*capes(i) + b2*lcls(i) + b3*rs(i) + b4*capes(i)*lcls(i) + &
                 b5*capes(i)*rs(i) + b6*lcls(i)*rs(i)
     else
        litmod(i) = b0 + b1*capes(i) + b3*rs(i) + b4*capes(i)*lcls(i) + b5*capes(i)*rs(i) + b6*lcls(i)*rs(i) ! remove main lcl term in the mountains
     endif       
     pl(i) = exp(litmod(i)) / (1.0 + exp(litmod(i)))
     
     if (pl(i) > 0.05 .and. cape(i) > 0.) then  ! if probability is > 0.05 and cape > 0, then lightning flash occurs:
        litocc(i)=1
        flshgat(i)=pl(i)*400.0  ! roughly 1% (0.01) flash occurance probability corresponds with ~1(or 20) flashes/year/km^2 in the LIS obs.
     else
        litocc(i)=0
        flshgat(i)=0.0
     endif
  enddo


  ! from total flashrate, set a fraction to cloud-to-ground and the rest cloud-to-cloud.
  ! Note, global average c-to-g is 25% with 50% at high-lats and 10% in tropics. 
   ! linear parameterization of cloud-to-ground fraction
   do i=il1,il2
     lat = radj(i) * 180.0 / pi  ! convert radians to degrees
     cgfgat(i) = 0.1 + abs(lat) * 0.3/45 ! linear parameterization (0.1 at equator, 0.4 at 45 deg)
  enddo

  if (switch_gas_chem) then
    ! From here, this is the code from the old LFLASH subroutine for calculating NOx
    ! emissions from lightning flash rate, from Dave Plummer:

    ! -- convert the flash rate to a NOx emission and distribute the NOx vertically
    do k=msg+1,ilev
       do i=il1,il2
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

    do i=il1,il2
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
       do i=il1,il2
          elnigat(i) = elnigat(i) + emlngat(i,k)*dp(i,k)
       enddo
    enddo

  endif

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
