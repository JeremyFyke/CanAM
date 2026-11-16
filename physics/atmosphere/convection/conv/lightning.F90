!> \lightning.F90
!> \This subroutine uses atmospheric variables (cape, lcl, and r) to calculate lightning occurrence,
!>  flashrate, and if gas_chem turned on, NOx emissions (3-D and vertically integrated).
!!
!! @author Cynthia Whaley
!
! This subroutine is called by conv17.F90 when switch_lightning=.true.

subroutine lightning (cape,lcl,emlngat,elnigat,flshgat,cgfgat,p, &
                      qh,qs,ilev,ilg,il1,il2,dp,jt,jb,msg,du,radj, &
                      r,patlcl,pl,switch_gas_chem,phis,pressg)

  use phys_consts, only : pi

  implicit none

  integer, intent(in) :: il1  !< Index of the first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilev !< Number of vertical levels \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: msg  !< ??
  logical, intent(in) :: switch_gas_chem  !< whether or not gas_chem is turned on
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

  real, intent(out), dimension(ilg) :: flshgat !< lightning flash rate\f$[flashes/km^2/year]\f
  real, intent(out), dimension(ilg) :: cgfgat  !< cloud-to-ground fraction\f$[unitless]\f$
  real, intent(out), dimension(ilg) :: elnigat !< vertically integrated NOx emission\f$[molec/cm^2/sec]\f$
  real, intent(out), dimension(ilg,ilev) :: emlngat !< 3-D lightning NOx emission \f$[molec/cm^2/sec]\f$

 ! want to output these variables for debugging purposes:
  real, intent(out), dimension(ilg) :: r          !< the column saturation fraction
  real, intent(out), dimension(ilg) :: patlcl     !< pressure level at LCL \f$[mb]\f
  real, intent(out), dimension(ilg) :: pl         !< probability of lightning occurrence \f$[unitless]\f$

  ! internal work fields:
  real, dimension(ilg) :: dtrsum  ! needed for NOx emission calculation. Sum of du*dp.
  real, dimension(ilg) :: dtrdp   ! summed up pressure levels within the cloud
  real, dimension(ilg) :: cwv     ! needed to calculate r
  real, dimension(ilg) :: cwv_sat ! needed to calculate r
  real, dimension(ilg) :: capes   ! standardized gathered cape
  real, dimension(ilg) :: lcls    ! standardized gathered lower condensation level (mb)
  real, dimension(ilg) :: rs      !< standardized gathered r (humidity)
  real, dimension(ilg) :: litmod
  real, dimension(ilg) :: ele     ! surface elevation in masl from phis
  integer, dimension(ilg) :: litocc  !< lightning occurrence\f$[unitless]\f
  
  integer :: testing ! testing different standardization options
  real :: sum_r
  real :: sum_cape
  real :: sum_patlcl
  real :: altstdcape
  real :: altstdr
  real :: altstdlcl
  real :: altmeancape
  real :: altmeanr
  real :: altmeanlcl
  real :: mean_cape    !< global mean capx computed in global area f$[J/kg]\f
  real :: mean_r       !< global mean rnew computed in global area \f$[fraction]\f
  real :: mean_patlcl  !< global mean patlcl computed in global area \f$[mb]\f  

  integer :: i
  integer :: k
  ! -- specify the NOx yield (moles N) for cloud-to-ground and cloud-to-cloud lightning flashes
  real, parameter :: cgenox = 360.0
  real, parameter :: ccenox = 180.0
  real, parameter :: grav = 9.8
  real :: cgrate
  real :: ccrate
  real :: lat        ! latitude in degrees, calculated from radj
  real :: tenox
  real :: prc1
  real :: stdcape
  real :: stdlcl
  real :: stdr
  real :: flsh  ! flash rate converted from /km^2/year to /cm^2/sec

  ! Coefficients for the lightning equation from Etton-Bohm et al (2021):
  real :: b0 = -6.137 ! old: -6.35088918
  real :: b1 = 0.898  ! old: 0.779
  real :: b2 = -1.480 ! old: -1.303
  real :: b3 = 1.291  ! old: 1.230
  real :: b4 = -0.422 ! old: -0.360
  real :: b5 = -0.032 ! old: -0.050
  real :: b6 = -0.116 ! old: -0.167

  ! [CW] temporary standardization options:
  ! 1=use global stats (3-hr from putgg_lightning) spectral model only; 
  ! 2=use lat-band stats (within this subroutine, like in paper) spectral model only; 
  ! 3=use const stats (in cansips version) spectral or gem (only currently working version with gem)
  testing = 3

  ! initialize some arrays
  do i=il1,il2
    elnigat(i)=0.0
    dtrsum(i)=0.0
    dtrdp(i)=0.0
    r(i)=0.0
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

 ! Standardize the input variables, cape, p(lcl), and r (add an 's'):
 ! For each variable, subtract off the avg and divide by the std
  !
  if (testing==1) then    ! using global mean and std values calculated in putgg_lightning.F90
    ! Note: putgg_lightning.F90 computes the global mean and std of the 3 variables on a 3-hourly frequency, and they get used here.
     do i=il1,il2
       if (stdcape > 0.) then
	  capes(i) = (cape(i) - mean_cape) / stdcape 
       else
         capes(i) = 0.0
       end if      
       if (stdlcl > 0.) then
          lcls(i) = (patlcl(i) - mean_patlcl) / stdlcl
       else
         lcls(i) = pressg(i)*0.01
       end if       
       if (stdr > 0.) then 
          rs(i) = (r(i) - mean_r) / stdr
       else
         rs(i) = 0
       end if
     enddo
  
   elseif (testing==2) then   ! mean and std using only the latitude slice and the lat-based cape correction (same way as in the paper)    
     sum_r      = sum(r(il1:il2))
     sum_cape   = sum(cape(il1:il2))
     sum_patlcl = sum(patlcl(il1:il2))
     ! calculate the standard deviations (std):
     altstdcape = stdev((il2-il1+1), cape)
     altstdr = stdev((il2-il1+1), r)
     altstdlcl = stdev((il2-il1+1), patlcl)
     ! Note: a latitude-based scaling factor for cape is included to account for the standardization
     ! only occurring over lat-bands in the spectral model and not the whole globe.
     do i=il1,il2
       lat = radj(i) * 180.0 / pi  ! convert radians to degrees
       if (altstdcape > 0.) then
          capes(i) = (cape(i) - (sum_cape / (il2-il1+1))) / altstdcape * (2*exp(-((abs(lat)-9)**2/(47**2))))
       else
         capes(i) = 0.0
       endif
       if (altstdlcl > 0.) then
         lcls(i) = (patlcl(i) - (sum_patlcl / (il2-il1+1))) / altstdlcl
       else
         lcls(i) = pressg(i)*0.01
       end if  
       if (altstdr > 0.) then
          rs(i) = (r(i) - (sum_r / (il2-il1+1))) / altstdr
       else
         rs(i) = 0
       end if
     enddo
  
  elseif (testing==3) then  ! mean and std are constant values computed from a 'present day' global mean and std.
    altmeanr = 0.75
    altmeancape = 37.
    altmeanlcl = 900.
    altstdcape = 74.
    altstdr = 0.25
    altstdlcl = 99.
     do i=il1,il2
       capes(i) = (cape(i) - altmeancape) / altstdcape 
       lcls(i) = (patlcl(i) - altmeanlcl) / altstdlcl
       rs(i) = (r(i) - altmeanr ) / altstdr
     enddo
  
  endif
  
  ! calculate probability of lightning occurence for each model grid box (horizontally) from Etton-Bohm et al (2021).
  ! Then compute lightning flash rate (flshgat in flashes/sec/km^2) from the probability occurence result
  ! (pl), based on observed mean ISS LIS flash rate and occurrence:
  do i=il1,il2
     if (ele(i)<1500.) then
        litmod(i) = b0 + b1*capes(i) + b2*lcls(i) + b3*rs(i) + b4*capes(i)*lcls(i) + &
                 b5*capes(i)*rs(i) + b6*lcls(i)*rs(i)
	!write(*,*) 'elevation is less than 1500, and litmod equals ',litmod(i)
     else
        litmod(i) = b0 + b1*capes(i) + b3*rs(i) + b4*capes(i)*lcls(i) + b5*capes(i)*rs(i) + b6*lcls(i)*rs(i) ! remove main lcl term in the mountains
	!write(*,*) 'elevation is greater than 1500, and litmod equals ',litmod(i)
     endif       
     litmod(i) = max(-20.0, min(20.0, litmod(i))) ! this line avoids positive litmods blowing up the exponential. 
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
  !   cgfgat(i) = 0.1 + abs(lat) * 0.3/45 ! linear parameterization (0.1 at equator, 0.4 at 45 deg)
     cgfgat(i) = 0.219913 * exp(0.0058899 * abs(lat)) ! the formula that classic uses.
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
          ! convert flshgat units from flashes/km^2/year to flashes/cm^2/sec
          flsh=flshgat(i) / 3.154E17
	  cgrate = flsh*cgfgat(i)
          ccrate = (1-cgfgat(i))*flsh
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
