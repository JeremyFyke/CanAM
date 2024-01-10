!> \file
!> \brief Option to calculate CFFEPS-based wild fire plume height from fire energy.
!!
!! @author Cynthia Whaley
!   

subroutine plumeheight(x2demisf,fienrol,fabrol,throw,gp,pressg, &
                       il1,il2,ilg,ilev,ntrac,zfire,pltop,zh,ph)
  
  use agcm_types_mod,   only: phys_options
  use phys_constants,   only: grav

  implicit none

  integer, intent(in) :: ntrac  !< Total number of tracers in atmospheric model \f$[unitless]\f$
  integer, intent(in) :: il1    !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2    !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilev   !< Number of vertical levels \f$[unitless]\f$
  integer, intent(in) :: ilg    !< Total number of atmospheric columns \f$[unitless]\f$
  real, intent(in), dimension(ilg,ntrac) :: x2demisf !< 2D wildfire emissions \f$[units]\f$
  real, intent(in), dimension(ilg,ilev)  :: throw    !< Physics internal field for temperature \f$[K]\f$
  real, intent(in), dimension(ilg,ilev)  :: gp !< geopotential height\f$[m^2/s^2]\f$
  real, intent(in), dimension(ilg,ilev)  :: zh !< altitude \f$[m]\f$
  real, intent(in), dimension(ilg,ilev)  :: ph !< pressure \f$[hPa]\f$
  real, intent(in), dimension(ilg) :: fienrol        !< fire plume energy (Qt) \f$[J/kg]\f$
  real, intent(in), dimension(ilg) :: fabrol         !< fire area burned \f$[km^2]\f$
  real, intent(in), dimension(ilg) :: pressg         !< surface pressure \f$[mb]\f$
  real, intent(out), dimension(ilg,ilev,ntrac) :: zfire  !< vertically distributed fire plume emissions  \f$[kg/sec/m^2]\f$
  real, intent(out), dimension(ilg) :: pltop !< plume top height \f$[m]\f$
  
  ! parameters:
  integer, parameter :: imax = 15000 ! 15 km max plume height, which is 5km higher than that in CFFEPS
  real, parameter    :: cpd = 1005.0 ! heat capacity of dry air \f$[J kg-1 K-1]\f$
  real, parameter    :: rgasd = 287.05  ! universal gas constant
  real, parameter    :: pi = 3.14159    ! pi
  real, parameter    :: Ld = -0.0098	! dry adiabatic lapse rate of 9.8 degrees per km (negative with height)
  
  ! internal work variables
  real :: dz
  real :: dzz
  real :: area		! area burned in m^2
  real :: Le		! environmental lapse rate [oC m^-1 ] 
  real :: rs		! radius of the fire, assuming circular base (cylindrical plume)
  real :: Qatm		! total energy needed to heat plume to dry adiabat [J]
  real :: mplume	! mass of the cylindrical plume
  real :: r_smoke	! mixing ratio of smoke to clear air (g/kg)
  real :: weight_f_sum
  integer :: zplm_nlay  ! number of vertical layers from surface to pltop
  integer :: zplm_indx  ! vertical index of the pltop [unitless]
  integer :: ii, i, l
  integer :: ref1, ref2, ref3, ref4, ref5
  real, dimension(ilg,ilev) :: alt	! altitude in m
  real, dimension(ilg,ilev) :: rho	! air density in [g/m^3]
  real, dimension(ilg,ilev) :: weight	! fraction of total fire emissions in each vertical layer
  real, dimension(ilev)     :: weight_f ! sum of weighting factors for normalization
  real, dimension(ilg)      :: tsurf	! surface temperature
  real, dimension(ilg)      :: ps	! surface pressure in pa


 ! start with surface to ~2 km lapse: 
 ref1 = ilev  ! index of the surface level
 ref2 = ilev-10 ! initialize to something reasonable

 ! *** Start loop over each horizontal grid ***
 do i = il1,il2

   ! * initial calculations * 
   ps = pressg(i) * 100.	! convert mb to pa
   area=fabrol(i)*1000.*1000.	! burned area, converted from km^2 to m^2 for calculations
   rs = sqrt(area / pi)		! radius of the fire, assuming circular base (cylindrical plume) \f$[m]\f$

   ! determine the vertical layers corresponding to 850, 700, 500, and 200 hPa (for Le calculations)
   do l = 1,ilev
      ref2 = l
      if ((ph(i,l) >= 850.) exit
   end do
   do l = 1,ilev
      ref3 = l
      if ((ph(i,l) >= 700.) exit
   end do
   do l = 1,ilev
      ref4 = l
      if ((ph(i,l) >= 500.) exit
   end do	
   do l = 1,ilev
      ref5 = l
      if ((ph(i,l) >= 200.) exit
   end do	
      
   do l=1,ilev
     ! air density, rho, in g/m^3
     rho(i,l) = 1000.0 * ph/(rgasd * throw(i,l))
   end do
   
   ! get surface temperature:
   tsurf(i) = throw(i,ilev)  ! assuming the last vertical level is the surface level(?)
  
  ! below is no longer needed since I'm using zh from pahgt2
  ! ! get altitude in meters for environmental lapse rate calculation:
  ! do l = 1, ilev
  !    alt(i,l) = gp(i,l) / grav
  ! end do     
   
   ! Calculate the environmental lapse rate at several reference altitude layers (ref2-5) 
   ! To start, just surface to 850 hPa. Will put in a decision tree for Le later.
   !
   Le = (throw(i,ref2) - throw(i,ref1)) / (zh(i,ref2) - zh(i,ref1))
    
  ! *** Calculate the fire plume injection height,pltop, from fire energy (fienrol) in meters ***
  ! From Anderson et al (2011)
!/* 1.
      dz = 1000.0    ! // first guest at height, in m
      ddz = 1000.0   ! // step used in the iterative process

      ii = 0
      do while (ii < imax .and. abs(ddz) >= 1.0)
         rt = rs ! assume no entrainement for now
         At = pi * rt * rt

!/* 2.a. Calculate the energy per unit mass needed to heat plume to dry adiabat*/
         q = -.5 * cpd * Ld * dz * log(1.0 + dz * (Le - Ld) / tsurf)  
                                                           !/* eqn 8 */

!/* 2.b. Calculate the column mass of the plume */
         if (Le /= 0.0) then
            work = (1.0 + Le * dz / tsurf)**(-grav / Le / rgasd)
         else !   // in the isothermal case, take the average using Le+.5 and Le-.5
            work = ((1.0 + Le * dz / tsurf)**(-grav / (Le + 0.5) / rgasd) +  &
                    (1.0 + Le * dz / tsurf)**(-grav / (Le - 0.5) / rgasd)) * 0.5
         end if
         mplume = ps / grav * area * (1.0 - work) !/* eqn 16 */
               
       !  Mo = mplume   !// Mo is mass without entrainment


!/* 3.e. Calculate total energy needed to heat plume to dry adiabat */
         Qatm = q * mplume                  !  /* eqn 17 */

!/* 3.f. If energy required to heat the air mass (Qatm) is greater than 
!        plume energy (fienrol), halve the height-step size and reduce the height, 
!        otherwise increase the height */
         if (Qatm > fienrol(i)) then
            ! // overshot the top, reduce the height-step size
            ddz = 0.5 * ddz
            dz = dz - ddz
         else
            dz = dz + ddz
         end if

         ii = ii + 1
!/* 3.g. Repeat calculations until the height-step size is less than a metre */
            !/* expect this to converge to within less than a metre */      
      end do
      pltop(i) = dz ! once convergence happens, keep that plume top height in the 2D array

   
  ! *** Calculate the vertical distribution from plume injection height (fractions of the total) ***
  ! assuming that the mixing ratio of smoke emissions to clear air is constant in the plume
  ! modelled after mach_cffeps_main.ftn90 from GEM-MACH-CFFEPS 
    
    if (x2demisf(i) > 0.0) then
       rsmoke = x2demisf/mplume  ! mixing ratio of smoke
    else
       rsmoke = 0.0

  ! replace missing values or any negative plume heights with 0. */
    if (pltop(i) < 0.0) then
      pltop(i) = 0.0
      mplume = 0.0
   end if

   ! convert the vertical distribution from metres to model level indices
   !  Weight of each cell in the column above the fire hotspot
   weight = 0.
   do l = 1,ilev
   ! Evaluate position (model level) that is pltop from the ground up
      zplm_indx = l
      if (zh(i,l) >= pltop(i)) then
         exit
      end if
   end do
!
   zplm_nlay = ilev - zplm_indx + 1  ! find # of layers below ZPLM
   ! calculate smoke density below pltop (zplm)
   weight_f = 0.0
   weight_f(zplm_indx:ilev) = rho(i,zplm_indx:ilev) * r_smoke
   weight_f_sum = sum(weight_f)
   do l = zplm_indx, ilev
      if (weight_f_sum > 0.0) then
         weight(i,l) = weight_f(l) / weight_f_sum
      else
         weight(i,l) = 1.0 / zplm_nlay
      end if
   end do  
   ! normalize weighing factor by layer thickness
   do l = 1, ilev-1
      weight(i,l) = weight(i,l) / (zh(i,l) - zl(i,l + 1))
   end do
   weight(i,l) = weight(i,l) / zh(i,l)
    
  end do ! *** End loop over each horizontal grid ***


  ! multiply the total fire emissions by the weight in each layer to get emissions per layer
  do l = 1,ilev
    do i=il1, il2
      do n=1,ntrac
        zfire(i,l,n) = weight(i,l) * x2demisf(i,n)
      end do
    end do
  end do 

  return
end subroutine plumeheight
!> \file
!> Plume height calculation was modelled off of that for the Canadian Forest Fire Emission 
!! Prediction System (CFFEPS). See Anderson (2011) report and Chen et al (2019)
!! 

