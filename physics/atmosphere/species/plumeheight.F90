!> \file
!> \brief Option to calculate CFFEPS-based wild fire plume height from fire energy.
!!
!! @author Cynthia Whaley
!   

subroutine plumeheight(x2demisf,fienrol,fabrol,throw,gp,pressg, &
                       il1,il2,ilg,ilev,ntrac,zfire,pltop,zh,ph,shj)
  
  use agcm_types_mod,  only: phys_options
  use phys_consts,     only: grav, rgas

  implicit none

  integer, intent(in) :: ntrac  !< Total number of tracers in atmospheric model \f$[unitless]\f$
  integer, intent(in) :: il1    !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2    !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilev   !< Number of vertical levels \f$[unitless]\f$
  integer, intent(in) :: ilg    !< Total number of atmospheric columns \f$[unitless]\f$
  real, intent(in), dimension(ilg,ntrac) :: x2demisf !< 2D wildfire emissions \f$[units]\f$
  real, intent(in), dimension(ilg,ilev)  :: shj    !< Eta-level for mid-point of thermodynamic layer \f$[unitless]\f$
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
  real, parameter    :: rgasd = 287.05  ! universal gas constant (change to phys_const, rgas?)
  real, parameter    :: pi = 3.14159    ! pi
  real, parameter    :: Ld = -0.0098	! dry adiabatic lapse rate of 9.8 degrees per km (negative with height)
  
  ! internal work variables
  real :: dz
  real :: ddz
  real :: area		! area burned in m^2
  real :: Le		! environmental lapse rate [oC m^-1 ] 
  real :: ps		! surface pressure in pa
  real :: q		! energy per unit mass required to modify the atmosphere above the fire plume [J/kg]
  real :: Qatm		! total energy needed to heat plume to dry adiabat [J]
  real :: work          ! work to life the fire plume (part of q eqn)
  real :: mplume	! mass of the cylindrical plume [kg]
  real :: rsmoke	! mixing ratio of smoke to clear air [g/kg]
  real :: totm		! sum up the fire emissions from all species
  real :: weight_f_sum
  integer :: zplm_nlay  ! number of vertical layers from surface to pltop
  integer :: zplm_indx  ! vertical index of the pltop [unitless]
  integer :: ii, i, l, n
  integer :: ref1, ref2, ref3, ref4, ref5
  real, dimension(ilg,ilev) :: alt	! altitude in m
  real, dimension(ilg,ilev) :: p	! pressure in Pa
  real, dimension(ilg,ilev) :: rho	! air density in [g/m^3]
  real, dimension(ilg,ilev) :: weight	! fraction of total fire emissions in each vertical layer
  real, dimension(ilev)     :: weight_f ! sum of weighting factors for normalization
  real, dimension(ilg)      :: tsurf	! surface temperature


 ! start with surface to ~2 km lapse: 
 ref1 = ilev  ! index of the surface level
 ref2 = ilev-10 ! initialize to something reasonable

 ! initialize weight, zfire and pltop 
 do i=il1,il2
   pltop(i) = 0.0
   do l=1,ilev
     weight(i,l)=0.0
     do n=1,ntrac
       zfire(i,l,n)=0.0
     end do
   end do
 end do 
 ! initalize other variables
 Le = 0.0

 ! *** Start loop over each horizontal grid ***
 do i = il1,il2

   ! * initial calculations * 
   ps = pressg(i) * 100.	! convert mb to pa
   area=fabrol(i)*1000.*1000.	! burned area, converted from km^2 to m^2 for calculations

   ! determine the vertical layers corresponding to 850, 700, 500, and 200 hPa (for Le calculations)
   do l = 1,ilev
      ref2 = l
      if (ph(i,l) >= 850.) exit
   end do
   do l = 1,ilev
      ref3 = l
      if (ph(i,l) >= 700.) exit
   end do
   do l = 1,ilev
      ref4 = l
      if (ph(i,l) >= 500.) exit
   end do	
   do l = 1,ilev
      ref5 = l
      if (ph(i,l) >= 200.) exit
   end do	
      
   do l=1,ilev
     ! air density, rho, in kg/m^3
     if (throw(i,l) > 0.0) then
       rho(i,l) = ph(i,l)/(rgasd * throw(i,l))
     else
       rho(i,l) = 0.0
     end if
   end do
   
   ! get surface temperature:
   tsurf(i) = throw(i,ilev)  ! assuming the last vertical level is the surface level(?)
  
  ! below is no longer needed since I'm using zh from pahgt2 <-- zh was messed
  ! ! get altitude in meters for environmental lapse rate calculation:
   do l = 1, ilev
      alt(i,l) = gp(i,l) / grav
   end do 
   
   ! calculate the pressure in Pa from pressg: <-- since ph was messed
   do l = 1,ilev
      p(i,l) = shj(i,l)*pressg(i)
   end do     
   
   ! Calculate the environmental lapse rate at several reference altitude layers (ref2-5) 
   ! To start, just surface to 850 hPa. Will put in a decision tree for Le later.
   !
   ! Debugging:
  ! write(*,*) 'alt=',alt(i,:)
  ! write(*,*) 'zh (should be same as alt)=',zh(i,:) 
  ! yes, confirmed that they are close (might be diff between mid-layer vs edge)
  ! write(*,*) 'pressure, p=',p(i,:) ! 
  ! write(*,*) 'ph (should be same as p)=',ph(i,:) ! correct in Pa
  ! yes, confirmed that they are the same.
  ! write(*,*) 'ref 1 and ref 2=',ref1,ref2
  ! confirmed that ref 1 and ref 2 were different.

   if ((alt(i,ref2) - alt(i,ref1)) /= 0.0) then
     Le = (throw(i,ref2) - throw(i,ref1)) / (alt(i,ref2) - alt(i,ref1))
   else 
     Le = Ld  ! Set Le to non-zero value to avoid division by zero.  
   end if
   
  ! *** Calculate the fire plume injection height,pltop, from fire energy (fienrol) in meters ***
  ! From Anderson et al (2011)
!/* 1.
      dz = 1000.0    ! // first guest at height, in m
      ddz = 1000.0   ! // step used in the iterative process

      ii = 0
      do while (ii < imax .and. abs(ddz) >= 1.0)

!/* 2.a. Calculate the energy per unit mass needed to heat plume to dry adiabat*/
         if (tsurf(i) > 0.0) then
	   q = -.5 * cpd * Ld * dz * log(1.0 + dz * (Le - Ld) / tsurf(i))  
                                                           !/* eqn 8 */
         else
	    write(*,*) 'plumeheight: tsurf is absolute zero'
	 end if
	    
!/* 2.b. Calculate the column mass of the plume */
         if (Le /= 0.0) then
            work = (1.0 + Le * dz / tsurf(i))**(-grav / Le / rgasd)
         else !   // in the isothermal case, take the average using Le+.5 and Le-.5
            work = ((1.0 + Le * dz / tsurf(i))**(-grav / (Le + 0.5) / rgasd) +  &
                    (1.0 + Le * dz / tsurf(i))**(-grav / (Le - 0.5) / rgasd)) * 0.5
         end if
         mplume = ps / grav * area * (1.0 - work) !/* eqn 16 */
               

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
      pltop(i) = dz ! once convergence happens, keep that plume top height (m) in the 2D array

   
  ! *** Calculate the vertical distribution from plume injection height (fractions of the total) ***
  ! assuming that the mixing ratio of smoke emissions to clear air is constant in the plume
  ! modelled after mach_cffeps_main.ftn90 from GEM-MACH-CFFEPS 
    
    totm = sum(x2demisf(i,:))  ! sum up mass of all species from the fire emissions
    if (totm > 0.0 .and. mplume > 0.0) then
       rsmoke = totm/mplume  ! mixing ratio of smoke
    else
       rsmoke = 0.0
    end if

  ! replace missing values or any negative plume heights with 0. */
    if (pltop(i) < 0.0) then
      pltop(i) = 0.0
      mplume = 0.0
    end if

   ! convert the vertical distribution from metres to model level indices
   ! Weight of each cell in the column above the fire hotspot
   do l = 1,ilev
   ! Evaluate position (model level) that is pltop from the ground up
      zplm_indx = l
      if (alt(i,l) >= pltop(i)) then
         exit
      end if
   end do
!
   zplm_nlay = ilev - zplm_indx + 1  ! find # of layers below ZPLM
   ! calculate smoke density below pltop (zplm)
   weight_f = 0.0
   weight_f(zplm_indx:ilev) = rho(i,zplm_indx:ilev) * rsmoke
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
      weight(i,l) = weight(i,l) / (alt(i,l) - alt(i,l+1))
   end do
   weight(i,ilev) = weight(i,ilev) / alt(i,ilev)
    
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

