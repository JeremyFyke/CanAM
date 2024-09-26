!> \file
!> \brief Option to calculate CFFEPS-based wild fire plume height from fire energy.
!!
!! @author Cynthia Whaley
!   

subroutine plumeheight(x2demisf,fienrow,fabrow,throw,pressg, &
                       il1,il2,ilg,ilev,ntrac,zfire,pltop,zh,ph,&
		       shj,ztmst,cell_area)
  
  use agcm_types_mod,  only: phys_options
 ! use phys_consts,     only: grav, rgas

  implicit none

  integer, intent(in) :: ntrac  !< Total number of tracers in atmospheric model \f$[unitless]\f$
  integer, intent(in) :: il1    !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2    !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilev   !< Number of vertical levels \f$[unitless]\f$
  integer, intent(in) :: ilg    !< Total number of atmospheric columns \f$[unitless]\f$
  real, intent(in), dimension(ilg,ntrac) :: x2demisf !< 2D wildfire emissions \f$[kg/m^2/s]\f$
  real, intent(in), dimension(ilg,ilev)  :: shj    !< Eta-level for mid-point of thermodynamic layer \f$[unitless]\f$
  real, intent(in), dimension(ilg,ilev)  :: throw    !< Physics internal field for temperature \f$[K]\f$
  real, intent(in), dimension(ilg,ilev)  :: zh !< altitude at mid-layer \f$[m]\f$
  real, intent(in), dimension(ilg,ilev)  :: ph !< pressure at mid-layer \f$[hPa]\f$
  real, intent(in), dimension(ilg) :: fienrow        !< fire plume energy for the day (Qt) \f$[J]\f$
  real, intent(in), dimension(ilg) :: fabrow         !< fire area burned for the day \f$[km^2]\f$
  real, intent(in), dimension(ilg) :: pressg         !< surface pressure \f$[mb]\f$
  real, intent(in), dimension(ilg) :: cell_area      !< grid cell area \f$[km^2]\f$
  real, intent(in) :: ztmst                          !< advection time step \f$[seconds]\f$ 

  real, intent(out), dimension(ilg,ilev,ntrac) :: zfire  !< vertically distributed fire plume emissions  \f$[kg/sec/m^2]\f$
  real, intent(out), dimension(ilg) :: pltop !< plume top height \f$[m]\f$
  
  ! parameters:
  integer, parameter :: imax = 12000 ! 12 km max plume height, which is 2km higher than that in CFFEPS
  real, parameter    :: cpd = 1005.0 ! heat capacity of dry air \f$[J kg-1 K-1]\f$
  real, parameter    :: rgasd = 287.05  ! universal gas constant (change to phys_const, rgas?)
  real, parameter    :: Ld = -0.0098	! dry adiabatic lapse rate of 9.8 degrees per km (negative with height) \f$[degrees/m]\f$
  real, parameter    :: grav = 9.8      ! gravitational acceleration \f$[m/s]\f$
  real, parameter    :: rgas = 287.05   ! gas constant  \f$[J kg-1 K-1]\f$
    
  ! internal work variables
  real :: dz
  real :: ddz
  real :: area		! area burned in m^2
  real :: Le            ! environmental lapse rate [oC/m] 
  real :: Le1, Le2, Le3, Le4  ! Le for surface to 850,700,500,200hPa, respectively [oC/m] 
  real :: ps		! surface pressure in pa
  real :: q		! energy per unit mass required to modify the atmosphere above the fire plume [J/kg]
  real :: Qatm		! total energy needed to heat plume to dry adiabat [J]
  real :: work          ! work to lift the fire plume (part of q eqn)
  real :: mplume	! mass of the cylindrical plume [kg]
  real :: rsmoke	! mixing ratio of smoke to clear air [g/kg]
  real :: totm		! sum up the fire emissions from all species
  real :: weight_f_sum
  integer :: zplm_nlay  ! number of vertical layers from surface to pltop
  integer :: zplm_indx  ! vertical index of the pltop [unitless]
  integer :: ii, i, l, n
  integer :: ref1, ref2, ref3, ref4, ref5
  real, dimension(ilg,ilev) :: rho	! air density in [g/m^3]
  real, dimension(ilg,ilev) :: weight	! fraction of total fire emissions in each vertical layer
  real, dimension(ilev)     :: weight_f ! sum of weighting factors for normalization
  real, dimension(ilg)      :: tsurf	! surface temperature
  real :: temp, tmpmax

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
 Le = 0.
 Le1 = 0.
 Le2 = 0.
 Le3 = 0.
 Le4 = 0.
 dz = -999.0  

 ! *** Start loop over each horizontal grid ***
 do i = il1,il2

   ! * initial calculations * 
   ps = pressg(i) * 100.	! convert mb to pa
   area=fabrow(i)*1000.*1000.	! burned area, converted from km^2 to m^2 for calculations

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
       rho(i,l) = ph(i,l)*100/(rgasd * throw(i,l))  ! multiply ph in hPa by 100 to get in Pa
     else
       rho(i,l) = 0.0
     end if
   end do
   
   ! get surface temperature:
   tsurf(i) = throw(i,ilev)  ! the last vertical level is the surface level
    
   
   ! Calculate the environmental lapse rate at several reference altitude layers (ref2-5) 
   if ((zh(i,ref2) - zh(i,ref1)) /= 0.0) then
      Le1 = (throw(i,ref2) - throw(i,ref1)) / (zh(i,ref2) - zh(i,ref1)) ! Le from surface to 850hPa
      Le2 = (throw(i,ref3) - throw(i,ref1)) / (zh(i,ref3) - zh(i,ref1)) ! Le from surface to 700hPa
      Le3 = (throw(i,ref4) - throw(i,ref1)) / (zh(i,ref4) - zh(i,ref1)) ! Le from surface to 500hPa
      Le4 = (throw(i,ref5) - throw(i,ref1)) / (zh(i,ref5) - zh(i,ref1)) ! Le from surface to 200hPa
   end if
   
  ! *** Calculate the fire plume injection height (dz, pltop) from fire energy (fienrow) in meters ***
  ! From Anderson et al (2011)
!/* 1. a.
   
   ! total fire emissions could be from ctem or could be from input file, but plume height calculations only
   ! work if from CTEM, b/c then we have fienrow (fire energy).

   totm = sum(x2demisf(i,:)) ! sum up mass of all species from the fire emissions
   if(fienrow(i) > 0.0) then  ! only if there are fire emissions

     ! write(*,*) 'fienrow for this fire is',fienrow(i)
      
      dz = 1000.0    ! // first guest at height, in m
      ddz = 1000.0   ! // step used in the iterative process
      Le = Le1       ! // first try, set Le to Le1
    !  write(*,*) 'Le for this fire is',Le

      ii = 0
      do while ((ii < imax) .and. (abs(ddz) >= 1.0))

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
         Qatm = q * mplume / 1e6      !  /* eqn 17 */ 
	 ![CW] Reducing Qatm above by dividing by 1e6 gets PLH reasonable results. It's either a m^2--km^2 conversion, or 
	 ! ...could be related to the mass of the plume being only the mass of BC+OC+SO2, perhaps?
	! write(*,*) 'Qatm is',Qatm

!/* 3.f. If energy required to heat the air mass (Qatm) is greater than 
!        plume energy (fienrow), halve the height-step size and reduce the height, 
!        otherwise increase the height */
         if (Qatm > fienrow(i)) then
            ! // overshot the top, reduce the height-step size
            ddz = 0.5 * ddz
            dz = dz - ddz
         else
            dz = dz + ddz
         end if

         ! decision tree on Le calculation         
	 if (dz>2000. .and. dz<=4000.) then
	   Le = Le2
	 else if (dz>4000. .and. dz<=7000.) then
	   Le = Le3
	 else if (dz>7000.) then
	   Le = Le4
	 else
	   Le = Le1
	 end if
         ii = ii + 1
!/* 3.g. Repeat calculations until the height-step size is less than a metre */
            !/* expect this to converge to within less than a metre */      
      end do
      pltop(i) = dz ! once convergence happens, keep that plume top height (m) in the 2D array
    !  write(*,*) 'plume height is', dz, pltop(i)  ! this is 1.2E7 over random ocean horizontal stripes, which is clearly an error. Fien values are fine.
      
   else   ! set plume top to zero if there is no fire in the grid cell
      pltop(i) = 0.0  
   
   end if  ! End of the if(fienrow> 0.0) from line 146.


  ! *** Calculate the vertical distribution from plume injection height (fractions of the total) ***
  ! assuming that the mixing ratio of smoke emissions to clear air is constant in the plume
  ! modelled after mach_cffeps_main.ftn90 from GEM-MACH-CFFEPS 
    
    if (totm > 0.0 .and. mplume > 0.0) then
       rsmoke = totm/mplume  ! mixing ratio of smoke
    else
       rsmoke = 0.0
    end if

  ! replace missing values or any negative plume heights with 0. */
 !   if (pltop(i) < 0.0 .or. pltop(i) > imax) then   ! these shouldn't happen, but do.
    if (pltop(i) < 0.0) then  
      pltop(i) = 0.0
      mplume = 0.0
    end if

   ! convert the vertical distribution from metres to model level indices
   ! Weight of each cell in the column above the fire hotspot
   do l = 1,ilev
   ! Evaluate position (model level) that is pltop 
      zplm_indx = l
      if (zh(i,l) <= pltop(i)) then
         exit
      end if
   end do
 !  if (fienrow(i)>0.0) then
 !     write(*,*) 'vertical index of pltop:',zplm_indx
 !  end if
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
      weight(i,l) = weight(i,l) / (zh(i,l) - zh(i,l+1))
   end do
   weight(i,ilev) = weight(i,ilev) / zh(i,ilev)

  ! Debugging write statement:
   if (fienrow(i) > 0.0) then  ! only if there are fire emissions
      write(*,*) 'The weight in each vertical level is:',weight(i,:)
      write(*,*) 'The sum of the weights across vertical levels is:',sum(weight(i,:))
   end if
    
 end do ! *** End loop over each horizontal grid ***

  ! multiply the total fire emissions by the weight in each layer to get emissions per layer
 do l = 1,ilev
   do i=il1, il2
     do n=1,ntrac
      !  zfire(i,l,n) = weight(i,l) * x2demisf(i,n)
      ! this is closer to the GM-CFFEPS code:
        zfire(i,l,n) = weight(i,l)*1.E6*ztmst/(cell_area(i)*rho(i,l)) * x2demisf(i,n)  
     end do 
   end do
 end do 

   ! Debugging write statement:
 do i=il1, il2
   if (fienrow(i) > 0.0) then  ! only if there are fire emissions
      write(*,*) 'The sum of the 2D emissions is (for one location, all species):',sum(x2demisf(i,:))
      write(*,*) 'The sum of the 3D emissions is (should be same as 2D):',sum(zfire(i,:,:))
   end if 
 end do


 ! debugging:
 temp=0.
 n=0
 do i=il1,il2
    if (pltop(i)>0.0) then
       temp = temp+pltop(i)
       n=n+1
    end if
 end do
 if (n>0) then
    temp = temp/n   ! compute the 'global' (subset) mean of pltops.
    tmpmax = maxval(pltop)
    write(*,*) 'pltop, max and mean (of non-zero) are (m):',tmpmax, temp
 end if



 return
end subroutine plumeheight
!> \file
!> Plume height calculation was modelled off of that for the Canadian Forest Fire Emission 
!! Prediction System (CFFEPS). See Anderson (2011) report and Chen et al (2019)
!! 

