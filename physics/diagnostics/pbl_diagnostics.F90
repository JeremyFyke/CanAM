!> \file pbl_diag_mod.F90
!> \brief Brief description of the routine purpose.
!!
!! @author Carsten Abraham
!

module pbl_diag_mod


    implicit none

    public :: pbl_diag

    contains

       subroutine pbl_diag(phys_arrays, qrow, throw, urow, vrow, tfrow,          &
                           pressg,                                               & 
                           shj, shtj, sgj, sgbj, shtxkj, shxkj,                  &
                           ilev, il1, il2, ilg, ntile, ishf, lstag,              &
                           cdmrot,z0_momentum_rot,z0_heat_rot,                   &
                           qgrot,qfsrot,hfsrot)

           use agcm_types_mod,  only: phys_arrays_type

           use agcm_types_mod,  only: phys_options,    &       !> derived type for physical options
                                      phys_diag                !> derived type for physical diagnostics
           use phys_functions,  only: physical_height          !> routine to calculate the physical height above the surface

           use phys_consts,     only: vkc                      !> von Karman constant
           
           implicit none
           
           class(phys_arrays_type), intent(inout) :: phys_arrays    !> derived type for physical arrays
        
           ! Array dimension information 
           integer, intent(in) :: il1   !< Index of first atmospheric column for calculations \f$[unitless]\f$
           integer, intent(in) :: il2   !< Index of last atmospheric column for calculations \f$[unitless]\f$
           integer, intent(in) :: ilg   !< Total number of atmospheric columns \f$[unitless]\f$
           integer, intent(in) :: ilev  !< Total number of atmospheric levels \f$[unitless]\f$
           integer, intent(in) :: ntile !< Number of surface tiles \f$[unitless]\f$
           integer, intent(in) :: ishf  !< Timestep interval to save high frequency output \f$[unitless]\f$

           ! Logical switches
           logical :: lstag    !< Switch to indicate whether it is staggared or not (false = unstaggered; true = staggered)
   
           ! Prognostic variables on model levels
           real, intent(in), dimension(ilg,ilev)   :: qrow   !< specific humidity on model levels \f$[kg kg-1]\f$ 
           real, intent(in), dimension(ilg,ilev)   :: urow   !< zonal wind on model levels \f$[m s-1]\f$   
           real, intent(in), dimension(ilg,ilev)   :: vrow   !< meridional wind on model levels \f$[m s-1]\f$  
           real, intent(in), dimension(ilg,ilev)   :: throw  !< temperature on model levels \f$[K]\f$       
           real, intent(in), dimension(ilg,ilev+1) :: tfrow  !< temperature at thermodynamic interfaces \f$[K]\f$
           real, intent(in), dimension(ilg)        :: pressg !< Surface pressure \f$[Pa]\f$
           real, intent(in), dimension(ilg,ilev)   :: sgj    !< Eta-level for mid-point of the momentum layer \f$[unitless]\f$
           real, intent(in), dimension(ilg,ilev)   :: sgbj   !< Eta-level for base of momentum layers \f$[unitless]\f$
           real, intent(in), dimension(ilg,ilev+1) :: shtj   !< Eta-level for top of thermodynamic layer, plus eta-level for surface (base of lowest layer) \f$[unitless]\f$
           real, intent(in), dimension(ilg,ilev)   :: shj    !< Eta-level for mid-point of thermodynamic layer \f$[unitless]\f$
           real, intent(in), dimension(ilg,ilev)   :: shtxkj !< sigma**(rgas/cpres) at layers tops \f$[unitless]\f$
           real, intent(in), dimension(ilg,ilev)   :: shxkj  !< sigma**(rgas/cpres) at layers centres \f$[unitless]\f$
         
           ! Atmospheric surface layer variables deruived in the land module 
           real, intent(in), dimension(ilg,ntile)  :: cdmrot          !< surface layer drag coefficient for momentum over each tile \f$[unitless]\f$
           real, intent(in), dimension(ilg,ntile)  :: z0_momentum_rot !< surface roughness for momentum over each tile \f$[m]\f$
           real, intent(in), dimension(ilg,ntile)  :: z0_heat_rot     !< surface roughness for heat over each tile \f$[m]\f$
           real, intent(in), dimension(ilg,ntile)  :: qfsrot          !< surface moisture flux over each tile \f$[kg m-2 s-1]\f$
           real, intent(in), dimension(ilg,ntile)  :: hfsrot          !< surface heat flux over each tile \f$[W m-2]\f$
           real, intent(in), dimension(ilg,ntile)  :: qgrot           !< specific humidity in the atmospheric surface layer directly above the surface \f$[kg kg-1]\f$

           ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
           ! * internal arrays

           real, dimension(ilg,ilev) :: p_therm_mid              !< Pressure on thermodynamic mid-levels \f$[Pa]\f$
           real, dimension(ilg,ilev) :: z_therm_mid              !< Physical height of thermodynamic mid-levels \f$[m]\f$
           real, dimension(ilg,ilev) :: p_therm_interface        !< Pressure on thermodynamic interface-levels \f$[Pa]\f$
           real, dimension(ilg,ilev) :: z_therm_interface        !< Physical height of thermodynamic interface-levels \f$[m]\f$
           real, dimension(ilg,ilev) :: temp_therm_mid           !< temperature at thermodynamic level midpoints \f$[K]\$f
           real, dimension(ilg,ilev) :: temp_therm_interface     !< temperature and thermodynamic level interfaces \f$[K]\$f

           ! atmospheric variables on model levels 
           real, dimension(ilg,ilev) :: q   !> specfic humidity on model levels \f$[kg kg-1]\f$
           real, dimension(ilg,ilev) :: t   !> temperature on model levels \f$[K]\f$
           real, dimension(ilg,ilev) :: u   !> zonal wind on model levels \f$[m s-1]\f$
           real, dimension(ilg,ilev) :: v   !> meridional wind on model level \f$[m s-1]\f$
   

           ! planetary boundary layer diagnostic arrays
           real, dimension(ilg,phys_diag%iz_pbl_state) :: pbl_t  !< estimated temperature at predefined levels in the planetary boundary layer \f$[K]\f$
           real, dimension(ilg,phys_diag%iz_pbl_state) :: pbl_q  !< estimated specific humidity at predifined levels in the planetary boundary layer \f$[kg k-1]\f$
           real, dimension(ilg,phys_diag%iz_pbl_state) :: pbl_u  !< estimated zonal wind component at predifined levels in the planetary boundary layer \f$[m s-1]\f$
           real, dimension(ilg,phys_diag%iz_pbl_state) :: pbl_v  !< estimated meridional wind component at predifined levels in the planetary boudnary layer \f$[m s-1]\f$
           
           
           ! Variables to translate CanAM names into different 
           real, dimension(ilg) :: p_surf   !> surface pressure \f$[Pa]\f$
           real, dimension(ilg) :: t_surf   !> aggregated surface temperature \f$[K]\f$
           
           ! Tiled information 
           real, dimension(ilg,ntile)  :: fraction_surface_type_ntile  !> atmospheric grid box fraction of surface tiles \f$[unitless]\f$
           
           real, dimension(ilg,ntile)  :: t_surf_ntile                 !> surface temperature on tiles \f$[K]\f$
           real, dimension(ilg,ntile)  :: q_surf_ntile                 !> surface specific humidity \f$[kg kg-1]\f$
           real, dimension(ilg,ntile)  :: cdm_surf_lay_ntile           !> drag coefficient of atmospheric surface layer \f$[unitless]\f$           
           real, dimension(ilg,ntile)  :: moist_flux_surface_ntile     !> surface moisture flux on tiles \f$[kg m-2 s-1]\f$
           real, dimension(ilg,ntile)  :: heat_flux_surface_ntile      !> surface heat flux on tiles \f$[W m-2]\f$

         

           real :: savehf  !< factor for aggregating variables to high-frequency output 

           ! Loop - indexing variables
           integer :: il   !< loop-index for latitudes 
           integer :: l    !< loop-index for atmospheric levels 


           ! Translate variables into names that are more intuitive for Carsten (this is not meant to be an insult) 
           temp_therm_mid = throw
           temp_therm_interface = tfrow
           p_surf = pressg 
           t_surf = phys_arrays%gtrow

           q = qrow
           t = throw
           u = urow
           v = vrow

           t_surf_ntile = phys_arrays%gtrot
           q_surf_ntile = qgrot 
           moist_flux_surface_ntile = qfsrot
           heat_flux_surface_ntile  = hfsrot
           cdm_surf_lay_ntile = cdmrot


           ! Derive the physical heights of the thermodynamic and dynamics layers
           call physical_height( z_therm_mid, p_therm_mid, z_therm_interface, p_therm_interface,   &  
                                 temp_therm_mid, temp_therm_interface, p_surf, t_surf,             &
                                 shj, shtj,                                                        &
                                 ilg, il1, il2, ilev)
           print*, '~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~'
           print*, lstag, z_therm_mid(1,:),z_therm_interface(1,:)
           print*, '~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~'
           ! Estimate the boundary layer state variables at predefined heights above the surface
           ! The heights can be specified in canam_settings namelist
           if (phys_diag%switch_pbl_state_heights) then 
               
               call pbl_state_heights( pbl_t, pbl_q, pbl_u, pbl_v, t, q, u, v,                   &
                                       z_therm_mid, shtxkj, shxkj, p_therm_mid,                  & 
                                       ilg, il1, il2, ilev, ntile,                               & 
                                       cdm_surf_lay_ntile, fraction_surface_type_ntile,          &
                                       z0_momentum_rot, z0_heat_rot, q_surf_ntile, t_surf_ntile, & 
                                       moist_flux_surface_ntile, heat_flux_surface_ntile)

               if (ishf/=0) then
                  savehf         = 1./real(ishf)
                  do il=il1,il2
                    do l=1,phys_diag%iz_pbl_state
                        phys_arrays%upblrol(il,l) = pbl_u(il,l)
                        phys_arrays%vpblrol(il,l) = pbl_v(il,l)
                        phys_arrays%tpblrol(il,l) = pbl_t(il,l)
                        phys_arrays%qpblrol(il,l) = pbl_q(il,l)
                        phys_arrays%upblrow(il,l) = phys_arrays%upblrow(il,l) + pbl_u(il,l) * savehf          
                        phys_arrays%vpblrow(il,l) = phys_arrays%vpblrow(il,l) + pbl_v(il,l) * savehf          
                        phys_arrays%tpblrow(il,l) = phys_arrays%tpblrow(il,l) + pbl_t(il,l) * savehf          
                        phys_arrays%qpblrow(il,l) = phys_arrays%qpblrow(il,l) + pbl_q(il,l) * savehf          
                    end do
                  end do
               end if
           end if
           ! Carsten: In the future wind gusts will be estimated here
           ! Estimate wind gusts
           ! if (switch_pbl_gust) then
           !     call pbl_gust()
           ! end if 
   
           return
       end subroutine pbl_diag



       subroutine pbl_state_heights( pbl_t, pbl_q, pbl_u, pbl_v, t, q, u, v,             &
                                     z_therm_mid,  shtxkj, shxkj, p_therm_mid,           &  
                                     ilg, il1, il2, ilev,  ntile,                        &
                                     cdm_surf_lay_ntile, fraction_surface_type_ntile,    &
                                     z0_momentum_rot,z0_heat_rot,                        &
                                     q_surf_ntile,t_surf_ntile,                          & 
                                     moist_flux_surface_ntile, heat_flux_surface_ntile)
          
           use interpolation,   only: pw_linear_inter_1d       !> piecewise linear interpolation function 
           use agcm_types_mod,  only: phys_options,    &       !> derived type for physical options
                                      phys_diag                !> derived type for physical diagnostics
           use phys_consts,     only: vkc,       &             !> van Karman constant
                                      grav,      &             !> acceleration due to gravity 
                                      rgas,      &             !> gas constant of dry air 
                                      tvfa,      &             !> factor for virtuel temperature calculations
                                      cpres,     &             !> atmospheric heat capactiy at constant pressure
                                      vmin                     !> minimum wind speed

           use surface_layer,   only: stability_function_momentum,   &  !> Stability functions for momentum
                                      stability_function_heat           !> Stability functions for heat

           implicit none 

           real, dimension(ilg,phys_diag%iz_pbl_state), intent(inout) :: pbl_t  !> temperature estimated on defined heights in the planetary boundary layer \f$[K]\f$
           real, dimension(ilg,phys_diag%iz_pbl_state), intent(inout) :: pbl_q  !> specific humidity estiamted on defined heights in the planetaray boundary layer \f$[m]\f$
           real, dimension(ilg,phys_diag%iz_pbl_state), intent(inout) :: pbl_u  !> zonal wind estimated on defined heights in the planetary boundary layer \f$[m s^{-1}]\f$
           real, dimension(ilg,phys_diag%iz_pbl_state), intent(inout) :: pbl_v  !> meridional wind estiamted on defined heights in the planetary boundary layer \f$[m s^{-1}]\f$
           
           real, dimension(ilg,ilev), intent(in) :: z_therm_mid    !< Physical height of thermodynamic mid-levels \f$[m]\f$
           real, dimension(ilg,ilev), intent(in) :: shtxkj         !< sigma**(rgas/cpres) at layers tops \f$[unitless]\f$
           real, dimension(ilg,ilev), intent(in) :: shxkj          !< sigma**(rgas/cpres) at layers tops \f$[unitless]\f$
           real, dimension(ilg,ilev), intent(in) :: p_therm_mid    !< Pressure on thermodynamic mid-levels \f$[Pa]\f$

           real, intent(in), dimension(ilg,ilev)       :: q  !< specific humidity on model levels \f$[kg kg^{-1}]\f$
           real, intent(in), dimension(ilg,ilev)       :: u  !< zonal wind on model levels \f$[m s^{-1}]\f$
           real, intent(in), dimension(ilg,ilev)       :: v  !< meridional wind on model levels \f$[m s^{-1}]\f$.
           real, intent(in), dimension(ilg,ilev)       :: t  !< temperature on model levels \f$[K]\f$

           real, intent(in), dimension(ilg,ntile)      :: moist_flux_surface_ntile !> surface moisture flux on tiles \f$[kg m-2 s-1]\f$
           real, intent(in), dimension(ilg,ntile)      :: heat_flux_surface_ntile  !> surface heat flux on tiles \f$[W m-2]\f$ 

           integer, intent(in) :: il1   !< Index of first atmospheric column for calculations \f$[unitless]\f$
           integer, intent(in) :: il2   !< Index of last atmospheric column for calculations \f$[unitless]\f$
           integer, intent(in) :: ilg   !< Total number of atmospheric columns \f$[unitless]\f$
           integer, intent(in) :: ilev  !< Total number of atmospheric levels \f$[unitless]\f$
           integer, intent(in) :: ntile !< Number of tiles \$[unitless]\f$

           real, intent(in), dimension(ilg,ntile)     :: cdm_surf_lay_ntile !< Variable description\f$[units]\f$
           real, intent(in), dimension(ilg,ntile)     :: z0_momentum_rot !< Variable description\f$[units]\f$
           real, intent(in), dimension(ilg,ntile)     :: z0_heat_rot !< Variable description\f$[units]\f$
           real, intent(in), dimension(ilg,ntile)     :: fraction_surface_type_ntile !< Variable description\f$[units]\f$

           real, intent(in),  dimension(ilg,ntile)       :: q_surf_ntile
           real, intent(in),  dimension(ilg,ntile)       :: t_surf_ntile
             

           ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
           ! * internal work arrays

           real :: ustar   !< friction velocity \f$[m s^-1]\f$ 
           real :: rho     !< density \f$[kg m^{-3}]\f$
           real :: rfx     !< latent heat flux \f$[W m-2]\f$
           real :: tpot    !< potential temperature \f$[K]\f$
           real :: tvpot   !< virtuel potential temperatue \f$[K]\f$

           real, dimension(3) :: surf_wind
           integer            :: surf_wind_min_ind
           real, dimension(2) :: surf_wind_diff
           real, dimension(2) :: surf_temp_diff
           real, dimension(2) :: surf_q_diff

           real, parameter :: roughness_min = 1E-6    !< Minimum surface rouhgness for heat and momentum \f$[m]\f$. This should be an adjustable parameter in 
                                                      !< future versions. It is generally necessary because some surface roughnesses are passed through the code 
                                                      !< as zeros. 
           real, parameter :: Prandtl_turb = 1.       !< Turbulent Prandtl number. This should be an adjustable parameter consistently 
                                                      !< throughout the code \f$[unitless]\f$

           ! Intger variables for loops
           integer :: i              ! index of the atmospheric column
           integer :: l              ! index of the atmospheric level
           integer :: l_surf         ! number of diagnostic levels within the atmospheric surface layer
           integer :: i_tile         ! index for tiling loop


           real :: z_ref             ! height of lowest model level \f$[m]\f$
           
           real :: z0_h              ! surface roughness for heat \f$[m]\f$ 
           real :: z0_m              ! surface roughness for momentum \f$[m]\f$
           
           
           real :: wind_surf       
           real :: wind_ilev          ! wind speed of the lowest model level 
           
       
           real :: t_surf
           real :: q_surf
           real :: psi_m_z0
           real :: psi_m_zref
           real :: psi_m_z0_1
           real :: psi_m_zref_1
           real :: psi_m_z0_2
           real :: psi_m_zref_2
           real :: psi_m_z0_3
           real :: psi_m_zref_3
           real :: psi_h_z0
           real :: psi_h_zref
           real :: psi_h_z0_1
           real :: psi_h_zref_1
           real :: psi_h_z0_2
           real :: psi_h_zref_2
           real :: psi_h_z0_3
           real :: psi_h_zref_3

           
           
           real :: rfx_2
           
           
           real :: virt_tpot_flx
           real :: vptflx_2
           real :: mol_inv
           real :: qstar 
           real :: tstar

           real :: tvirta
           real :: tvirtg
           real :: ri_b 
           real :: crib

           real :: wind_surf_rb
           real :: wind_surf_zeta

           real :: t_surf_zeta
           real :: t_surf_rb
           
           real :: q_surf_zeta
           real :: q_surf_rb

           real :: psi_m_z0_rb
           real :: psi_m_zref_rb
           real :: psi_m_z0_zeta
           real :: psi_m_zref_zeta

           real :: fact_h
           real :: fact_m
           real :: fact_q

           real :: calc_temp_zeta
           real :: calc_temp_rb
           real :: calc_wind_zeta
           real :: calc_wind_rb
           real :: calc_q_zeta
           real :: calc_q_rb

           real :: calc_temp
           real :: calc_wind
           real :: calc_q

           real :: wind_surf_print
           real :: q_surf_print
           real :: t_surf_print

           ! Arrays to hold parameter information of correctoin functions that ensure 
           ! to adjust the profiles towards values at the the lowest model level 
           real, dimension(ntile)  ::  corr_fac_slope_wind_array 
           real, dimension(ntile)  ::  corr_fac_slope_temp_array 
           real, dimension(ntile)  ::  corr_fac_slope_q_array 
           real, dimension(ntile)  ::  corr_fac_intercept_wind_array 
           real, dimension(ntile)  ::  corr_fac_intercept_temp_array 
           real, dimension(ntile)  ::  corr_fac_intercept_q_array
           ! Arrays to hold information which atmospheric surface layer approximation
           ! is more accurate to predict lowest model level 
           !    1 : estimating profiles only on surface fluxes
           !    2 : estimating profiles on the bulk Richardson number of the flow 
           !        between surface and lowest model level 
           real, dimension(ntile)  ::  approx_wind
           real, dimension(ntile)  ::  approx_temp
           real, dimension(ntile)  ::  approx_q

           
           
          

           real :: z_eval 
           real :: z_eval_final
           real :: t_surface

          
           ! Loop over all latitudes
           do i = il1,il2
              l = 1
              if (phys_diag%z_pbl_state(1) < z_therm_mid(i,ilev)) then
                 ! Determine the number of leves within the atmospheric surface levels for which 
                 ! Approximation between the surface and first model level have to be determined. 
                 ! Here, the approach is chosen to adjust profiles such that smooth profiles within 
                 ! the boundary layer are estimated. That approach, however, causes the surface fluxes
                 ! and derived profiles to be NOT in equilibrium. This will be revised in the future 
                 ! by CARSTEN 
                 do while (phys_diag%z_pbl_state(l) < z_therm_mid(i,ilev))
                    l = l + 1
                 end do
                 l = l -1    
                 ! Determine surfaec fluxes and stability relationships for Monin-Obukhov similarity theory 
                 ! This will be revised in the future. The surface fluxes for all sub-categories of the land
                 ! tiles should be passed through from CLASSIC. Due to adjusting vertical diffusion 
                 ! surface fluxes need to be recalculated, hwoever, detailed land surface information are not 
                 ! provided. CARSTEN will revise the whole surfaec layer in the future. There are inconsistencies
                 ! for lake tiles. The ocean surface roughness of ocean is not consistent with the wind-speed 
                 ! after vertical diffusion has been applied. Most problems originate over land due to the different 
                 ! tiles that are not provided. 
                 ! Current fix: The surface layer profiles are calculated for surface fluxes and for the stability 
                 ! of the lowest model level. Whichever of the approaches is closest to the wind at the lowest model 
                 ! level and within 10% of the wind magnitude is chosen for the surface layer approximations. If 
                 ! calcualted winds at lowest model level deviate more than 10% and are low wind speed conditions (<3 m/s)
                 ! a logarithmic profile is simply extrapolated to the surface. Under those conditions the 
                 ! vertical flux-gradient relationships fail regularly as the surface layer is extremely shallow. 
                 ! This approach is just a fix for the moment and will be revised with more elaborate stable boundary layer 
                 ! by CARSTEN

                 ! Calculate variables that are required for the surface flux and lowest model level stabilities 
                 ! to correct logarithmic wind profiles 

                 wind_ilev = sqrt(u(i,ilev)**2 + v(i,ilev)**2 )
                 wind_ilev = max(vmin,wind_ilev)
                 z_ref = z_therm_mid(i,ilev)                     
                
                 wind_surf_rb = 0 
                 wind_surf_zeta = 0

                 t_surf_rb = 0
                 t_surf_zeta = 0

                 q_surf_rb = 0
                 q_surf_zeta = 0

                 approx_temp(:) = 0.
                 approx_wind(:) = 0.
                 approx_q(:)    = 0.

                 do i_tile=1,ntile
                    if ( fraction_surface_type_ntile(i,i_tile) > 0 ) then 
                       z0_m    = z0_momentum_rot(i,i_tile)
                       z0_m    = max(z0_m,roughness_min)
                       z0_h    = z0_heat_rot(i,i_tile)
                       z0_h    = max(z0_h,roughness_min)
                       
                       ! Variables needed for Monin-Obukhov based on suface fluxes alone
                       ustar=wind_ilev*sqrt(cdm_surf_lay_ntile(i,i_tile))
                       rho = p_therm_mid(i,ilev) / (rgas*t(i,ilev))
                       rfx_2 = moist_flux_surface_ntile(i,i_tile)/rho 
                       tpot = t(i,ilev)/shxkj(i,ilev)
                       tvpot=tpot*(1.+tvfa*q(i,ilev))/(1.-q(i,ilev))
                       virt_tpot_flx=(heat_flux_surface_ntile(i,i_tile)/(rho*cpres))*(1.+tvfa*q(i,ilev))+tvfa*rfx_2*tpot
                       mol_inv= -vkc*grav*virt_tpot_flx/(tvpot*(ustar**3))
                       qstar = -rfx_2/ustar
                       tstar=-virt_tpot_flx/ustar

                       ! Varibales needed for Monin-Obukhoc based on stability of lowest model level
                       crib=-grav*z_therm_mid(i,ilev)/(tvpot* wind_ilev**2)
                       tvirtg=t_surf_ntile(i,i_tile)* (1+tvfa * q_surf_ntile(i,i_tile))
                       ri_b = crib*(tvirtg-tvpot)

                       if (i_tile < 2 .or. i_tile > 4 ) then 
                           psi_m_zref_2  = stability_function_momentum("abdella1996",zeta=z_ref*mol_inv)
                           psi_m_z0_2    = stability_function_momentum("abdella1996",zeta=z0_m*mol_inv)
                           psi_h_zref_2  = stability_function_heat("abdella1996",zeta=z_ref*mol_inv)
                           psi_h_z0_2    = stability_function_heat("abdella1996",zeta=z0_h*mol_inv)
                       else
                           psi_m_zref_2  = stability_function_momentum("canesm51_lakes",zeta=z_ref*mol_inv)
                           psi_m_z0_2    = stability_function_momentum("canesm51_lakes",zeta=z0_m*mol_inv)
                           psi_h_zref_2  = stability_function_heat("canesm51_lakes",zeta=z_ref*mol_inv)
                           psi_h_z0_2    = stability_function_heat("canesm51_lakes",zeta=z0_h*mol_inv)
                       end if 
                          
                       if (i_tile < 2 .or. i_tile > 4 ) then 
                           psi_m_zref_3  = stability_function_momentum("canesm51",Ri_b=ri_b,z0_momentum=z0_m, & 
                                                                     z0_heat=z0_h,z_ref=z_ref,z_eval=z_ref, & 
                                                                     tvirta=tvpot, tvirtg=tvirtg, mag_wind=wind_ilev, &
                                                                     crib=crib)
                           psi_m_z0_3    = stability_function_momentum("canesm51",Ri_b=ri_b,z0_momentum=z0_m, & 
                                                                     z0_heat=z0_h,z_ref=z_ref,z_eval=z0_m, & 
                                                                     tvirta=tvpot, tvirtg=tvirtg, mag_wind=wind_ilev, & 
                                                                     crib=crib)
                           psi_h_zref_3  = stability_function_heat("canesm51",Ri_b=ri_b,z0_momentum=z0_m, & 
                                                                   z0_heat=z0_h,z_ref=z_ref,z_eval=z_ref, & 
                                                                   tvirta=tvpot, tvirtg=tvirtg, mag_wind=wind_ilev, &
                                                                   crib=crib)
                           psi_h_z0_3    = stability_function_heat("canesm51",Ri_b=ri_b,z0_momentum=z0_m, & 
                                                                   z0_heat=z0_h,z_ref=z_ref,z_eval=z0_h, & 
                                                                   tvirta=tvpot, tvirtg=tvirtg, mag_wind=wind_ilev, & 
                                                                   crib=crib)
                        else
                           ! There is no approximation for lakes using the stability of the lowest model level 
                           psi_m_zref_3  = stability_function_momentum("canesm51_lakes",zeta=z_ref*mol_inv)
                           psi_m_z0_3    = stability_function_momentum("canesm51_lakes",zeta=z0_m*mol_inv)
                           psi_h_zref_3  = stability_function_heat("canesm51_lakes",zeta=z_ref*mol_inv)
                           psi_h_z0_3    = stability_function_heat("canesm51_lakes",zeta=z0_h*mol_inv)
                        end if 

                        ! Calculation of wind 
                        calc_wind_zeta = ustar/vkc * (log (z_ref/z0_m) + psi_m_z0_2 - psi_m_zref_2 )
                        calc_wind_rb   = ustar/vkc * (log (z_ref/z0_m) + psi_m_z0_3 - psi_m_zref_3 )
                  
                        if (abs(wind_ilev - calc_wind_zeta) <= abs(wind_ilev - calc_wind_rb) ) then
                           approx_wind(i_tile) = 1
                           fact_m = 1 + (wind_ilev - calc_wind_zeta) / calc_wind_zeta
                           if (mol_inv < 0) then 
                              corr_fac_slope_wind_array(i_tile) = (fact_m -1) / (log(z_ref)-log(max(z0_m,roughness_min)))
                              corr_fac_intercept_wind_array(i_tile) = fact_m - corr_fac_slope_wind_array(i_tile) * log(z_ref)
                           else if (mol_inv > 0) then
                              corr_fac_slope_wind_array(i_tile) = (fact_m -1) / (z_ref-max(z0_m,roughness_min))
                              corr_fac_intercept_wind_array(i_tile) = fact_m - corr_fac_slope_wind_array(i_tile) * z_ref
                           end if 
                        else if (abs(wind_ilev - calc_wind_zeta) > abs(wind_ilev - calc_wind_rb) ) then
                           approx_wind(i_tile) = 2
                           fact_m = 1 + (wind_ilev - calc_wind_rb) / calc_wind_rb
                           if (ri_b < 0) then 
                              corr_fac_slope_wind_array(i_tile) = (fact_m -1) / (log(z_ref)-log(max(z0_m,roughness_min)))
                              corr_fac_intercept_wind_array(i_tile) = fact_m - corr_fac_slope_wind_array(i_tile) * log(z_ref)
                           else if (ri_b > 0) then
                              corr_fac_slope_wind_array(i_tile) = (fact_m -1) / (z_ref-max(z0_m,roughness_min))
                              corr_fac_intercept_wind_array(i_tile) = fact_m - corr_fac_slope_wind_array(i_tile) * z_ref
                           end if 
                        end if 

                        ! Calculation of temperature 
                        calc_temp_zeta = shxkj(i,ilev) * tstar/vkc * Prandtl_turb * &
                                (log (z_ref/z0_h) + psi_h_z0_2 -psi_h_zref_2 ) + t_surf_ntile(i,i_tile)
                        calc_temp_rb   = shxkj(i,ilev) * tstar/vkc * Prandtl_turb * &
                                (log (z_ref/z0_h) + psi_h_z0_3 -psi_h_zref_3 ) + t_surf_ntile(i,i_tile)

                        if (abs(t(i,ilev)-calc_temp_zeta) <= abs(t(i,ilev)-calc_temp_rb)) then  
                             approx_temp(i_tile) = 1 
                             fact_h =  1 + (t(i,ilev)-calc_temp_zeta)/calc_temp_zeta
                             if (mol_inv < 0) then 
                                corr_fac_slope_temp_array(i_tile) = (fact_h -1.-(t_surf_ntile(i,i_tile)-tpot)/10./t_surf_ntile(i,i_tile)) / (log(z_ref)-log(max(z0_h,roughness_min)))
                                corr_fac_intercept_temp_array(i_tile) = fact_h - corr_fac_slope_temp_array(i_tile) * log(z_ref)       
                             else if (mol_inv > 0) then
                                corr_fac_slope_temp_array(i_tile) = (fact_h -1 - max(z0_h,roughness_min)/z_ref) / (z_ref-max(z0_h,roughness_min))
                                corr_fac_intercept_temp_array(i_tile) = fact_h - corr_fac_slope_temp_array(i_tile) * z_ref       
                             end if 
                        else if (abs(t(i,ilev)-calc_temp_zeta) > abs(t(i,ilev)-calc_temp_rb)) then 
                             approx_temp(i_tile) = 2
                             fact_h =  1 + (t(i,ilev)-calc_temp_rb)/calc_temp_rb
                             if (ri_b < 0) then 
                                corr_fac_slope_temp_array(i_tile) = (fact_h -1.-(t_surf_ntile(i,i_tile)-tpot)/10./t_surf_ntile(i,i_tile)) / (log(z_ref)-log(max(z0_h,roughness_min)))
                                corr_fac_intercept_temp_array(i_tile) = fact_h - corr_fac_slope_temp_array(i_tile) * log(z_ref)       
                             else if (ri_b > 0) then
                                corr_fac_slope_temp_array(i_tile) = (fact_h -1 - max(z0_h,roughness_min)/z_ref) / (z_ref-max(z0_h,roughness_min))
                                corr_fac_intercept_temp_array(i_tile) = fact_h - corr_fac_slope_temp_array(i_tile) * z_ref       
                             end if 
                        end if 

                      
                        ! Calculation of q and its correction in order to be consistent with the profiles of the prognostic levels                       
                        calc_q_zeta = qstar/vkc * Prandtl_turb * &
                                (log (z_ref/z0_h) + psi_h_z0_2 -psi_h_zref_2 ) + q_surf_ntile(i,i_tile)
                        calc_q_rb   = qstar/vkc * Prandtl_turb * &
                                (log (z_ref/z0_h) + psi_h_z0_3 -psi_h_zref_3 ) + q_surf_ntile(i,i_tile)

                        if (abs(q(i,ilev)-calc_q_zeta) <= abs(q(i,ilev)-calc_q_rb)) then  
                             approx_q(i_tile) = 1 
                             fact_q =  1 + (q(i,ilev)-calc_q_zeta)/calc_q_zeta
                             if (mol_inv < 0) then 
                                corr_fac_slope_q_array(i_tile) = (fact_q -1 - (q_surf_ntile(i,i_tile)-q(i,ilev))/q_surf_ntile(i,i_tile))/ (log(z_ref)-log(max(z0_h,roughness_min)))
                                corr_fac_intercept_q_array(i_tile) = fact_q - corr_fac_slope_q_array(i_tile) * log(z_ref)       
                             else if (mol_inv > 0) then
                                corr_fac_slope_q_array(i_tile) = (fact_q -1 - max(z0_h,roughness_min)/z_ref) / (z_ref-max(z0_h,roughness_min))
                                corr_fac_intercept_q_array(i_tile) = fact_q - corr_fac_slope_q_array(i_tile) * z_ref       
                             end if 
                        else if (abs(q(i,ilev)-calc_q_zeta) > abs(q(i,ilev)-calc_q_rb)) then 
                             approx_q(i_tile) = 2
                             fact_q =  1 + (q(i,ilev)-calc_q_rb)/calc_q_rb
                             if (ri_b < 0) then 
                                corr_fac_slope_q_array(i_tile) = (fact_q -1 - (q_surf_ntile(i,i_tile)-q(i,ilev))/q_surf_ntile(i,i_tile)) / (log(z_ref)-log(max(z0_h,roughness_min)))
                                corr_fac_intercept_q_array(i_tile) = fact_q - corr_fac_slope_q_array(i_tile) * log(z_ref)       
                             else if (ri_b > 0) then
                                corr_fac_slope_q_array(i_tile) = (fact_q -1 -max(z0_h,roughness_min)/z_ref) / (z_ref-max(z0_h,roughness_min))
                                corr_fac_intercept_q_array(i_tile) = fact_q - corr_fac_slope_q_array(i_tile) * z_ref       
                             end if 
                             
                        end if 
                        
                    end if 
                  end do 


                  ! Best approximation is found. Loop over all surface layer levels 
                  do l_surf = 1,l              
                     wind_surf = 0 
                     t_surf = 0
                     q_surf = 0 
                     t_surface = 0

                     
                     z_eval_final = 0
                     
                     do i_tile=1,ntile
                        if ( fraction_surface_type_ntile(i,i_tile) > 0 ) then 
                            z0_m    = z0_momentum_rot(i,i_tile)
                            z0_m    = max(z0_m,roughness_min)
                            !z0_m    = max(z0_m,1E-4)
                            z0_h    = z0_heat_rot(i,i_tile)
                            z0_h    = max(z0_h,roughness_min)

                            if (phys_diag%z_pbl_state(l_surf) > z0_m ) then 
                               z_eval = phys_diag%z_pbl_state(l_surf)
                            else
                               z_eval = phys_diag%z_pbl_state(l_surf) + z0_m
                            end if 
                           
                           
                  
                            ! Variables needed for Monin-Obukhov based on suface fluxes alone
                            ustar=wind_ilev*sqrt(cdm_surf_lay_ntile(i,i_tile))
                            rho = p_therm_mid(i,ilev) / (rgas*t(i,ilev))
                            rfx_2 = moist_flux_surface_ntile(i,i_tile)/rho
                            tpot = t(i,ilev)/shxkj(i,ilev)
                            tvpot=tpot*(1.+tvfa*q(i,ilev))/(1.-q(i,ilev))
                            virt_tpot_flx=(heat_flux_surface_ntile(i,i_tile)/(rho*cpres))*(1.+tvfa*q(i,ilev))+tvfa*rfx_2*tpot
                            mol_inv = -vkc*grav*virt_tpot_flx/(tvpot*(ustar**3))
                            qstar = -rfx_2/ustar
                            tstar = -virt_tpot_flx/ustar
                               
                            ! Varibales needed for bulk Richardson number approximations to lowest model level
                            crib=-grav*z_therm_mid(i,ilev)/(tvpot* wind_ilev**2)
                            tvirtg=t_surf_ntile(i,i_tile)* (1+tvfa * q_surf_ntile(i,i_tile))
                            ri_b = crib*(tvirtg-tvpot)
                            
                            if ( i_tile < 2 .or. i_tile > 4 ) then 
                               psi_m_zref_1 = stability_function_momentum("abdella1996",zeta=z_eval*mol_inv)
                               psi_m_z0_1   = stability_function_momentum("abdella1996",zeta=z0_m*mol_inv)
                               psi_h_zref_1 = stability_function_heat("abdella1996",zeta=z_eval*mol_inv)
                               psi_h_z0_1   = stability_function_heat("abdella1996",zeta=z0_h*mol_inv)
                            else
                               psi_m_zref_1 = stability_function_momentum("canesm51_lakes",zeta=z_eval*mol_inv)
                               psi_m_z0_1   = stability_function_momentum("canesm51_lakes",zeta=z0_m*mol_inv)
                               psi_h_zref_1 = stability_function_heat("canesm51_lakes",zeta=z_eval*mol_inv)
                               psi_h_z0_1   = stability_function_heat("canesm51_lakes",zeta=z0_h*mol_inv)
                            end if 

                                
                           if (i_tile < 2 .or. i_tile > 4 ) then 
                               psi_m_zref_2 = stability_function_momentum("canesm51",Ri_b=ri_b,z0_momentum=z0_m, & 
                                                                        z0_heat=z0_h,z_ref=z_ref,z_eval=z_eval, & 
                                                                        tvirta=tvpot, tvirtg=tvirtg, mag_wind=wind_ilev, &
                                                                        crib=crib)
                               psi_m_z0_2   = stability_function_momentum("canesm51",Ri_b=ri_b,z0_momentum=z0_m, & 
                                                                        z0_heat=z0_h,z_ref=z_ref,z_eval=z0_m, & 
                                                                        tvirta=tvpot, tvirtg=tvirtg, mag_wind=wind_ilev, & 
                                                                        crib=crib)
                               psi_h_zref_2  = stability_function_heat("canesm51",Ri_b=ri_b,z0_momentum=z0_m, & 
                                                                     z0_heat=z0_h,z_ref=z_ref,z_eval=z_eval, & 
                                                                     tvirta=tvpot, tvirtg=tvirtg, mag_wind=wind_ilev, &
                                                                     crib=crib)
                               psi_h_z0_2    = stability_function_heat("canesm51",Ri_b=ri_b,z0_momentum=z0_m, & 
                                                                     z0_heat=z0_h,z_ref=z_ref,z_eval=z0_h, & 
                                                                     tvirta=tvpot, tvirtg=tvirtg, mag_wind=wind_ilev, & 
                                                                     crib=crib)
                            else
                               ! There is no approximation for lakes using the stability of the lowest model level 
                               psi_m_zref_2 = stability_function_momentum("canesm51_lakes",zeta=z_eval*mol_inv)
                               psi_m_z0_2   = stability_function_momentum("canesm51_lakes",zeta=z0_m*mol_inv)
                               psi_h_zref_2 = stability_function_heat("canesm51_lakes",zeta=z_eval *mol_inv)
                               psi_h_z0_2   = stability_function_heat("canesm51_lakes",zeta=z0_h*mol_inv)
                            end if  
                    
                            
                            ! Wind speeds are corrected for the 
                            if (approx_wind(i_tile) == 1) then 
                                calc_wind = ustar/vkc * (log (z_eval/z0_m) + psi_m_z0_1 - psi_m_zref_1 )
                                if (mol_inv< 0 ) then 
                                     wind_surf = wind_surf + fraction_surface_type_ntile(i,i_tile)* calc_wind * &  
                                                 (log(z_eval) * corr_fac_slope_wind_array(i_tile) + & 
                                                  corr_fac_intercept_wind_array(i_tile))
                                     wind_surf_print = calc_wind * &  
                                                 (log(z_eval) * corr_fac_slope_wind_array(i_tile) + & 
                                                  corr_fac_intercept_wind_array(i_tile))
                                             
                                else if (mol_inv >= 0) then 
                                     wind_surf = wind_surf + fraction_surface_type_ntile(i,i_tile)* calc_wind * &  
                                                 (z_eval * corr_fac_slope_wind_array(i_tile) + & 
                                                  corr_fac_intercept_wind_array(i_tile))
                                     wind_surf_print = calc_wind * &  
                                                 (z_eval * corr_fac_slope_wind_array(i_tile) + & 
                                                  corr_fac_intercept_wind_array(i_tile))
                                end if                            
                            else if ((approx_wind(i_tile) == 2 )) then  
                                calc_wind = ustar/vkc * (log (z_eval/z0_m) + psi_m_z0_2 - psi_m_zref_2 )
                                if (ri_b< 0 ) then 
                                     wind_surf = wind_surf + fraction_surface_type_ntile(i,i_tile)* calc_wind * &  
                                                 (log(z_eval) * corr_fac_slope_wind_array(i_tile) + & 
                                                  corr_fac_intercept_wind_array(i_tile))
                                     wind_surf_print = calc_wind * &  
                                                 (log(z_eval) * corr_fac_slope_wind_array(i_tile) + & 
                                                  corr_fac_intercept_wind_array(i_tile))
                                else if (ri_b >= 0) then 
                                     wind_surf = wind_surf + fraction_surface_type_ntile(i,i_tile)* calc_wind * &  
                                                 (z_eval * corr_fac_slope_wind_array(i_tile) + & 
                                                  corr_fac_intercept_wind_array(i_tile))
                                     wind_surf_print = calc_wind * &  
                                                 (z_eval * corr_fac_slope_wind_array(i_tile) + & 
                                                  corr_fac_intercept_wind_array(i_tile))
                                end if                            
                            end if 
                            
                            ! Correct temperature/specific humidity profiles in case the profiles 
                            ! are out of the bounds from the surface and lowest model 
                            ! level temperatues/specfic humidity. Some surface fluxes are simply 
                            ! unrealistic and cause completely wrong profiles which need to be 
                            ! corrected. This is partially caused by not having correct surface tile 
                            ! information.  
                              ! calc_temp and calc_q are potential values of temperature and specific 
                              ! humidity, respectively. Theoretically this should 
                              ! be converted into temperature and specific humidity. 
                              ! The heights in the atmospheric surface layer, however, are not particularly
                              ! high and will decrease in the future such that they do not provide 
                              ! substantial imrovements (<1%) when converted. For computational 
                              ! efficieny the conversion is not done.  
                       
                            if (approx_temp(i_tile) == 1) then 
                               calc_temp = tstar/vkc* Prandtl_turb * ( &
                                           log (z_eval/z0_h) + psi_h_z0_1 -psi_h_zref_1) + & 
                                           t_surf_ntile(i,i_tile)
                               if (mol_inv < 0) then 
                                    t_surf_print  = calc_temp * & 
                                               ( log(z_eval) * corr_fac_slope_temp_array(i_tile) + & 
                                                corr_fac_intercept_temp_array(i_tile))
                               else if (mol_inv >= 0) then 
                                     t_surf_print  = calc_temp * & 
                                               ( z_eval * corr_fac_slope_temp_array(i_tile) + & 
                                                corr_fac_intercept_temp_array(i_tile))
                               end if 
                            else if (approx_temp(i_tile) == 2 ) then 
                               calc_temp = tstar/vkc* Prandtl_turb * ( &
                                           log (z_eval/z0_h) + psi_h_z0_2 -psi_h_zref_2) + & 
                                           t_surf_ntile(i,i_tile)
                               if (ri_b < 0) then 
                                     t_surf_print  = calc_temp * & 
                                               ( log(z_eval) * corr_fac_slope_temp_array(i_tile) + & 
                                                corr_fac_intercept_temp_array(i_tile))
                               else if (ri_b >= 0) then 
                                     t_surf_print  = calc_temp * & 
                                               ( z_eval * corr_fac_slope_temp_array(i_tile) + & 
                                                corr_fac_intercept_temp_array(i_tile))
                               end if 
                            end if 

                            if ((t_surf_print >= t_surf_ntile(i,i_tile) .and. t_surf_print > t(i,ilev)) .or. & 
                                (t_surf_print <= t_surf_ntile(i,i_tile) .and. t_surf_print < t(i,ilev))) then  
                                if (abs(t_surf_ntile(i,i_tile)-t(i,ilev)) < 1.) then  
                                    call pw_linear_inter_1d(2, (/log(z_ref),log(z0_h)/), (/t(i,ilev),t_surf_ntile(i,i_tile)/),   &
                                                            1, (/log(z_eval)/), pbl_t(i,l_surf)) 
                                    t_surf_print=pbl_t(i,l_surf)
                                else 
                                    if ((approx_temp(i_tile) == 1 .and. mol_inv > 0.1) .or. & 
                                         (approx_temp(i_tile) == 2 .and. ri_b > 1)) then
                                        call pw_linear_inter_1d(2, (/z_ref,z0_h/), (/t(i,ilev),t_surf_ntile(i,i_tile)/),   &
                                                                1, (/z_eval/), pbl_t(i,l_surf)) 
                                        t_surf_print=pbl_t(i,l_surf)
                                    else
                                        call pw_linear_inter_1d(2, (/log(z_ref),log(z0_h)/), (/t(i,ilev),t_surf_ntile(i,i_tile)/),   &
                                                                1, (/log(z_eval)/), pbl_t(i,l_surf)) 
                                        t_surf_print=pbl_t(i,l_surf)
                                    end if 
                                end if 
                            end if 
                            ! Aggregate the temperature in the grid box
                            t_surf  = t_surf + fraction_surface_type_ntile(i,i_tile) * t_surf_print 

                     
                            if (approx_q(i_tile) == 1) then 
                               calc_q = qstar/vkc* Prandtl_turb * ( &
                                        log (z_eval/z0_h) + psi_h_z0_1 -psi_h_zref_1) + & 
                                        q_surf_ntile(i,i_tile)
                               if (mol_inv < 0) then 
                                    q_surf_print  = calc_q * & 
                                               ( log(z_eval) * corr_fac_slope_q_array(i_tile) + & 
                                                corr_fac_intercept_q_array(i_tile))
                               else if (mol_inv >= 0) then 
                                     q_surf_print  = calc_q * & 
                                               ( z_eval * corr_fac_slope_q_array(i_tile) + & 
                                                corr_fac_intercept_q_array(i_tile))
                               end if 
                            else if (approx_q(i_tile) == 2 ) then 
                               calc_q = qstar/vkc* Prandtl_turb * ( &
                                        log (z_eval/z0_h) + psi_h_z0_2 -psi_h_zref_2) + & 
                                        q_surf_ntile(i,i_tile)
                               if (ri_b < 0) then 
                                     q_surf_print  = calc_q * & 
                                               ( log(z_eval) * corr_fac_slope_q_array(i_tile) + & 
                                                corr_fac_intercept_q_array(i_tile))
                               else if (ri_b >= 0) then 
                                     q_surf_print  = calc_q * & 
                                               ( z_eval * corr_fac_slope_q_array(i_tile) + & 
                                                corr_fac_intercept_q_array(i_tile))
                               end if 
                            end if 

                            if ((q_surf_print >= q_surf_ntile(i,i_tile) .and. q_surf_print > q(i,ilev)) .or. & 
                                (q_surf_print <= q_surf_ntile(i,i_tile) .and. q_surf_print < q(i,ilev))) then  
                                if (abs(q_surf_ntile(i,i_tile)-q(i,ilev)) < 1.E-3) then  
                                    call pw_linear_inter_1d(2, (/log(z_ref),log(z0_h)/), (/q(i,ilev),q_surf_ntile(i,i_tile)/),   &
                                                            1, (/log(z_eval)/), pbl_q(i,l_surf)) 
                                    q_surf_print=pbl_q(i,l_surf)
                                else 
                                    if ((approx_q(i_tile) == 1 .and. mol_inv > 0.1) .or. & 
                                         (approx_q(i_tile) == 2 .and. ri_b > 1)) then
                                        call pw_linear_inter_1d(2, (/z_ref,z0_h/), (/q(i,ilev),q_surf_ntile(i,i_tile)/),   &
                                                                1, (/z_eval/), pbl_q(i,l_surf)) 
                                        q_surf_print=pbl_q(i,l_surf)
                                    else
                                        call pw_linear_inter_1d(2, (/log(z_ref),log(z0_h)/), (/q(i,ilev),q_surf_ntile(i,i_tile)/),   &
                                                                1, (/log(z_eval)/), pbl_q(i,l_surf)) 
                                        q_surf_print=pbl_q(i,l_surf)
                                    end if 
                                end if 
                            end if 
                            ! Aggreagte specific humidity over the tiles
                            q_surf  = q_surf + fraction_surface_type_ntile(i,i_tile) * q_surf_print 

                        end if 
                     end do
                    
                     ! Set the wind speed to minimal values in case it goes negative
                     ! Happens particulalry under extremely stable conditions
                     ! which are often produced particulalry over Antarctica when surface 
                     ! fluxes can't physically reasonably be corrected to match 
                     ! the pronostic lowest model level. This happens particulalry when 
                     ! ocean and land/ice have substantially different surface temperatures
                     if (wind_surf < 0) then 
                        wind_surf = vmin
                     end if 

                     ! Write the work fiels in the phys_array type 
                     pbl_t(i,l_surf) = t_surf 
                     pbl_q(i,l_surf) = q_surf 
                     ! Calculate the wind components by keeping the ratio to each other
                     if ( u(i,ilev) == 0 ) then 
                        pbl_u(i,l_surf) = 0.
                        pbl_v(i,l_surf) = sign(wind_surf, v(i,ilev))
                     else if ( v(i,ilev) == 0 ) then 
                        pbl_u(i,l_surf) = sign(wind_surf, u(i,ilev))
                        pbl_v(i,l_surf) = 0.
                     else 
                        pbl_u(i,l_surf) = sign(sqrt(wind_surf**2/(1+v(i,ilev)**2/u(i,ilev)**2)),u(i,ilev))
                        pbl_v(i,l_surf) = sign(sqrt(wind_surf**2/(1+u(i,ilev)**2/v(i,ilev)**2)),v(i,ilev))
                     end if 

                  end do 
               
              end if 
            
              ! Interpolate variables to output levels when requested levels are 
              ! within prognostic model leves
              call pw_linear_inter_1d(ilev, log(z_therm_mid(i,:)), t(i,:),   &
                                     (phys_diag%iz_pbl_state)-l, log(phys_diag%z_pbl_state(l+1:)), pbl_t(i,l+1:)) 
              call pw_linear_inter_1d(ilev, log(z_therm_mid(i,:)), u(i,:),   &
                                     (phys_diag%iz_pbl_state)-l, log(phys_diag%z_pbl_state(l+1:)), pbl_u(i,l+1:)) 
              call pw_linear_inter_1d(ilev, log(z_therm_mid(i,:)), v(i,:),   &
                                     (phys_diag%iz_pbl_state)-l, log(phys_diag%z_pbl_state(l+1:)), pbl_v(i,l+1:)) 
              call pw_linear_inter_1d(ilev, log(z_therm_mid(i,:)), q(i,:),   &
                                     (phys_diag%iz_pbl_state)-l, log(phys_diag%z_pbl_state(l+1:)), pbl_q(i,l+1:)) 

           end do 
           
           return

       end subroutine pbl_state_heights




   end module pbl_diag_mod