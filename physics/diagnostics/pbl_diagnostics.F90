!> \file pbl_diag_mod.F90
!> \brief Brief description of the routine purpose.
!!
!! @author Carsten Abraham
!

module pbl_diag_mod


    implicit none

    public :: pbl_diag

    contains

       subroutine pbl_diag(phys_arrays, xrow, qrow, throw, urow, vrow, tfrow,    &
                           pressg,                                               & 
                           shj, shtj, sgj, sgbj, shtxkj, shxkj,                  &
                           ilev, ntrac, il1, il2, ilg, ntile,                    &
                           cdm, cdh, zspd,ishf,z0_momentum,z0_heat,              &
                           cdmrot,z0_momentum_rot,z0_heat_rot,                   &
                           mol_inv_ntile, ustar_ntile, tstar_ntile, qstar_ntile, &
                           q_surf_ntile,qfsrot,hfsrot)

           use agcm_types_mod,  only: phys_arrays_type

           use agcm_types_mod,  only: phys_options,    &       !> derived type for physical options
                                      phys_diag                !> derived type for physical diagnostics
           use phys_functions,  only: physical_height          !> routine to calculate the physical height above the surface

           use phys_consts,     only: vkc                      !> von Karman constant
           
           implicit none
           !real,    intent(in) :: dtadv   !< Advective timestep for atmospheric model \f$[seconds]\f$
           !real,    intent(in) :: saverad !<
           !real,    intent(in) :: savebeg !<
           integer, intent(in) :: il1   !< Index of first atmospheric column for calculations \f$[unitless]\f$
           integer, intent(in) :: il2   !< Index of last atmospheric column for calculations \f$[unitless]\f$
           integer, intent(in) :: ilg   !< Total number of atmospheric columns \f$[unitless]\f$
           integer, intent(in) :: ilev  !< Total number of atmospheric levels \f$[unitless]\f$
           integer, intent(in) :: ntrac
           integer, intent(in) :: ntile
           integer, intent(in) :: ishf  !< Timestep interval to save high frequency output \f$[unitless]\f$
           !integer, intent(in) :: ipam  !<
           !integer, intent(in) :: iowat !< Open water surface tile index \f$[unitless]\f$
           !integer, intent(in) :: iosic !< Sea-ice tile index \f$[unitless]\f$
   
           class(phys_arrays_type), intent(inout) :: phys_arrays    !> derived type for physical arrays
         
           real, intent(in), dimension(ilg,ilev,ntrac) :: xrow !< Tracer mixing ratio\f$[units]\f$
           real, intent(in), dimension(ilg,ilev)   :: qrow  !< Physics internal field for specific humidity \f$[kg kg^{-1}]\f$
           real, intent(in), dimension(ilg,ilev)   :: urow !< u-wind (real).
           real, intent(in), dimension(ilg,ilev)   :: vrow !< v-wind (real).
           real, intent(in), dimension(ilg,ilev)   :: throw !< Physics internal field for temperature \f$[K]\f$
           !real, intent(inout), dimension(ilg,ilev)   :: utg !< Variable description\f$[units]\f$
           !real, intent(inout), dimension(ilg,ilev)   :: vtg !< Variable description\f$[units]\f$
           real, intent(in),    dimension(ilg,ilev+1) :: tfrow  !< Temperature at interface. \f$[K]\f$
           real, intent(in),    dimension(ilg)        :: pressg !< Surface pressure \f$[Pa]\f$
           real, intent(in),    dimension(ilg,ilev)   :: sgj   !< Eta-level for mid-point of the momentum layer \f$[unitless]\f$
           real, intent(in),    dimension(ilg,ilev)   :: sgbj   !< Eta-level for base of momentum layers \f$[unitless]\f$
           real, intent(in),    dimension(ilg,ilev+1) :: shtj   !< Eta-level for top of thermodynamic layer, plus eta-level for surface (base of lowest layer) \f$[unitless]\f$
           real, intent(in),    dimension(ilg,ilev)   :: shj    !< Eta-level for mid-point of thermodynamic layer \f$[unitless]\f$
           !real, intent(in),    dimension(ilg,ilev)   :: dshj !< Thickness of thermodynamic layers in eta  coordinates \f$[unitless]\f$
           !real, intent(in),    dimension(ilg,ilev)   :: dsgj   !< Thickness of momentum layers in eta coordinates \f$[unitless]\f$
           !real, intent(in),    dimension(ilg,ilev)   :: dzth !< Thickness of thermodynamic layers in height coordinates \f$[m]\f$
           real, intent(in),    dimension(ilg,ilev)   :: shtxkj !< sigma**(rgas/cpres) at layers tops \f$[unitless]\f$
           real, intent(in),    dimension(ilg,ilev)   :: shxkj !< sigma**(rgas/cpres) at layers centres \f$[unitless]\f$
         
           !real, intent(out),   dimension(ilg,ilev)   :: wsub !< Variable description\f$[units]\f$
           !real, intent(in),    dimension(ilg,ilev)   :: utendgw !< Variable description\f$[units]\f$
           !real, intent(in),    dimension(ilg,ilev)   :: vtendgw !< Variable description\f$[units]\f$
           !real, intent(in),    dimension(ilg,ilev)   :: utendcv !< Variable description\f$[units]\f$
           !real, intent(in),    dimension(ilg,ilev)   :: vtendcv !< Variable description\f$[units]\f$
           !real, intent(in),    dimension(ilg,ilev)   :: tsgb   !< Variable description\f$[units]\f$
           !real, intent(in),    dimension(ilg,im)        :: q_surf_ntile  !< tiled specific humidity at the surface \f$[kg kg-1]\f$
           real, intent(in),    dimension(ilg,ntile)     :: cdmrot !< Variable description\f$[units]\f$
           real, intent(in),    dimension(ilg,ntile)     :: z0_momentum_rot !< Variable description\f$[units]\f$
           real, intent(in),    dimension(ilg,ntile)     :: z0_heat_rot !< Variable description\f$[units]\f$
           real, intent(in),    dimension(ilg,ntile)     :: qfsrot !< Variable description\f$[units]\f$
           real, intent(in),    dimension(ilg,ntile)     :: hfsrot !< Variable description\f$[units]\f$
           !real, intent(in),    dimension(ilg,im)     :: zclf   !< Variable description\f$[units]\f$
           !real, intent(in),    dimension(ilg)        :: qgrow  !< Variable description\f$[units]\f$
           real, intent(in),    dimension(ilg)        :: cdm    !< Variable description\f$[units]\f$
           real, intent(in),    dimension(ilg)        :: cdh    !< Variable description\f$[units]\f$
           !real, intent(in),    dimension(ilg)        :: qfsrol !< Variable description\f$[units]\f$
           !real, intent(in),    dimension(ilg)        :: hfsrol !< Variable description\f$[units]\f$
           real, intent(in),    dimension(ilg)        :: zspd   !< Variable description\f$[units]\f$
           real, intent(in),    dimension(ilg)        :: z0_momentum
           real, intent(in),    dimension(ilg)        :: z0_heat

           real, intent(in),  dimension(ilg,ntile)       :: mol_inv_ntile !< Tiled inverse Monin-Obukhov length \f$[m-1]\f$
           real, intent(in),  dimension(ilg,ntile)       :: ustar_ntile !< Tiled turbulence scale for momentum \f$[m s-1]\f$
           real, intent(in),  dimension(ilg,ntile)       :: tstar_ntile !< Tiled turbulence scale for heat \f$[K]\f$
           real, intent(in),  dimension(ilg,ntile)       :: qstar_ntile !< Tiled turbulence scale for moisture \f$[kg kg-1]\f$

           real, intent(in),  dimension(ilg,ntile)       :: q_surf_ntile



           ! * internal arrays
           real, dimension(ilg,ilev) :: p_therm_mid            !< Pressure on thermodynamic mid-levels \f$[Pa]\f$
           real, dimension(ilg,ilev) :: z_therm_mid            !< Physical height of thermodynamic mid-levels \f$[m]\f$
           real, dimension(ilg,ilev) :: p_therm_interface      !< Pressure on thermodynamic interface-levels \f$[Pa]\f$
           real, dimension(ilg,ilev) :: z_therm_interface      !< Physical height of thermodynamic interface-levels \f$[m]\f$


           real, dimension(ilg,ilev) :: temp_therm_mid
           real, dimension(ilg,ilev) :: temp_therm_interface
           real, dimension(ilg)      :: p_surf

           real, dimension(ilg,phys_diag%iz_pbl_state) :: pbl_trow
           real, dimension(ilg,phys_diag%iz_pbl_state) :: pbl_qrow
           real, dimension(ilg,phys_diag%iz_pbl_state) :: pbl_urow
           real, dimension(ilg,phys_diag%iz_pbl_state) :: pbl_vrow
           real, dimension(ilg,phys_diag%iz_pbl_state,ntrac) :: pbl_xrow
  
  
           real :: savehf
           integer :: il, l


           p_surf = pressg


           temp_therm_mid = throw
           temp_therm_interface = tfrow

           call physical_height( z_therm_mid, p_therm_mid , z_therm_interface, p_therm_interface,  &  
                                 temp_therm_mid, temp_therm_interface, p_surf, phys_arrays%gtrow,  &
                                 shj, shtj,                                                        &
                                 ilg, il1, il2, ilev)
        
!           print*, "---------- PBL DIAG ----------"
!           print*, z_therm_mid(1,:)
!           print*, "->"
!           print*, z_therm_interface(1,:)
!           print*, "->"
!           print*, sgj(1,:)
!           print*, "->"
!           print*, shj(1,:)         
!           print*, "----------- END PBL DIAG ------------"

           ! Estimate the boundary layer state variables at predefined heights above the surface
           ! The heights can be specified in canam_settings namelist
           if (phys_diag%switch_pbl_state_heights) then 
               
               call pbl_state_heights( pbl_trow, pbl_qrow, pbl_urow, pbl_vrow, pbl_xrow,       & 
                                       throw, qrow, urow, vrow, xrow,                          &
                                       z_therm_mid, shtxkj, shxkj, p_therm_mid,                & 
                                       ilg, il1, il2, ilev, ntrac, ntile,                      & 
                                       cdm, cdh, zspd, phys_arrays%ilmorol, phys_arrays%uerol, &
                                       z0_momentum, z0_heat, cdmrot,phys_arrays%farerot,       &
                                       z0_momentum_rot,z0_heat_rot,                            &
                                       mol_inv_ntile, ustar_ntile, tstar_ntile, qstar_ntile,   &
                                       q_surf_ntile,phys_arrays%gtrot, hfsrot, qfsrot)

               if (ishf/=0) then
                  savehf         = 1./real(ishf)
                  do il=il1,il2
                    do l=1,phys_diag%iz_pbl_state
                        phys_arrays%upblrol(il,l) = pbl_urow(il,l)
                        phys_arrays%vpblrol(il,l) = pbl_vrow(il,l)
                        phys_arrays%tpblrol(il,l) = pbl_trow(il,l)
                        phys_arrays%qpblrol(il,l) = pbl_qrow(il,l)
                        phys_arrays%upblrow(il,l) = phys_arrays%upblrow(il,l) + pbl_urow(il,l) * savehf          
                        phys_arrays%vpblrow(il,l) = phys_arrays%vpblrow(il,l) + pbl_vrow(il,l) * savehf          
                        phys_arrays%tpblrow(il,l) = phys_arrays%tpblrow(il,l) + pbl_trow(il,l) * savehf          
                        phys_arrays%qpblrow(il,l) = phys_arrays%qpblrow(il,l) + pbl_qrow(il,l) * savehf          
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



       subroutine pbl_state_heights( pbl_trow, pbl_qrow, pbl_urow, pbl_vrow, pbl_xrow,     & 
                                     throw, qrow, urow, vrow, xrow,                        &
                                     z_therm_mid,  shtxkj, shxkj, p_therm_mid,             &  
                                     ilg, il1, il2, ilev, ntrac, ntile,                    &
                                     cdm, cdh, zspd, inv_monin_obukhov_length, ustar,      &
                                     z0_momentum, z0_heat,cdmrot,f_area_ntile,             &
                                     z0_momentum_rot,z0_heat_rot,                          &
                                     mol_inv_ntile, ustar_ntile, tstar_ntile, qstar_ntile, &
                                     q_surf_ntile,t_surf_ntile, qfsrot, hfsrot)
          
           use interpolation,   only: pw_linear_inter_1d    
           use agcm_types_mod,  only: phys_options,    &       !> derived type for physical options
                                      phys_diag                !> derived type for physical diagnostics
           use phys_consts,     only: vkc, grav, rgas, tvfa, cpres, vmin

           use surface_layer,   only: stability_function_momentum,   &  !> Stability functions for momentum
                                      stability_function_heat           !> Stability functions for heat

           implicit none 

           real, dimension(ilg,phys_diag%iz_pbl_state),       intent(inout) :: pbl_trow
           real, dimension(ilg,phys_diag%iz_pbl_state),       intent(inout) :: pbl_qrow
           real, dimension(ilg,phys_diag%iz_pbl_state),       intent(inout) :: pbl_urow
           real, dimension(ilg,phys_diag%iz_pbl_state),       intent(inout) :: pbl_vrow
           real, dimension(ilg,phys_diag%iz_pbl_state,ntrac), intent(inout) :: pbl_xrow
          
           real, dimension(ilg,ilev), intent(in) :: z_therm_mid    !< Physical height of thermodynamic mid-levels \f$[m]\f$
           real, dimension(ilg,ilev), intent(in) :: shtxkj          !< sigma**(rgas/cpres) at layers tops \f$[unitless]\f$
           real, dimension(ilg,ilev), intent(in) :: shxkj          !< sigma**(rgas/cpres) at layers tops \f$[unitless]\f$
           real, dimension(ilg,ilev), intent(in) :: p_therm_mid    !< Pressure on thermodynamic mid-levels \f$[Pa]\f$

           real, intent(in), dimension(ilg,ilev,ntrac) :: xrow !< Tracer mixing ratio\f$[units]\f$
           real, intent(in), dimension(ilg,ilev)       :: qrow  !< Physics internal field for specific humidity \f$[kg kg^{-1}]\f$
           real, intent(in), dimension(ilg,ilev)       :: urow !< u-wind (real).
           real, intent(in), dimension(ilg,ilev)       :: vrow !< v-wind (real).
           real, intent(in), dimension(ilg,ilev)       :: throw !< Physics internal field for temperature \f$[K]\f$

           real, intent(in), dimension(ilg)            :: cdm                       !< Drag coefficient
           real, intent(in), dimension(ilg)            :: cdh                       !< Drag coefficient
           real, intent(in), dimension(ilg)            :: zspd                      !< wind speed at lower model level sqrt(u**2+v**2)
           real, intent(in), dimension(ilg)            :: inv_monin_obukhov_length  !< Inverse Monin-Obukhov length \f$[m^{-1}]\f$
           real, intent(in), dimension(ilg)            :: ustar                     !< Friction velocity \f$[m s$^{-1}]\f$
           
           real, intent(in), dimension(ilg,ntile)      :: qfsrot !< Variable description\f$[units]\f$
           real, intent(in), dimension(ilg,ntile)      :: hfsrot !< Variable description\f$[units]\f$

           integer, intent(in) :: il1   !< Index of first atmospheric column for calculations \f$[unitless]\f$
           integer, intent(in) :: il2   !< Index of last atmospheric column for calculations \f$[unitless]\f$
           integer, intent(in) :: ilg   !< Total number of atmospheric columns \f$[unitless]\f$
           integer, intent(in) :: ilev  !< Total number of atmospheric levels \f$[unitless]\f$
           integer, intent(in) :: ntrac
           integer, intent(in) :: ntile

           real, intent(in),    dimension(ilg)        :: z0_momentum
           real, intent(in),    dimension(ilg)        :: z0_heat
           real, intent(in),    dimension(ilg,ntile)     :: cdmrot !< Variable description\f$[units]\f$
           real, intent(in),    dimension(ilg,ntile)     :: z0_momentum_rot !< Variable description\f$[units]\f$
           real, intent(in),    dimension(ilg,ntile)     :: z0_heat_rot !< Variable description\f$[units]\f$
           real, intent(in), dimension(ilg,ntile) :: f_area_ntile !< Variable description\f$[units]\f$

           real, intent(in),  dimension(ilg,ntile)       :: mol_inv_ntile !< Tiled inverse Monin-Obukhov length \f$[m-1]\f$
           real, intent(in),  dimension(ilg,ntile)       :: ustar_ntile !< Tiled turbulence scale for momentum \f$[m s-1]\f$
           real, intent(in),  dimension(ilg,ntile)       :: tstar_ntile !< Tiled turbulence scale for heat \f$[K]\f$
           real, intent(in),  dimension(ilg,ntile)       :: qstar_ntile !< Tiled turbulence scale for moisture \f$[kg kg-1]\f$

           real, intent(in),  dimension(ilg,ntile)       :: q_surf_ntile
           real, intent(in),  dimension(ilg,ntile)       :: t_surf_ntile
             
           real :: ustar1   !< friction velocity (\f$m s^{-1}\f$) 
           real :: rho     !< density (\f$ kg m^{-3}\f$)
           real :: rfx     !<  
           real :: tpot    !< 
           real :: testing

           real, dimension(3) :: surf_wind
           integer            :: surf_wind_min_ind
           real, dimension(2) :: surf_wind_diff
           real, dimension(2) :: surf_temp_diff
           real, dimension(2) :: surf_q_diff

           real, parameter :: roughness_min = 1E-6
           real, parameter :: Prandtl_turb = 1.
           
           !real :: 

           ! Intger variables for loops
           integer :: i       ! index of the atmospheric column
           integer :: l       ! index of the atmospheric level
           integer :: l_surf  ! number of diagnostic levels within the surface layer
           integer :: trac    ! index of the tracer
           integer :: i_tile
           integer :: ind_min_diff


           real :: z_ref
           real :: z_ref_new
           real :: tstar_new
           real :: qstar_new
           real :: ustar_new
           real :: ustar_recal
           real :: mol_new
           real :: z0_h_new
           real :: z0_m_new
           real :: z0_q_new
           real :: mol_inv_new
           real :: u_surf
           real :: v_surf
           real :: wind_surf
           real :: wind_ilev
           real :: ratio_u_to_v
           real :: ratio_v_to_u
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
           real :: wind_test
           real :: wind_test_2
           real :: wind_test_3

           real :: ustar_2
           real :: rho_2
           real :: rfx_2
           real :: tpot_2 
           real :: tvpot_2
           real :: virt_tpot_flx_2
           real :: vptflx_2
           real :: mol_inv_2
           real :: qstar_2 
           real :: tstar_2

           real :: tvirta
           real :: tvirtg
           real :: Ri_b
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
           real :: corr_fac_intercept_temp
           real :: corr_fac_intercept_q
           real :: corr_fac_intercept_wind
           real :: corr_fac_slope_wind
           real :: corr_fac_slope_temp
           real :: corr_fac_slope_q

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

           
           real, dimension(6)  ::  corr_fac_slope_wind_array 
           real, dimension(6)  ::  corr_fac_slope_temp_array 
           real, dimension(6)  ::  corr_fac_slope_q_array 
           real, dimension(6)  ::  corr_fac_intercept_wind_array 
           real, dimension(6)  ::  corr_fac_intercept_temp_array 
           real, dimension(6)  ::  corr_fac_intercept_q_array 
           real, dimension(6)  ::  approx_wind
           real, dimension(6)  ::  approx_temp
           real, dimension(6)  ::  approx_q

           real :: q_at_z0
           real :: z0_q
           real :: z0_m

           real :: z_eval 
           real :: z_eval_final
           real :: t_surface

           real, dimension(2) :: wind_low_wind
           real, dimension(2) :: z_low_wind
           real, dimension(1) :: wind_low_out
           !character(*) :: stability_approximation 

           ! Initialize the 
           pbl_trow = 0
           do i = il1,il2
              l = 1
              if (phys_diag%z_pbl_state(1) < z_therm_mid(i,ilev)) then
                 ! Determine the number of leves within the surface levels 
                 do while (phys_diag%z_pbl_state(l) < z_therm_mid(i,ilev))
                    l = l + 1
                 end do
                 l = l -1    
                 ! Determine surfaec fluxes and stability relationships for Monin-Obukhov similarity theory 
                 ! This will be revised in the future. The surface fluxes for all sub-categories of the land
                 ! tiles should be passed through from CLASSIC. Due to adjusting vertical diffusion 
                 ! surface fluxes need to be recalculated, hwoever, detailed land surface information are not 
                 ! provided. Carsten will revise the whole surfaec layer in the future. There are inconsistencies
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
                 ! by Carsten

                 ! Calculate variables that are required for the surface flux and lowest model level stabilities 
                 ! to correct logarithmic wind profiles 

                 wind_ilev = sqrt(urow(i,ilev)**2 + vrow(i,ilev)**2 )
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
                    if ( f_area_ntile(i,i_tile) > 0 ) then 
                       z0_m_new    = z0_momentum_rot(i,i_tile)
                       z0_m_new    = max(z0_m_new,roughness_min)
                       z0_h_new    = z0_heat_rot(i,i_tile)
                       z0_h_new    = max(z0_h_new,roughness_min)
                       
                       ! Variables needed for Monin-Obukhov based on suface fluxes alone
                       ustar_2=wind_ilev*sqrt(cdmrot(i,i_tile))
                       rho_2 = p_therm_mid(i,ilev) / (rgas*throw(i,ilev))
                       rfx_2 = qfsrot(i,i_tile)/rho_2
                       tpot_2 = throw(i,ilev)/shxkj(i,ilev)
                       tvpot_2=tpot_2*(1.+tvfa*qrow(i,ilev))/(1.-qrow(i,ilev))
                       virt_tpot_flx_2=(hfsrot(i,i_tile)/(rho_2*cpres))*(1.+tvfa*qrow(i,ilev))+tvfa*rfx_2*tpot_2
                       mol_inv_2= -vkc*grav*virt_tpot_flx_2/(tvpot_2*(ustar_2**3))
                       qstar_2 = -rfx_2/ustar_2
                       tstar_2=-virt_tpot_flx_2/ustar_2

                       ! Varibales needed for Monin-Obukhoc based on stability of lowest model level
                       crib=-grav*z_therm_mid(i,ilev)/(tvpot_2* wind_ilev**2)
                       tvirtg=t_surf_ntile(i,i_tile)* (1+tvfa * q_surf_ntile(i,i_tile))
                       ri_b = crib*(tvirtg-tvpot_2)

                       if (i_tile < 2 .or. i_tile > 4 ) then 
                           psi_m_zref_2  = stability_function_momentum("abdella1996",zeta=z_ref*mol_inv_2)
                           psi_m_z0_2    = stability_function_momentum("abdella1996",zeta=z0_m_new*mol_inv_2)
                           psi_h_zref_2  = stability_function_heat("abdella1996",zeta=z_ref*mol_inv_2)
                           psi_h_z0_2    = stability_function_heat("abdella1996",zeta=z0_h_new*mol_inv_2)
                       else
                           psi_m_zref_2  = stability_function_momentum("canesm51_lakes",zeta=z_ref*mol_inv_2)
                           psi_m_z0_2    = stability_function_momentum("canesm51_lakes",zeta=z0_m_new*mol_inv_2)
                           psi_h_zref_2  = stability_function_heat("canesm51_lakes",zeta=z_ref*mol_inv_2)
                           psi_h_z0_2    = stability_function_heat("canesm51_lakes",zeta=z0_h_new*mol_inv_2)
                       end if 
                          
                       if (i_tile < 2 .or. i_tile > 4 ) then 
                           psi_m_zref_3  = stability_function_momentum("canesm51",Ri_b=ri_b,z0_momentum=z0_m_new, & 
                                                                     z0_heat=z0_h_new,z_ref=z_ref,z_eval=z_ref, & 
                                                                     tvirta=tvpot_2, tvirtg=tvirtg, mag_wind=wind_ilev, &
                                                                     crib=crib)
                           psi_m_z0_3    = stability_function_momentum("canesm51",Ri_b=ri_b,z0_momentum=z0_m_new, & 
                                                                     z0_heat=z0_h_new,z_ref=z_ref,z_eval=z0_m_new, & 
                                                                     tvirta=tvpot_2, tvirtg=tvirtg, mag_wind=wind_ilev, & 
                                                                     crib=crib)
                           psi_h_zref_3  = stability_function_heat("canesm51",Ri_b=ri_b,z0_momentum=z0_m_new, & 
                                                                   z0_heat=z0_h_new,z_ref=z_ref,z_eval=z_ref, & 
                                                                   tvirta=tvpot_2, tvirtg=tvirtg, mag_wind=wind_ilev, &
                                                                   crib=crib)
                           psi_h_z0_3    = stability_function_heat("canesm51",Ri_b=ri_b,z0_momentum=z0_m_new, & 
                                                                   z0_heat=z0_h_new,z_ref=z_ref,z_eval=z0_h_new, & 
                                                                   tvirta=tvpot_2, tvirtg=tvirtg, mag_wind=wind_ilev, & 
                                                                   crib=crib)
                        else
                           ! There is no approximation for lakes using the stability of the lowest model level 
                           psi_m_zref_3  = stability_function_momentum("canesm51_lakes",zeta=z_ref*mol_inv_2)
                           psi_m_z0_3    = stability_function_momentum("canesm51_lakes",zeta=z0_m_new*mol_inv_2)
                           psi_h_zref_3  = stability_function_heat("canesm51_lakes",zeta=z_ref*mol_inv_2)
                           psi_h_z0_3    = stability_function_heat("canesm51_lakes",zeta=z0_h_new*mol_inv_2)
                        end if 

                        ! Calculation of wind 
                        calc_wind_zeta = ustar_2/vkc * (log (z_ref/z0_m_new) + psi_m_z0_2 - psi_m_zref_2 )
                        calc_wind_rb   = ustar_2/vkc * (log (z_ref/z0_m_new) + psi_m_z0_3 - psi_m_zref_3 )
                  
                        if (abs(wind_ilev - calc_wind_zeta) <= abs(wind_ilev - calc_wind_rb) ) then
                           approx_wind(i_tile) = 1
                           fact_m = 1 + (wind_ilev - calc_wind_zeta) / calc_wind_zeta
                           if (mol_inv_2 < 0) then 
                              corr_fac_slope_wind_array(i_tile) = (fact_m -1) / (log(z_ref)-log(max(z0_momentum(i),roughness_min)))
                              corr_fac_intercept_wind_array(i_tile) = fact_m - corr_fac_slope_wind_array(i_tile) * log(z_ref)
                           else if (mol_inv_2 > 0) then
                              corr_fac_slope_wind_array(i_tile) = (fact_m -1) / (z_ref-max(z0_momentum(i),roughness_min))
                              corr_fac_intercept_wind_array(i_tile) = fact_m - corr_fac_slope_wind_array(i_tile) * z_ref
                           end if 
                        else if (abs(wind_ilev - calc_wind_zeta) > abs(wind_ilev - calc_wind_rb) ) then
                           approx_wind(i_tile) = 2
                           fact_m = 1 + (wind_ilev - calc_wind_rb) / calc_wind_rb
                           if (ri_b < 0) then 
                              corr_fac_slope_wind_array(i_tile) = (fact_m -1) / (log(z_ref)-log(max(z0_momentum(i),roughness_min)))
                              corr_fac_intercept_wind_array(i_tile) = fact_m - corr_fac_slope_wind_array(i_tile) * log(z_ref)
                           else if (ri_b > 0) then
                              corr_fac_slope_wind_array(i_tile) = (fact_m -1) / (z_ref-max(z0_momentum(i),roughness_min))
                              corr_fac_intercept_wind_array(i_tile) = fact_m - corr_fac_slope_wind_array(i_tile) * z_ref
                           end if 
                        end if 
                        !corr_fac_slope_wind_array(i_tile) = (fact_m -1) / (z_ref-max(z0_momentum(i),roughness_min))
                        !corr_fac_intercept_wind_array(i_tile) = fact_m - corr_fac_slope_wind_array(i_tile) * z_ref   

                        ! Calculation of temperature 
                        calc_temp_zeta = shxkj(i,ilev) * tstar_2/vkc * Prandtl_turb * &
                                (log (z_ref/z0_h_new) + psi_h_z0_2 -psi_h_zref_2 ) + t_surf_ntile(i,i_tile)
                        calc_temp_rb   = shxkj(i,ilev) * tstar_2/vkc * Prandtl_turb * &
                                (log (z_ref/z0_h_new) + psi_h_z0_3 -psi_h_zref_3 ) + t_surf_ntile(i,i_tile)

                        if (abs(throw(i,ilev)-calc_temp_zeta) <= abs(throw(i,ilev)-calc_temp_rb)) then  
                             approx_temp(i_tile) = 1 
                             fact_h =  1 + (throw(i,ilev)-calc_temp_zeta)/calc_temp_zeta
                             if (mol_inv_2 < 0) then 
                                corr_fac_slope_temp_array(i_tile) = (fact_h -1.-(t_surf_ntile(i,i_tile)-tpot_2)/10./t_surf_ntile(i,i_tile)) / (log(z_ref)-log(max(z0_h_new,roughness_min)))
                                corr_fac_intercept_temp_array(i_tile) = fact_h - corr_fac_slope_temp_array(i_tile) * log(z_ref)       
                             else if (mol_inv_2 > 0) then
                                corr_fac_slope_temp_array(i_tile) = (fact_h -1 - max(z0_h_new,roughness_min)/z_ref) / (z_ref-max(z0_h_new,roughness_min))
                                corr_fac_intercept_temp_array(i_tile) = fact_h - corr_fac_slope_temp_array(i_tile) * z_ref       
                             end if 
                        else if (abs(throw(i,ilev)-calc_temp_zeta) > abs(throw(i,ilev)-calc_temp_rb)) then 
                             approx_temp(i_tile) = 2
                             fact_h =  1 + (throw(i,ilev)-calc_temp_rb)/calc_temp_rb
                             if (ri_b < 0) then 
                                corr_fac_slope_temp_array(i_tile) = (fact_h -1.-(t_surf_ntile(i,i_tile)-tpot_2)/10./t_surf_ntile(i,i_tile)) / (log(z_ref)-log(max(z0_h_new,roughness_min)))
                                corr_fac_intercept_temp_array(i_tile) = fact_h - corr_fac_slope_temp_array(i_tile) * log(z_ref)       
                             else if (ri_b > 0) then
                                corr_fac_slope_temp_array(i_tile) = (fact_h -1 - max(z0_h_new,roughness_min)/z_ref) / (z_ref-max(z0_h_new,roughness_min))
                                corr_fac_intercept_temp_array(i_tile) = fact_h - corr_fac_slope_temp_array(i_tile) * z_ref       
                             end if 
                        end if 

                      
                        ! Calculation of q and its correction in order to be consistent with the profiles of the prognostic levels                       
                        calc_q_zeta = qstar_2/vkc * Prandtl_turb * &
                                (log (z_ref/z0_h_new) + psi_h_z0_2 -psi_h_zref_2 ) + q_surf_ntile(i,i_tile)
                        calc_q_rb   = qstar_2/vkc * Prandtl_turb * &
                                (log (z_ref/z0_h_new) + psi_h_z0_3 -psi_h_zref_3 ) + q_surf_ntile(i,i_tile)

                        if (abs(qrow(i,ilev)-calc_q_zeta) <= abs(qrow(i,ilev)-calc_q_rb)) then  
                             approx_q(i_tile) = 1 
                             fact_q =  1 + (qrow(i,ilev)-calc_q_zeta)/calc_q_zeta
                             if (mol_inv_2 < 0) then 
                                corr_fac_slope_q_array(i_tile) = (fact_q -1 - (q_surf_ntile(i,i_tile)-qrow(i,ilev))/q_surf_ntile(i,i_tile))/ (log(z_ref)-log(max(z0_h_new,roughness_min)))
                                corr_fac_intercept_q_array(i_tile) = fact_q - corr_fac_slope_q_array(i_tile) * log(z_ref)       
                             else if (mol_inv_2 > 0) then
                                corr_fac_slope_q_array(i_tile) = (fact_q -1 - max(z0_h_new,roughness_min)/z_ref) / (z_ref-max(z0_h_new,roughness_min))
                                corr_fac_intercept_q_array(i_tile) = fact_q - corr_fac_slope_q_array(i_tile) * z_ref       
                             end if 
                        else if (abs(qrow(i,ilev)-calc_q_zeta) > abs(qrow(i,ilev)-calc_q_rb)) then 
                             approx_q(i_tile) = 2
                             fact_q =  1 + (qrow(i,ilev)-calc_q_rb)/calc_q_rb
                             if (ri_b < 0) then 
                                corr_fac_slope_q_array(i_tile) = (fact_q -1 - (q_surf_ntile(i,i_tile)-qrow(i,ilev))/q_surf_ntile(i,i_tile)) / (log(z_ref)-log(max(z0_h_new,roughness_min)))
                                corr_fac_intercept_q_array(i_tile) = fact_q - corr_fac_slope_q_array(i_tile) * log(z_ref)       
                             else if (ri_b > 0) then
                                corr_fac_slope_q_array(i_tile) = (fact_q -1 -max(z0_h_new,roughness_min)/z_ref) / (z_ref-max(z0_h_new,roughness_min))
                                corr_fac_intercept_q_array(i_tile) = fact_q - corr_fac_slope_q_array(i_tile) * z_ref       
                             end if 
                             
                        end if 
                        




                        !print*, '>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>'
                        !print*, calc_wind_zeta, wind_ilev,  calc_wind_zeta * (z_ref * corr_fac_slope_wind_array(i_tile) + corr_fac_intercept_wind_array(i_tile)), approx_wind(i_tile)                           
                        !print*, calc_wind_rb , wind_ilev,  calc_wind_rb * (z_ref * corr_fac_slope_wind_array(i_tile) + corr_fac_intercept_wind_array(i_tile)), approx_wind(i_tile)
                        !print*, calc_temp_zeta, throw(i,ilev), t_surf_ntile(i,i_tile), calc_temp_zeta * (z_ref * corr_fac_slope_temp_array(i_tile) + corr_fac_intercept_temp_array(i_tile)), approx_temp(i_tile)                           
                        !print*, calc_temp_rb , throw(i,ilev), t_surf_ntile(i,i_tile), calc_temp_rb * (z_ref * corr_fac_slope_temp_array(i_tile) + corr_fac_intercept_temp_array(i_tile)), approx_temp(i_tile)
                        !print*, calc_q_zeta, qrow(i,ilev), q_surf_ntile(i,i_tile), calc_q_zeta * (z_ref * corr_fac_slope_q_array(i_tile) + corr_fac_intercept_q_array(i_tile)), approx_q(i_tile)                           
                        !print*, calc_q_rb , qrow(i,ilev), q_surf_ntile(i,i_tile), calc_q_rb * (z_ref * corr_fac_slope_q_array(i_tile) + corr_fac_intercept_q_array(i_tile)), approx_q(i_tile)
            !    ( z_eval_final * corr_fac_slope_wind + corr_fac_intercept_wind) 
                        !print*, '<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<'
                        wind_surf_zeta = wind_surf_zeta + f_area_ntile(i,i_tile)*ustar_2/vkc * ( & 
                                   log (z_ref/z0_m_new) + psi_m_z0_2 - psi_m_zref_2 )
                        wind_surf_rb = wind_surf_rb + f_area_ntile(i,i_tile)*ustar_2/vkc * ( & 
                                   log (z_ref/z0_m_new) + psi_m_z0_3 - psi_m_zref_3 )
                        t_surf_zeta = t_surf_zeta + f_area_ntile(i,i_tile)* (tstar_2/vkc*Prandtl_turb * ( &
                                   log (z_ref/z0_h_new) + psi_h_z0_2 -psi_h_zref_2 ) + t_surf_ntile(i,i_tile))
                        t_surf_rb = t_surf_rb + f_area_ntile(i,i_tile)*(tstar_2/vkc * Prandtl_turb * ( &
                                   log (z_ref/z0_h_new) + psi_h_z0_3 -psi_h_zref_3 ) + t_surf_ntile(i,i_tile))
                        q_surf_zeta = q_surf_zeta + f_area_ntile(i,i_tile)* (qstar_2/vkc*Prandtl_turb * ( &
                                     log (z_ref/z0_h_new) + psi_h_z0_2 -psi_h_zref_2 ) + q_surf_ntile(i,i_tile))
                        q_surf_rb = q_surf_rb + f_area_ntile(i,i_tile)*(qstar_2/vkc * Prandtl_turb * ( &
                                     log (z_ref/z0_h_new) + psi_h_z0_3 -psi_h_zref_3 ) + q_surf_ntile(i,i_tile))
                    end if 
                  end do 

                  surf_wind_diff(1)=wind_ilev-wind_surf_zeta
                  surf_wind_diff(2)=wind_ilev-wind_surf_rb

                  surf_temp_diff(1)=throw(i,ilev)-t_surf_zeta*shxkj(i,ilev)
                  surf_temp_diff(2)=throw(i,ilev)-t_surf_rb*shxkj(i,ilev)

                  surf_q_diff(1)=qrow(i,ilev)-q_surf_zeta
                  surf_q_diff(2)=qrow(i,ilev)-q_surf_rb

                  !corr_fac_slope_wind_zeta=
                  !corr_fac_intercept_wind_zeta=
                  !correction_factor_slope_temp=
                  !correction_factor_intercept_temp=

                  
                  !print*, q_surf_zeta,q_surf_rb,surf_q_diff,qrow(i,ilev)
                 
                  corr_fac_intercept_wind=0
                  corr_fac_slope_wind=0
                  corr_fac_intercept_temp=0
                  corr_fac_slope_temp=0
                  corr_fac_intercept_q=0
                  corr_fac_slope_q=0

                  if ( abs(surf_wind_diff(1)) <= abs(surf_wind_diff(2)) ) then
                     fact_m = 1 + surf_wind_diff(1)/wind_surf_zeta
                     corr_fac_slope_wind = (fact_m -1) / (z_ref-max(z0_momentum(i),roughness_min))
                     corr_fac_intercept_wind = fact_m - corr_fac_slope_wind * z_ref
                  else if ( abs(surf_wind_diff(2)) <= abs(surf_wind_diff(1)) ) then
                     fact_m = 1 + surf_wind_diff(2)/wind_surf_rb
                     corr_fac_slope_wind = (fact_m -1) / (z_ref-max(z0_momentum(i),roughness_min))
                     corr_fac_intercept_wind = fact_m - corr_fac_slope_wind * z_ref
                  end if 
                  
                  if ( abs(surf_temp_diff(1)) <= abs(surf_temp_diff(2)) ) then
                     fact_h = 1 + surf_temp_diff(1)/t_surf_zeta/shxkj(i,ilev)
                     corr_fac_slope_temp = (fact_h -1) / (z_ref-max(z0_heat(i),roughness_min))
                     corr_fac_intercept_temp = fact_h - corr_fac_slope_temp * z_ref
                  else if ( abs(surf_temp_diff(2)) <= abs(surf_temp_diff(1)) ) then
                     fact_h = 1+ surf_temp_diff(2)/t_surf_rb/shxkj(i,ilev)
                     corr_fac_slope_temp = (fact_h -1) /(z_ref-max(z0_heat(i),roughness_min))
                     corr_fac_intercept_temp = fact_h - corr_fac_slope_temp * z_ref
                  end if 

                  if ( abs(surf_q_diff(1)) <= abs(surf_q_diff(2)) ) then
                     fact_q = 1 + surf_q_diff(1)/q_surf_zeta
                     corr_fac_slope_q = (fact_q -1) / (z_ref-max(z0_heat(i),roughness_min))
                     corr_fac_intercept_q = fact_q - corr_fac_slope_q * z_ref
                  else if ( abs(surf_q_diff(2)) <= abs(surf_q_diff(1)) ) then
                     fact_q = 1+ surf_q_diff(2)/q_surf_rb
                     corr_fac_slope_q = (fact_q -1) / (z_ref -max(z0_heat(i),roughness_min))
                     corr_fac_intercept_q = fact_q - corr_fac_slope_q * z_ref
                  end if 

 
                  ! Best approximation is found. Loop over all surface layer levels 
                  do l_surf = 1,l              
                     wind_surf = 0 
                     t_surf = 0
                     q_surf = 0 
                     t_surface = 0

                     q_at_z0 = 0 
                     z0_q    = 0 
                     z0_m    = 0 
                     z_eval_final = 0
                     
                     do i_tile=1,ntile
                        if ( f_area_ntile(i,i_tile) > 0 ) then 
                            z0_m_new    = z0_momentum_rot(i,i_tile)
                            z0_m_new    = max(z0_m_new,roughness_min)
                            !z0_m_new    = max(z0_m_new,1E-4)
                            z0_h_new    = z0_heat_rot(i,i_tile)
                            z0_h_new    = max(z0_h_new,roughness_min)

                            if (phys_diag%z_pbl_state(l_surf) > z0_m_new ) then 
                               z_eval = phys_diag%z_pbl_state(l_surf)
                            else
                               z_eval = phys_diag%z_pbl_state(l_surf) + z0_m_new
                            end if 
                            !z_eval = z0_h_new
                            !z0_q_new    = z0_heat_rot(i,i_tile)
                  
                            ! Variables needed for Monin-Obukhov based on suface fluxes alone
                            ustar_2=wind_ilev*sqrt(cdmrot(i,i_tile))
                            rho_2 = p_therm_mid(i,ilev) / (rgas*throw(i,ilev))
                            rfx_2 = qfsrot(i,i_tile)/rho_2
                            tpot_2 = throw(i,ilev)/shxkj(i,ilev)
                            tvpot_2=tpot_2*(1.+tvfa*qrow(i,ilev))/(1.-qrow(i,ilev))
                            virt_tpot_flx_2=(hfsrot(i,i_tile)/(rho_2*cpres))*(1.+tvfa*qrow(i,ilev))+tvfa*rfx_2*tpot_2
                            mol_inv_2 = -vkc*grav*virt_tpot_flx_2/(tvpot_2*(ustar_2**3))
                            qstar_2 = -rfx_2/ustar_2
                            tstar_2 = -virt_tpot_flx_2/ustar_2
                               
                            ! Varibales needed for bulk Richardson number approximations to lowest model level
                            crib=-grav*z_therm_mid(i,ilev)/(tvpot_2* wind_ilev**2)
                            tvirtg=t_surf_ntile(i,i_tile)* (1+tvfa * q_surf_ntile(i,i_tile))
                            ri_b = crib*(tvirtg-tvpot_2)
                            
                            if ( i_tile < 2 .or. i_tile > 4 ) then 
                               psi_m_zref_1 = stability_function_momentum("abdella1996",zeta=z_eval*mol_inv_2)
                               psi_m_z0_1   = stability_function_momentum("abdella1996",zeta=z0_m_new*mol_inv_2)
                               psi_h_zref_1 = stability_function_heat("abdella1996",zeta=z_eval*mol_inv_2)
                               psi_h_z0_1   = stability_function_heat("abdella1996",zeta=z0_h_new*mol_inv_2)
                            else
                               psi_m_zref_1 = stability_function_momentum("canesm51_lakes",zeta=z_eval*mol_inv_2)
                               psi_m_z0_1   = stability_function_momentum("canesm51_lakes",zeta=z0_m_new*mol_inv_2)
                               psi_h_zref_1 = stability_function_heat("canesm51_lakes",zeta=z_eval*mol_inv_2)
                               psi_h_z0_1   = stability_function_heat("canesm51_lakes",zeta=z0_h_new*mol_inv_2)
                            end if 

                                
                           if (i_tile < 2 .or. i_tile > 4 ) then 
                               psi_m_zref_2 = stability_function_momentum("canesm51",Ri_b=ri_b,z0_momentum=z0_m_new, & 
                                                                        z0_heat=z0_h_new,z_ref=z_ref,z_eval=z_eval, & 
                                                                        tvirta=tvpot_2, tvirtg=tvirtg, mag_wind=wind_ilev, &
                                                                        crib=crib)
                               psi_m_z0_2   = stability_function_momentum("canesm51",Ri_b=ri_b,z0_momentum=z0_m_new, & 
                                                                        z0_heat=z0_h_new,z_ref=z_ref,z_eval=z0_m_new, & 
                                                                        tvirta=tvpot_2, tvirtg=tvirtg, mag_wind=wind_ilev, & 
                                                                        crib=crib)
                               psi_h_zref_2  = stability_function_heat("canesm51",Ri_b=ri_b,z0_momentum=z0_m_new, & 
                                                                     z0_heat=z0_h_new,z_ref=z_ref,z_eval=z_eval, & 
                                                                     tvirta=tvpot_2, tvirtg=tvirtg, mag_wind=wind_ilev, &
                                                                     crib=crib)
                               psi_h_z0_2    = stability_function_heat("canesm51",Ri_b=ri_b,z0_momentum=z0_m_new, & 
                                                                     z0_heat=z0_h_new,z_ref=z_ref,z_eval=z0_h_new, & 
                                                                     tvirta=tvpot_2, tvirtg=tvirtg, mag_wind=wind_ilev, & 
                                                                     crib=crib)
                            else
                               ! There is no approximation for lakes using the stability of the lowest model level 
                               psi_m_zref_2 = stability_function_momentum("canesm51_lakes",zeta=z_eval*mol_inv_2)
                               psi_m_z0_2   = stability_function_momentum("canesm51_lakes",zeta=z0_m_new*mol_inv_2)
                               psi_h_zref_2 = stability_function_heat("canesm51_lakes",zeta=z_eval *mol_inv_2)
                               psi_h_z0_2   = stability_function_heat("canesm51_lakes",zeta=z0_h_new*mol_inv_2)
                            end if  
                    
                            
                            ! Wind speeds are corrected for the 
                            if (approx_wind(i_tile) == 1) then 
                                calc_wind = ustar_2/vkc * (log (z_eval/z0_m_new) + psi_m_z0_1 - psi_m_zref_1 )
                                if (mol_inv_2< 0 ) then 
                                     wind_surf = wind_surf + f_area_ntile(i,i_tile)* calc_wind * &  
                                                 (log(z_eval) * corr_fac_slope_wind_array(i_tile) + & 
                                                  corr_fac_intercept_wind_array(i_tile))
                                     wind_surf_print = calc_wind * &  
                                                 (log(z_eval) * corr_fac_slope_wind_array(i_tile) + & 
                                                  corr_fac_intercept_wind_array(i_tile))
                                             
                                else if (mol_inv_2 >= 0) then 
                                     wind_surf = wind_surf + f_area_ntile(i,i_tile)* calc_wind * &  
                                                 (z_eval * corr_fac_slope_wind_array(i_tile) + & 
                                                  corr_fac_intercept_wind_array(i_tile))
                                     wind_surf_print = calc_wind * &  
                                                 (z_eval * corr_fac_slope_wind_array(i_tile) + & 
                                                  corr_fac_intercept_wind_array(i_tile))
                                end if                            
                            else if ((approx_wind(i_tile) == 2 )) then  
                                calc_wind = ustar_2/vkc * (log (z_eval/z0_m_new) + psi_m_z0_2 - psi_m_zref_2 )
                                if (ri_b< 0 ) then 
                                     wind_surf = wind_surf + f_area_ntile(i,i_tile)* calc_wind * &  
                                                 (log(z_eval) * corr_fac_slope_wind_array(i_tile) + & 
                                                  corr_fac_intercept_wind_array(i_tile))
                                     wind_surf_print = calc_wind * &  
                                                 (log(z_eval) * corr_fac_slope_wind_array(i_tile) + & 
                                                  corr_fac_intercept_wind_array(i_tile))
                                else if (ri_b >= 0) then 
                                     wind_surf = wind_surf + f_area_ntile(i,i_tile)* calc_wind * &  
                                                 (z_eval * corr_fac_slope_wind_array(i_tile) + & 
                                                  corr_fac_intercept_wind_array(i_tile))
                                     wind_surf_print = calc_wind * &  
                                                 (z_eval * corr_fac_slope_wind_array(i_tile) + & 
                                                  corr_fac_intercept_wind_array(i_tile))
                                end if                            
                            end if 
                            
                            if (wind_surf_print > wind_ilev) then 
                               print*, 'Still a problem'
                            end if 
                            
                            ! Correct temperature/specific humidity profiles in case the profiles 
                            ! are out of the bounds from the surface and lowest model 
                            ! level temperatues/specfic humidity. Some surface fluxes are simply 
                            ! unrealistic and cause completely wrong profiles which need to be 
                            ! corrected. This is partially caused by not having correct surface tile 
                            ! information.  
                              ! calc_temp and calc_q are potential values. Theoretically this should 
                              ! be converted into temperature and specific humidity. 
                              ! The heights in the atmospheric surface layer, however, are not particularly
                              ! high and will decrease in the future such that they do not provide 
                              ! substantial imrovements (<1%) when converted. For computational 
                              ! efficieny the conversion is not done.  
                       
                            if (approx_temp(i_tile) == 1) then 
                               calc_temp = tstar_2/vkc* Prandtl_turb * ( &
                                           log (z_eval/z0_h_new) + psi_h_z0_1 -psi_h_zref_1) + & 
                                           t_surf_ntile(i,i_tile)
                               if (mol_inv_2 < 0) then 
                                    t_surf_print  = calc_temp * & 
                                               ( log(z_eval) * corr_fac_slope_temp_array(i_tile) + & 
                                                corr_fac_intercept_temp_array(i_tile))
                               else if (mol_inv_2 >= 0) then 
                                     t_surf_print  = calc_temp * & 
                                               ( z_eval * corr_fac_slope_temp_array(i_tile) + & 
                                                corr_fac_intercept_temp_array(i_tile))
                               end if 
                            else if (approx_temp(i_tile) == 2 ) then 
                               calc_temp = tstar_2/vkc* Prandtl_turb * ( &
                                           log (z_eval/z0_h_new) + psi_h_z0_2 -psi_h_zref_2) + & 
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

                            if ((t_surf_print >= t_surf_ntile(i,i_tile) .and. t_surf_print > throw(i,ilev)) .or. & 
                                (t_surf_print <= t_surf_ntile(i,i_tile) .and. t_surf_print < throw(i,ilev))) then  
                                if (abs(t_surf_ntile(i,i_tile)-throw(i,ilev)) < 1.) then  
                                    call pw_linear_inter_1d(2, (/log(z_ref),log(z0_h_new)/), (/throw(i,ilev),t_surf_ntile(i,i_tile)/),   &
                                                            1, (/log(z_eval)/), pbl_trow(i,l_surf)) 
                                    t_surf_print=pbl_trow(i,l_surf)
                                else 
                                    if ((approx_temp(i_tile) == 1 .and. mol_inv_2 > 0.1) .or. & 
                                         (approx_temp(i_tile) == 2 .and. ri_b > 1)) then
                                        call pw_linear_inter_1d(2, (/z_ref,z0_h_new/), (/throw(i,ilev),t_surf_ntile(i,i_tile)/),   &
                                                                1, (/z_eval/), pbl_trow(i,l_surf)) 
                                        t_surf_print=pbl_trow(i,l_surf)
                                    else
                                        call pw_linear_inter_1d(2, (/log(z_ref),log(z0_h_new)/), (/throw(i,ilev),t_surf_ntile(i,i_tile)/),   &
                                                                1, (/log(z_eval)/), pbl_trow(i,l_surf)) 
                                        t_surf_print=pbl_trow(i,l_surf)
                                    end if 
                                end if 
                            end if 
                            ! Aggregate the temperature in the grid box
                            t_surf  = t_surf + f_area_ntile(i,i_tile) * t_surf_print 

                     
                            if (approx_q(i_tile) == 1) then 
                               calc_q = qstar_2/vkc* Prandtl_turb * ( &
                                        log (z_eval/z0_h_new) + psi_h_z0_1 -psi_h_zref_1) + & 
                                        q_surf_ntile(i,i_tile)
                               if (mol_inv_2 < 0) then 
                                    q_surf_print  = calc_q * & 
                                               ( log(z_eval) * corr_fac_slope_q_array(i_tile) + & 
                                                corr_fac_intercept_q_array(i_tile))
                               else if (mol_inv_2 >= 0) then 
                                     q_surf_print  = calc_q * & 
                                               ( z_eval * corr_fac_slope_q_array(i_tile) + & 
                                                corr_fac_intercept_q_array(i_tile))
                               end if 
                            else if (approx_q(i_tile) == 2 ) then 
                               calc_q = qstar_2/vkc* Prandtl_turb * ( &
                                        log (z_eval/z0_h_new) + psi_h_z0_2 -psi_h_zref_2) + & 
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

                            if ((q_surf_print >= q_surf_ntile(i,i_tile) .and. q_surf_print > qrow(i,ilev)) .or. & 
                                (q_surf_print <= q_surf_ntile(i,i_tile) .and. q_surf_print < qrow(i,ilev))) then  
                                if (abs(q_surf_ntile(i,i_tile)-qrow(i,ilev)) < 1.E-3) then  
                                    call pw_linear_inter_1d(2, (/log(z_ref),log(z0_h_new)/), (/qrow(i,ilev),q_surf_ntile(i,i_tile)/),   &
                                                            1, (/log(z_eval)/), pbl_qrow(i,l_surf)) 
                                    q_surf_print=pbl_qrow(i,l_surf)
                                else 
                                    if ((approx_q(i_tile) == 1 .and. mol_inv_2 > 0.1) .or. & 
                                         (approx_q(i_tile) == 2 .and. ri_b > 1)) then
                                        call pw_linear_inter_1d(2, (/z_ref,z0_h_new/), (/qrow(i,ilev),q_surf_ntile(i,i_tile)/),   &
                                                                1, (/z_eval/), pbl_qrow(i,l_surf)) 
                                        q_surf_print=pbl_qrow(i,l_surf)
                                    else
                                        call pw_linear_inter_1d(2, (/log(z_ref),log(z0_h_new)/), (/qrow(i,ilev),q_surf_ntile(i,i_tile)/),   &
                                                                1, (/log(z_eval)/), pbl_qrow(i,l_surf)) 
                                        q_surf_print=pbl_qrow(i,l_surf)
                                    end if 
                                end if 
                            end if 
                            ! Aggreagte specific humidity over the tiles
                            q_surf  = q_surf + f_area_ntile(i,i_tile) * q_surf_print 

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
                     pbl_trow(i,l_surf) = t_surf 
                     pbl_qrow(i,l_surf) = q_surf 
                     ! Calculate the wind components by keeping the ratio to each other
                     if ( urow(i,ilev) == 0 ) then 
                        pbl_urow(i,l_surf) = 0.
                        pbl_vrow(i,l_surf) = sign(wind_surf, vrow(i,ilev))
                     else if ( vrow(i,ilev) == 0 ) then 
                        pbl_urow(i,l_surf) = sign(wind_surf, urow(i,ilev))
                        pbl_vrow(i,l_surf) = 0.
                     else 
                        pbl_urow(i,l_surf) = sign(sqrt(wind_surf**2/(1+vrow(i,ilev)**2/urow(i,ilev)**2)),urow(i,ilev))
                        pbl_vrow(i,l_surf) = sign(sqrt(wind_surf**2/(1+urow(i,ilev)**2/vrow(i,ilev)**2)),vrow(i,ilev))
                     end if 

                  end do 
               
              end if 
            
              ! Interpolate the to output levels when requested levels are 
              ! within prognostic model leves
              call pw_linear_inter_1d(ilev, log(z_therm_mid(i,:)), throw(i,:),   &
                                     (phys_diag%iz_pbl_state)-l, log(phys_diag%z_pbl_state(l+1:)), pbl_trow(i,l+1:)) 
              call pw_linear_inter_1d(ilev, log(z_therm_mid(i,:)), urow(i,:),   &
                                     (phys_diag%iz_pbl_state)-l, log(phys_diag%z_pbl_state(l+1:)), pbl_urow(i,l+1:)) 
              call pw_linear_inter_1d(ilev, log(z_therm_mid(i,:)), vrow(i,:),   &
                                     (phys_diag%iz_pbl_state)-l, log(phys_diag%z_pbl_state(l+1:)), pbl_vrow(i,l+1:)) 
              call pw_linear_inter_1d(ilev, log(z_therm_mid(i,:)), qrow(i,:),   &
                                     (phys_diag%iz_pbl_state)-l, log(phys_diag%z_pbl_state(l+1:)), pbl_qrow(i,l+1:)) 

           end do 
           
           return

       end subroutine pbl_state_heights




   end module pbl_diag_mod