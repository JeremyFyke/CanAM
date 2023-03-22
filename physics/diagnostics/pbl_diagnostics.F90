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
                       !z0_q_new    = z0_heat_rot(i,i_tile)
                 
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

                       if (q_surf_ntile(i,i_tile)<0) then 
                          print*, i, "surface:", q_surf_ntile(i,i_tile)
                       end if 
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


                  !print*, '======~~~~~~~~~~~======='
                  !print*, f_area_ntile(i,:) 
                  !print*, q_surf_zeta, q_surf_rb, surf_q_diff, corr_fac_slope_q
                  !print*, '------------------------'
                  !print*, 
                  !if ( abs(surf_wind_diff(1)) <= abs(surf_wind_diff(2)) ) then
                  !   print*, 'WIND_SURF',&
                  !        wind_surf_zeta,wind_surf_rb, wind_surf_zeta*(z_ref * corr_fac_slope_wind + corr_fac_intercept_wind), & 
                  !        wind_ilev
                  !   print*, 'Factor:',z_ref * corr_fac_slope_wind + corr_fac_intercept_wind,10*corr_fac_slope_wind + corr_fac_intercept_wind
                  !else if ( abs(surf_wind_diff(2)) <= abs(surf_wind_diff(1)) ) then
                  !   print*, 'WIND_SURF', & 
                  !        wind_surf_zeta,wind_surf_rb,wind_surf_rb*(z_ref * corr_fac_slope_wind + corr_fac_intercept_temp), &
                  !        wind_ilev
                  !   print*, 'Factor:',z_ref * corr_fac_slope_wind + corr_fac_intercept_wind,10*corr_fac_slope_wind + corr_fac_intercept_wind
                  !end if
                  !if ( abs(surf_temp_diff(1)) <= abs(surf_temp_diff(2)) ) then
                  !       print*, 'T_SURF:',shxkj(i,ilev)*t_surf_zeta,&
                  !        shxkj(i,ilev)*t_surf_zeta*(z_ref * corr_fac_slope_temp + corr_fac_intercept_temp), & 
                  !        throw(i,ilev)
                  !       print*, 'Factor:',z_ref * corr_fac_slope_temp + corr_fac_intercept_temp,2*corr_fac_slope_temp + corr_fac_intercept_temp
                  !else if ( abs(surf_temp_diff(2)) <= abs(surf_temp_diff(1)) ) then
                  !       print*, 'T_SURF:', & 
                  !        t_surf_rb * shxkj(i,ilev) , & 
                  !        t_surf_rb * shxkj(i,ilev) * (z_ref * corr_fac_slope_temp + corr_fac_intercept_temp), throw(i,ilev)
                  !       print*, 'Factor:',z_ref * corr_fac_slope_temp + corr_fac_intercept_temp,2*corr_fac_slope_temp + corr_fac_intercept_temp
                  !end if 
 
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
                       
                            if (approx_temp(i_tile) == 1) then 
                               calc_temp = tstar_2/vkc* Prandtl_turb * ( &
                                           log (z_eval/z0_h_new) + psi_h_z0_1 -psi_h_zref_1) + & 
                                           t_surf_ntile(i,i_tile)
                               if (mol_inv_2 < 0) then 
                                    t_surf_print  = calc_temp * & !shxkj(i,ilev) * & 
                                               ( log(z_eval) * corr_fac_slope_temp_array(i_tile) + & 
                                                corr_fac_intercept_temp_array(i_tile))
                               else if (mol_inv_2 >= 0) then 
                                     t_surf_print  = calc_temp * & !shxkj(i,ilev) * & 
                                               ( z_eval * corr_fac_slope_temp_array(i_tile) + & 
                                                corr_fac_intercept_temp_array(i_tile))
                               end if 
                            else if (approx_temp(i_tile) == 2 ) then 
                               calc_temp = tstar_2/vkc* Prandtl_turb * ( &
                                           log (z_eval/z0_h_new) + psi_h_z0_2 -psi_h_zref_2) + & 
                                           t_surf_ntile(i,i_tile)
                               if (ri_b < 0) then 
                                     t_surf_print  = calc_temp * & !shxkj(i,ilev) * & 
                                               ( log(z_eval) * corr_fac_slope_temp_array(i_tile) + & 
                                                corr_fac_intercept_temp_array(i_tile))
                               else if (ri_b >= 0) then 
                                     t_surf_print  = calc_temp * & !shxkj(i,ilev) * & 
                                               ( z_eval * corr_fac_slope_temp_array(i_tile) + & 
                                                corr_fac_intercept_temp_array(i_tile))
                               end if 
                            end if 

                            if ((t_surf_print >= t_surf_ntile(i,i_tile) .and. t_surf_print > throw(i,ilev)) .or. & 
                                (t_surf_print <= t_surf_ntile(i,i_tile) .and. t_surf_print < throw(i,ilev))) then  
                                !print*, '~~~~~~~~~~~~~~~~~===========~~~~~~~~~~~~~~~~'
                                !print*, 'DIFFERENCE:', abs(t_surf_ntile(i,i_tile)-throw(i,ilev))
                                if (abs(t_surf_ntile(i,i_tile)-throw(i,ilev)) < 1.) then  
                                    !print*, 'aa temp', t_surf,'/', t_surf_ntile(i,i_tile), t_surf_print, throw(i,ilev)
                                    call pw_linear_inter_1d(2, (/log(z_ref),log(z0_h_new)/), (/throw(i,ilev),t_surf_ntile(i,i_tile)/),   &
                                                            1, (/log(z_eval)/), pbl_trow(i,l_surf)) 
                                    t_surf_print=pbl_trow(i,l_surf)
                                    !print*, 'aa temp', t_surf,'/', t_surf_ntile(i,i_tile), t_surf_print, throw(i,ilev)
                                else 
                                    if ((approx_temp(i_tile) == 1 .and. mol_inv_2 > 0.1) .or. & 
                                         (approx_temp(i_tile) == 2 .and. ri_b > 1)) then
                                        !print*, 'aa temp', t_surf,'/', t_surf_ntile(i,i_tile), t_surf_print, throw(i,ilev)
                                        call pw_linear_inter_1d(2, (/z_ref,z0_h_new/), (/throw(i,ilev),t_surf_ntile(i,i_tile)/),   &
                                                                1, (/z_eval/), pbl_trow(i,l_surf)) 
                                        t_surf_print=pbl_trow(i,l_surf)
                                        !print*, 'aa temp', t_surf,'/', t_surf_ntile(i,i_tile), t_surf_print, throw(i,ilev)
                                    else
                                        !print*, 'aa temp', t_surf,'/', t_surf_ntile(i,i_tile), t_surf_print, throw(i,ilev)
                                        call pw_linear_inter_1d(2, (/log(z_ref),log(z0_h_new)/), (/throw(i,ilev),t_surf_ntile(i,i_tile)/),   &
                                                                1, (/log(z_eval)/), pbl_trow(i,l_surf)) 
                                        t_surf_print=pbl_trow(i,l_surf)
                                        !print*, 'aa temp', t_surf,'/', t_surf_ntile(i,i_tile), t_surf_print, throw(i,ilev)
                                    end if 
                                end if 
                            end if 
                            t_surf  = t_surf + f_area_ntile(i,i_tile) * t_surf_print 

                            
                            if (approx_q(i_tile) == 1) then 
                               calc_q = qstar_2/vkc* Prandtl_turb * ( &
                                        log (z_eval/z0_h_new) + psi_h_z0_1 -psi_h_zref_1) + & 
                                        q_surf_ntile(i,i_tile)
                               if (mol_inv_2 < 0) then 
                                    q_surf_print  = calc_q * & !shxkj(i,ilev) * & 
                                               ( log(z_eval) * corr_fac_slope_q_array(i_tile) + & 
                                                corr_fac_intercept_q_array(i_tile))
                               else if (mol_inv_2 >= 0) then 
                                     q_surf_print  = calc_q * & !shxkj(i,ilev) * & 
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
                                !print*, '~~~~~~~~~~~~~~~~~===========~~~~~~~~~~~~~~~~'
                                !print*, 'DIFFERENCE:', abs(q_surf_ntile(i,i_tile)-qrow(i,ilev))
                                if (abs(q_surf_ntile(i,i_tile)-qrow(i,ilev)) < 1.E-3) then  
                                    !print*, 'aa qq', q_surf,'/', q_surf_ntile(i,i_tile), q_surf_print, qrow(i,ilev)
                                    call pw_linear_inter_1d(2, (/log(z_ref),log(z0_h_new)/), (/qrow(i,ilev),q_surf_ntile(i,i_tile)/),   &
                                                            1, (/log(z_eval)/), pbl_qrow(i,l_surf)) 
                                    q_surf_print=pbl_qrow(i,l_surf)
                                    !print*, 'aa qq', q_surf,'/', q_surf_ntile(i,i_tile), q_surf_print, qrow(i,ilev)
                                else 
                                    if ((approx_q(i_tile) == 1 .and. mol_inv_2 > 0.1) .or. & 
                                         (approx_q(i_tile) == 2 .and. ri_b > 1)) then
                                        !print*, 'aa qq', q_surf,'/', q_surf_ntile(i,i_tile), q_surf_print, qrow(i,ilev)
                                        call pw_linear_inter_1d(2, (/z_ref,z0_h_new/), (/qrow(i,ilev),q_surf_ntile(i,i_tile)/),   &
                                                                1, (/z_eval/), pbl_qrow(i,l_surf)) 
                                        q_surf_print=pbl_qrow(i,l_surf)
                                        !print*, 'aa qq', q_surf,'/', q_surf_ntile(i,i_tile), q_surf_print, qrow(i,ilev)
                                    else
                                        !print*, 'aa qq', q_surf,'/', q_surf_ntile(i,i_tile), q_surf_print, qrow(i,ilev)
                                        call pw_linear_inter_1d(2, (/log(z_ref),log(z0_h_new)/), (/qrow(i,ilev),q_surf_ntile(i,i_tile)/),   &
                                                                1, (/log(z_eval)/), pbl_qrow(i,l_surf)) 
                                        q_surf_print=pbl_qrow(i,l_surf)
                                        !print*, 'aa qq', q_surf,'/', q_surf_ntile(i,i_tile), q_surf_print, qrow(i,ilev)
                                    end if 
                                end if 
                            end if 
                            q_surf  = q_surf + f_area_ntile(i,i_tile) * q_surf_print 





                            
!                            if (approx_q(i_tile) == 1) then 
!                               calc_q = qstar_2/vkc* Prandtl_turb * ( &
!                                        log (z_eval/z0_h_new) + psi_h_z0_1 -psi_h_zref_1) + & 
!                                        q_surf_ntile(i,i_tile)
!                               if (mol_inv_2 < 0) then 
!                                     q_surf  = q_surf + f_area_ntile(i,i_tile) * calc_q * & 
!                                               ( log(z_eval) * corr_fac_slope_q_array(i_tile) + & 
!                                                corr_fac_intercept_q_array(i_tile))
!                                     q_surf_print  = calc_q * & 
!                                               ( log(z_eval) * corr_fac_slope_q_array(i_tile) + & 
!                                                corr_fac_intercept_q_array(i_tile))
!                               else if (mol_inv_2 >= 0) then 
!                                     q_surf  = q_surf + f_area_ntile(i,i_tile) * calc_q *  & 
!                                               ( z_eval * corr_fac_slope_q_array(i_tile) + & 
!                                                corr_fac_intercept_q_array(i_tile))
!                                     q_surf_print  = calc_q *  & 
!                                               ( z_eval * corr_fac_slope_q_array(i_tile) + & 
!                                                corr_fac_intercept_q_array(i_tile))
!                               end if 
!                            else if (approx_q(i_tile) == 2 ) then 
!                               calc_q = qstar_2/vkc* Prandtl_turb * ( &
!                                        log (z_eval/z0_h_new) + psi_h_z0_2 -psi_h_zref_2) + & 
!                                        q_surf_ntile(i,i_tile)
!                               if (ri_b < 0) then 
!                                     q_surf  = q_surf + f_area_ntile(i,i_tile) * calc_q * & 
!                                               ( log(z_eval) * corr_fac_slope_q_array(i_tile) + & 
!                                                corr_fac_intercept_q_array(i_tile))
!                                     q_surf_print  = calc_q * & 
!                                               ( log(z_eval) * corr_fac_slope_q_array(i_tile) + & 
!                                                corr_fac_intercept_q_array(i_tile))
!                               else if (ri_b >= 0) then 
!                                     q_surf  = q_surf + f_area_ntile(i,i_tile) * calc_q *  & 
!                                               ( z_eval * corr_fac_slope_q_array(i_tile) + & 
!                                                corr_fac_intercept_q_array(i_tile))
!                                     q_surf_print  = calc_q *  & 
!                                               ( z_eval * corr_fac_slope_q_array(i_tile) + & 
!                                                corr_fac_intercept_q_array(i_tile))
!                               end if 
!                            end if 

                            
                            !print*, 'wind', wind_surf,'/',wind_surf_print, wind_ilev
                            !print*, (z_eval * corr_fac_slope_wind_array(i_tile) + corr_fac_intercept_wind_array(i_tile)),(z_ref * corr_fac_slope_wind_array(i_tile) + corr_fac_intercept_wind_array(i_tile))
                            !print*, 'temp', t_surf,'/', t_surf_ntile(i,i_tile), t_surf_print, throw(i,ilev)
                            !print*, ( z_eval * corr_fac_slope_temp_array(i_tile) + corr_fac_intercept_temp_array(i_tile)),( z_ref * corr_fac_slope_temp_array(i_tile) + corr_fac_intercept_temp_array(i_tile))
                            !print*, 'q', q_surf,'/',q_surf_ntile(i,i_tile), q_surf_print, qrow(i,ilev)
                            !print*, ( z_eval * corr_fac_slope_q_array(i_tile) + corr_fac_intercept_q_array(i_tile)), ( z_ref * corr_fac_slope_q_array(i_tile) + corr_fac_intercept_q_array(i_tile))
                            !print*, 'z_eval:', z_eval, z0_m_new, z0_h_new, ri_b, mol_inv_2
                            !print*, i_tile, f_area_ntile(i,:)
                            !print*, '~~~~~~~~~~~~~~~~~===========~~~~~~~~~~~~~~~~'

                            
                            !q_surf    = q_surf + f_area_ntile(i,i_tile)*(qstar_2/vkc* Prandtl_turb * ( &
                            !            log (z_eval/z0_h_new) + psi_h_z0 -psi_h_zref) + q_surf_ntile(i,i_tile))
                            !z0_q      = z0_q + z0_h_new * f_area_ntile(i,i_tile)
                            !q_at_z0   = q_at_z0 + q_surf_ntile(i,i_tile) * f_area_ntile(i,i_tile)
                            !z0_m      = z0_m + z0_m_new * f_area_ntile(i,i_tile)
                            !z_eval_final = z_eval_final + f_area_ntile(i,i_tile) * z_eval
                            t_surface = t_surface + f_area_ntile(i,i_tile) * t_surf_ntile(i,i_tile)
                            !q_surface = q_surface + f_area_ntile(i,i_tile) * q_surf_ntile(i,i_tile)
                                        
                        end if 
                     end do
                    
                     !wind_surf = wind_surf * ( z_eval_final * corr_fac_slope_wind + corr_fac_intercept_wind)
                     if (wind_surf < 0) then 
                        wind_surf = vmin
                        print*, 'Carsten has a huge problem',z0_q,wind_surf, z0_m
                     end if 
                     pbl_trow(i,l_surf) = t_surf 
                     !if (q_surf < 0) then 
                     if ( ((pbl_trow(i,l_surf) > t_surface .and. pbl_trow(i,l_surf) > throw(i,ilev)) .or. &
                           (pbl_trow(i,l_surf) < t_surface .and. pbl_trow(i,l_surf) < throw(i,ilev))) .and. & 
                           (abs(pbl_trow(i,l_surf)-throw(i,ilev))>3. .and. abs(pbl_trow(i,l_surf)-t_surface)>2. )) then
                        !if (abs(t_surface-throw(i,ilev))<1.) then 
                        !   call pw_linear_inter_1d(2, (/log(z_therm_mid(i,ilev)),log(z0_q)/), (/throw(i,ilev),t_surface/),   &
                        !                          1, (/log(z_eval_final)/), pbl_trow(i,l_surf)) 
                        !else
                            print*, '=================~~~~~~~~~~~~~~========='
                            print*, 'trouble', pbl_trow(i,l_surf), t_surface, throw(i,ilev), phys_diag%z_pbl_state(l_surf),i
                            print*, 'trouble', f_area_ntile(i,1:2),f_area_ntile(i,5:6) 
                            print*, 'trouble', shxkj(i,ilev) * t_surf
                            print*, '==~~~~~~~~~~~~===========~~~~~~~~~~~~~~~'
                        !end if 
                     end if 
                     pbl_qrow(i,l_surf) = q_surf !q_surf * ( z_eval_final * corr_fac_slope_q + corr_fac_intercept_q)
                     !else
                     if (pbl_qrow(i,l_surf)<0 ) then ! .and. phys_diag%z_pbl_state(l_surf)< z_ref) then
                     !    pbl_qrow(i,l_surf)=q_at_z0
                         print*, 'Carsten has to correct it', pbl_qrow(i,l_surf) 
                     !    print*, q_at_z0, z0_q
                     end if 
                         
                     !end if 
                     !print*, "coming out:", wind_surf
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
             ! print*, 'z_to_determine:', phys_diag%z_pbl_state(l+1:), (phys_diag%iz_pbl_state)-l
              call pw_linear_inter_1d(ilev, log(z_therm_mid(i,:)), throw(i,:),   &
                                     (phys_diag%iz_pbl_state)-l, log(phys_diag%z_pbl_state(l+1:)), pbl_trow(i,l+1:)) 
              call pw_linear_inter_1d(ilev, log(z_therm_mid(i,:)), urow(i,:),   &
                                     (phys_diag%iz_pbl_state)-l, log(phys_diag%z_pbl_state(l+1:)), pbl_urow(i,l+1:)) 
              call pw_linear_inter_1d(ilev, log(z_therm_mid(i,:)), vrow(i,:),   &
                                     (phys_diag%iz_pbl_state)-l, log(phys_diag%z_pbl_state(l+1:)), pbl_vrow(i,l+1:)) 
              call pw_linear_inter_1d(ilev, log(z_therm_mid(i,:)), qrow(i,:),   &
                                     (phys_diag%iz_pbl_state)-l, log(phys_diag%z_pbl_state(l+1:)), pbl_qrow(i,l+1:)) 
!              do trac = 1,ntrac
!                 call pw_linear_inter_1d(ilev, log(z_therm_mid(i,:)), xrow(i,:,trac),   &
!                                        (phys_diag%iz_pbl_state)-l, log(phys_diag%z_pbl_state(l+1:)), pbl_xrow(i,l+1:,trac)) 
!              end do 

              if (any(pbl_qrow(i,:) < 0 )) then 
              print*, '----------------------------------------------'
              print*, "z:", z_therm_mid(i,ilev-3:ilev)
              print*, "PBL - u-row:", urow(i,ilev-3:ilev)
              print*, "z-PBL", phys_diag%z_pbl_state
              print*, "PBL - u-wind:", pbl_urow(i,:)
!!             
              print*, "z:", z_therm_mid(i,ilev-3:ilev)
              print*, "PBL - v-row:", vrow(i,ilev-3:ilev)
              print*, "z-PBL", phys_diag%z_pbl_state
              print*, "PBL - v-wind:", pbl_vrow(i,:)
!
              print*, "z:", z_therm_mid(i,ilev-3:ilev)
              print*, "PBL - tmep:", throw(i,ilev-3:ilev)
              print*, "z-PBL", phys_diag%z_pbl_state
              print*, "PBL - temp:", pbl_trow(i,:)

              print*, "z:", z_therm_mid(i,ilev-3:ilev)
              print*, "PBL - q:", qrow(i,ilev-3:ilev)
              print*, "z-PBL", phys_diag%z_pbl_state
              print*, "PBL - q:", pbl_qrow(i,:)


              print*, '-----------------------------------------------'
              end if 
           end do 


              !              l=1
!              
!              if (phys_diag%z_pbl_state(1) < z_therm_mid(i,ilev)) then
!                 wind_ilev = sqrt(urow(i,ilev)**2 + vrow(i,ilev)**2 )
!                 wind_ilev = max(vmin,wind_ilev)
!                 !tvirta = throw (i,ilev) * (1. + tvfa * qrow(i,ilev))
!                 !ustar1=zspd(i)*sqrt(cdm(i))
!                 ! Calcuatiopn of air density  
!                 rho=100.*p_therm_mid(i,ilev)/(rgas*throw(i,ilev))
!                 rfx = qfs(i)/rho
!                 tpot = throw(i,ilev)/shxkj(i,ilev)
                 ! Calculation of the water vapour mixing ratio (rwv) defined by the ratio 
                 ! of water vapour mass of water vapour mass to mass of dry air 
!                 rwv = qrow(i,ilev)/(1.-qrow(i,ilev))
!                 ! Determining virtuell potential temperature in saturated or unsaturated
!                 ! conditions
!                 rsat = tvfa * esat / (p_therm_mid(i,ilev)-esat)   
!                 if (rwv < rsat) then
!                    tvpot=tpot*(1.+ tvfa*qrow(i,ilev)/(1.-qrow(i,ilev)))
!                 else
!                    ! Calculation of liquid and solid water mixing ratio
!                    rli =  (xrow(i,l,ilwc) + xrow(i,l,iiwc))/(1.-qrow(i,ilev))
!                    tvpot = tpot*(1.+ tvfa*rsat - rli)
!                 end if  
!                 ! Calcualtion of the virtuel heat flux
!                 vptflx=(hfs(i)/(rho*cpres))*(1.+tvfa*q(i,ilev))+tvfa*rfx*tpot
!                 moleninv(i)= -vkc*grav*vptflx/(tvpot*(ustar(i)**3))

                 !print*, "--------------- PBL HEIGHTS ----------------"
!                 do while (phys_diag%z_pbl_state(l) < z_therm_mid(i,ilev))
!                    t_surf=0.
!                    u_surf=0.
!                    v_surf=0.
!                    q_surf=0.
!                    wind_test=0.
!                    wind_surf=0.
!                    wind_test_2=0.
!                    wind_test_3=0.
!                    wind_surf_rb=0.
!                    wind_surf_zeta=0.
!                    !print*, '--------------',i,il1,il2,'---------------'
!                    !if ( wind_ilev < 1 ) then 
!                    !print*, "wind ilev:", wind_ilev
!                    
!                     do i_tile=1,ntile
!                       if ( f_area_ntile(i,i_tile) > 0 ) then 
!                          z0_m_new    = z0_momentum_rot(i,i_tile)
!                          z0_m_new    = max(z0_m_new,1E-6)
!                          z0_h_new    = z0_heat_rot(i,i_tile)
!                          z0_q_new    = z0_heat_rot(i,i_tile)
!                      
!                          ustar_2=wind_ilev*sqrt(cdmrot(i,i_tile))
!                          rho_2 = p_therm_mid(i,ilev) / (rgas*throw(i,ilev))
!                          rfx_2 = qfsrot(i,i_tile)/rho_2
!                          tpot_2 = throw(i,ilev)/shxkj(i,ilev)
!                          tvpot_2=tpot_2*(1.+tvfa*qrow(i,ilev))/(1.-qrow(i,ilev))
!                          virt_tpot_flx_2=(hfsrot(i,i_tile)/(rho_2*cpres))*(1.+tvfa*qrow(i,ilev))+tvfa*rfx_2*tpot_2
!                          mol_inv_2= -vkc*grav*virt_tpot_flx_2/(tvpot_2*(ustar_2**3))
!                          qstar_2 = -rfx_2/ustar_2
!                          tstar_2=vptflx_2/ustar_2
!                          
!                          crib=-grav*z_therm_mid(i,ilev)/(tvpot_2* wind_ilev**2)
!                          tvirtg=t_surf_ntile(i,i_tile)* (1+tvfa * q_surf_ntile(i,i_tile))
!                          ri_b = crib*(tvirtg-tvpot_2)
!                          !print*, 'calculated MOLI and RiB'
!                          !print*, mol_inv_2,ri_b
!
!                          ustar_new   = ustar_ntile(i,i_tile)
!                          z_ref_new   = phys_diag%z_pbl_state(l)
!                          z_ref_new   = z_therm_mid(i,ilev)
!                          ustar_new   = ustar_ntile(i,i_tile)
!                          ustar_recal = sqrt(cdmrot(i,i_tile)* (urow(i,ilev)**2 + vrow(i,ilev)**2))
!                          tstar_new   = tstar_ntile(i,i_tile)
!                          qstar_new   = qstar_ntile(i,i_tile)
!                          mol_inv_new = mol_inv_ntile(i,i_tile)
!                          ! Abdella approximation for all tiles except lakes
!                          if (i_tile < 2 .or. i_tile > 4 ) then 
!                             psi_m_zref  = stability_function_momentum("abdella1996",zeta=z_ref_new*mol_inv_new)
!                             psi_m_z0    = stability_function_momentum("abdella1996",zeta=z0_m_new*mol_inv_new)
!                          else
!                             psi_m_zref  = stability_function_momentum("canesm51_lakes",zeta=z_ref_new*mol_inv_new)
!                             psi_m_z0    = stability_function_momentum("canesm51_lakes",zeta=z0_m_new*mol_inv_new)
!                          end if 
!                          
!                          if (i_tile < 2 .or. i_tile > 4 ) then 
!                             psi_m_zref_2  = stability_function_momentum("abdella1996",zeta=z_ref_new*mol_inv_2)
!                             psi_m_z0_2    = stability_function_momentum("abdella1996",zeta=z0_m_new*mol_inv_2)
!                          else
!                             psi_m_zref_2  = stability_function_momentum("canesm51_lakes",zeta=z_ref_new*mol_inv_2)
!                             psi_m_z0_2    = stability_function_momentum("canesm51_lakes",zeta=z0_m_new*mol_inv_2)
!                          end if 
!                          
!                          if (i_tile < 2 .or. i_tile > 4 ) then 
!                             psi_m_zref_3  = stability_function_momentum("canesm51",Ri_b=ri_b,z0_momentum=z0_m_new, & 
!                                                                       z0_heat=z0_h_new,z_ref=z_ref_new,z_eval=z_ref_new, & 
!                                                                       tvirta=tvpot_2, tvirtg=tvirtg, mag_wind=wind_ilev, &
!                                                                       crib=crib)
!                             psi_m_z0_3    = stability_function_momentum("canesm51",Ri_b=ri_b,z0_momentum=z0_m_new, & 
!                                                                       z0_heat=z0_h_new,z_ref=z_ref_new,z_eval=z0_m_new, & 
!                                                                       tvirta=tvpot_2, tvirtg=tvirtg, mag_wind=wind_ilev, & 
!                                                                       crib=crib)
!                          else
!                             psi_m_zref_3  = stability_function_momentum("canesm51_lakes",zeta=z_ref_new*mol_inv_2)
!                             psi_m_z0_3    = stability_function_momentum("canesm51_lakes",zeta=z0_m_new*mol_inv_2)
!                          end if 
!                          wind_surf = wind_surf + f_area_ntile(i,i_tile)*ustar_new/vkc * ( & 
!                                      log (z_ref_new/z0_m_new) + psi_m_z0 - psi_m_zref )
!                          wind_test = wind_test + f_area_ntile(i,i_tile)*ustar_recal/vkc * ( & 
!                                      log (z_ref_new/z0_m_new) + psi_m_z0 - psi_m_zref )
!                          wind_test_2 = wind_test_2 + f_area_ntile(i,i_tile)*ustar_2/vkc * ( & 
!                                      log (z_ref_new/z0_m_new) + psi_m_z0_2 - psi_m_zref_2 )
!                          wind_test_3 = wind_test_3 + f_area_ntile(i,i_tile)*ustar_2/vkc * ( & 
!                                      log (z_ref_new/z0_m_new) + psi_m_z0_3 - psi_m_zref_3 )
!                          
!                          !print*, 'ustar', ustar_new, ustar_recal, ustar_2
!                          !print*, 'z_ref/z_0', z_ref_new, z0_m_new
!                          !print*, 'psi_ref', psi_m_zref, psi_m_zref_2, psi_m_zref_3
!                          !if ((wind_surf> zspd(i) + 1 .or. wind_surf< zspd(i) -1)) then
!                          !    print*, "Final - loop -- C_ERROR:"
!                          !    print*, ustar_new/vkc, log(z_ref_new/z0_m_new), psi_m_z0, psi_m_zref
!                          !    print*, ustar_new/vkc * (log(z_ref_new/z0_m_new) + psi_m_z0 - psi_m_zref)
!                          !end if 
!                          !wind_test = wind_test + f_area_ntile(i,i_tile) * wind_surf
!                   
!                          !print*, "Fare:", f_area_ntile(i,:)
!                          !print*, 'zo_momentum', z0_momentum_rot(i,i_tile),ustar_new/vkc,log(z_ref_new/z0_m_new),psi_m_z0,psi_m_zref
!                          !print*, 'ustar**2/cdm',sqrt(ustar_ntile(i,i_tile)**2/cdmrot(i,i_tile))
!                          !print*, 'calculations:',ustar_new/vkc *log (z_ref_new/z0_m_new) + psi_m_z0 - psi_m_zref 
!                          !print*, 'ustar', ustar_ntile(i,i_tile)
!                       end if ! End of tile fraction >0 conndition 
!                     end do ! End of tiling looop
!                    !end if ! END of low wind speed condition
!                    
!                    surf_wind_diff(1)=wind_test_2-wind_ilev
!                    surf_wind_diff(2)=wind_test_3-wind_ilev
!                    
!                    !ind_min_diff=minloc(surf_wind_diff)
!                    print*, 'minloc',minloc(surf_wind_diff)
!                    if ( (all(surf_wind_diff > 0.1*wind_ilev) .and. wind_ilev < 3) .or. minval(abs(surf_wind_diff)) > 2. ) then 
!                       wind_low_wind(1)=0
!                       wind_low_wind(2)=wind_ilev
!                       z_low_wind(1)=log(z0_m_new)
!                       z_low_wind(2)=log(z_therm_mid(i,ilev))
!                       call pw_linear_inter_1d(size(z_low_wind), z_low_wind, wind_low_wind, &
!                                               size(z_low_wind), z_low_wind, wind_low_out)
!                       wind_test=wind_low_out(2)                        
!                       wind_test_2=wind_low_out(2)
!                       wind_test_3=wind_low_out(2)
!                       wind_surf=wind_low_out(2)
!                  
!                    else
!                       if ( ind_min_diff == 1 ) then 
!                       else if (ind_min_diff == 2) then 
!                       end if 
!                    end if
!
!
!
!                    if ( wind_ilev <= 2. ) then
!
!                       print*, "LOW WIND:,",wind_surf,wind_test,wind_test_2,wind_test_3,wind_ilev
!                         
!                    end if 
!                    !else
!               
!                  
!                  
!                    if ( urow(i,ilev) == 0 ) then 
!                       u_surf = 0.
!                       v_surf = sign(wind_surf, vrow(i,ilev))
!                    else if ( vrow(i,ilev) == 0 ) then 
!                       u_surf = sign(wind_surf, urow(i,ilev))
!                       v_surf = 0.
!                    else 
!                       u_surf = sign(sqrt(wind_surf**2/(1+vrow(i,ilev)**2/urow(i,ilev)**2)),urow(i,ilev))
!                       v_surf = sign(sqrt(wind_surf**2/(1+urow(i,ilev)**2/vrow(i,ilev)**2)),vrow(i,ilev))
!                    end if 
!                   
!
!                    
!
!
!                    surf_wind(1) = abs(wind_test-wind_ilev)
!                    surf_wind(2) = abs(wind_test_2-wind_ilev)
!                    surf_wind(3) = abs(wind_test_3-wind_ilev)
!                   
!                    
!                   ! if ( minval(surf_wind) > 1.0 .and. wind_ilev < 1.5) then 
!
!                    
!                    if ( minval(surf_wind) > 2. .and. wind_ilev < 10. ) then
!                        !print*, "Final:"
!                        !print*, ustar_new, ustar_recal, ustar_2 ! ustar_new/vkc, log(z_ref_new/z0_m_new), psi_m_z0, psi_m_zref
!                   !     print*, "PROBLEM--CARSTEN"
!                        print*, "fare",f_area_ntile(i,:)
!                        !print*, "z0_momentum",z0_momentum_rot(i,:)
!                        !print*, "ustar",ustar_ntile(i,:)
!                        !print*, "MOL:",mol_inv_ntile(i,:)
!                        !print*, "z:", z_ref_new , z_therm_mid(i,ilev)
!                        print*, "W -surface:", wind_test, wind_test_2, wind_test_3, wind_surf !ustar_new*log(z_ref_new/z0_m_new)/vkc
!                        !print*, "W -surface component:", sqrt(u_surf**2+v_surf**2)
!                        print*, "U- sim:", wind_ilev
!                        !if ( wind_ilev > 2. ) then
!                        !   print*, "PROBLEM-LOW-WIND" 
!                        !end if 
!                        print*, "DIFF:", wind_test-wind_ilev, wind_test_2-wind_ilev, wind_test_3-wind_ilev
!                        print*, "Minimum approximation is:", minloc(surf_wind), mol_inv_2, ri_b
!                        if (minval(surf_wind)>3) then 
!                           print*, "PROBLEM--CARSTEN"
!                        end if 
!                          !print*, mol_inv_2,ri_b
!                        !print*, "u - surface:", u_surf
!                        !print*, "u - sim:", urow(i,ilev)
!                        !print*, "v - surface:", v_surf
!                        !print*, "v - sim", vrow(i,ilev)
!                    end if 
!                 !print*, inv_monin_obukhov_length(i), vkc, ustar(i),ustar1,z0_momentum(i),z0_heat(i)
!                    !#print*, cdh(i)/ustar(i)
!                    !print*, "cdm over each tile:", cdmrot(i,:)
!                    !print*, "cdm agg",cdm(i)
!                    !print*, "farerot of each tile:", farerot(i,:)
!                    !testing=0
!                    !do i_tile=1,ntile
!                    !    testing=testing+z0_momentum_rot(i,i_tile)*farerot(i,i_tile)
!                    !end do
!                    !print*, "z0_momentum over each tile", z0_momentum_rot(i,:)
!                    !print*, "z0 momentum agg:", z0_momentum(i),testing
!                    !testing=0
!                    !do i_tile=1,ntile
!                    !    testing=testing+z0_heat_rot(i,i_tile)*farerot(i,i_tile)
!                    !end do
!                    !print*, "z0_heat over each tile", z0_heat_rot(i,:)
!                    !print*, "z0 heat agg:", z0_heat(i),testing
!                    print*, '-----------------  END ---------------------'
!                    l = l + 1
!
!                 end do ! end of height loop below lowest model level 
!              end if ! enf ofg heights below lowest model level condition 
              !print*, phys_diag%z_pbl_state(l:)
              
              !print*, "PBL - temp:", pbl_trow(i,:)
              !print*, "SIM - temp:", throw(i,(ilev-phys_diag%iz_pbl_state):)
              !print*, "PBL - u-wind:", pbl_urow(i,:)
              !print*, "PBL - v-wind:", pbl_vrow(i,:)
              !print*, "SIM - u-wind:", urow(i,(ilev-phys_diag%iz_pbl_state):)
              !print*, "PBL - Q:", pbl_qrow(i,:)
              !print*, "SIM - Q:", qrow(i,(ilev-phys_diag%iz_pbl_state):)
              !print*, "CD :", cdm(i)
              !print*, "surface wind", zspd(i), sqrt(urow(i,ilev)**2 + vrow(i,ilev)**2)
              !do trac = 1,ntrac
              !   print*, "PBL - X:", trac, pbl_xrow(i,:,trac)
              !   print*, "SIM - X:", trac, xrow(i,(ilev-phys_diag%iz_pbl_state):,trac)
              !end do
          
              !call bisect_direct_quadratic_regula_falsi("func_z0",ax,bx, & 
              !      z_therm_mid(i,ilev),inv_monin_obukhov_length(i),     &
              !      sqrt(urow(i,ilev)**2+vrow(i,ilev)**2),0.,1.,ustar(i),  & 
              !      xzero,fzero,iflag)
             
              !if (xzero == bx) then
              !   print*, "The estimated z0 = ",xzero, "MOL=", inv_monin_obukhov_length(i)
              !   print*, "IFLAG is", iflag
              !end if 
              !
              !print*, "--------------- END PBL HEIGHTS ----------------"
              
           !end do ! End of latitutde loop 
           return

          
       end subroutine pbl_state_heights




   end module pbl_diag_mod