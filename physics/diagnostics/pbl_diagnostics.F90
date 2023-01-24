!> \file pbl_diag_mod.F90
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

module pbl_diag_mod


    implicit none

    public :: pbl_diag
   
    contains
       
       subroutine pbl_diag(phys_arrays, xrow, qrow, throw, urow, vrow, tfrow,  &
                           pressg,                                             & 
                           shj, shtj, sgj, sgbj, shtxkj,                       &
                           ilev, ntrac, il1, il2, ilg,                         &
                           cdm, zspd)

           use agcm_types_mod,   only: phys_arrays_type

           !use psizes_19,       only: ilev, ntrac, im, i_pbl
           
           use agcm_types_mod,  only: phys_options,    &       !> derived type for physical options
                                      phys_diag                !> derived type for physical diagnostics
           use phys_functions,  only: physical_height          !> routine to calculate the physical height above the surface
           
           implicit none
           !real,    intent(in) :: dtadv   !< Advective timestep for atmospheric model \f$[seconds]\f$
           !real,    intent(in) :: saverad !<
           !real,    intent(in) :: savebeg !<
           integer, intent(in) :: il1   !< Index of first atmospheric column for calculations \f$[unitless]\f$
           integer, intent(in) :: il2   !< Index of last atmospheric column for calculations \f$[unitless]\f$
           integer, intent(in) :: ilg   !< Total number of atmospheric columns \f$[unitless]\f$
           integer, intent(in) :: ilev  !< Total number of atmospheric levels \f$[unitless]\f$
           integer, intent(in) :: ntrac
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
           !real, intent(in),    dimension(ilg,ilev)   :: shxkj !< sigma**(rgas/cpres) at layers centres \f$[unitless]\f$
         
           !real, intent(out),   dimension(ilg,ilev)   :: wsub !< Variable description\f$[units]\f$
           !real, intent(in),    dimension(ilg,ilev)   :: utendgw !< Variable description\f$[units]\f$
           !real, intent(in),    dimension(ilg,ilev)   :: vtendgw !< Variable description\f$[units]\f$
           !real, intent(in),    dimension(ilg,ilev)   :: utendcv !< Variable description\f$[units]\f$
           !real, intent(in),    dimension(ilg,ilev)   :: vtendcv !< Variable description\f$[units]\f$
           !real, intent(in),    dimension(ilg,ilev)   :: tsgb   !< Variable description\f$[units]\f$
           !real, intent(in),    dimension(ilg,im)     :: qgrot  !< Variable description\f$[units]\f$
           !real, intent(in),    dimension(ilg,im)     :: cdmrot !< Variable description\f$[units]\f$
           !real, intent(in),    dimension(ilg,im)     :: qfsrot !< Variable description\f$[units]\f$
           !real, intent(in),    dimension(ilg,im)     :: hfsrot !< Variable description\f$[units]\f$
           !real, intent(in),    dimension(ilg,im)     :: zclf   !< Variable description\f$[units]\f$
           !real, intent(in),    dimension(ilg)        :: qgrow  !< Variable description\f$[units]\f$
           real, intent(in),    dimension(ilg)        :: cdm    !< Variable description\f$[units]\f$
           !real, intent(in),    dimension(ilg)        :: qfsrol !< Variable description\f$[units]\f$
           !real, intent(in),    dimension(ilg)        :: hfsrol !< Variable description\f$[units]\f$
           real, intent(in),    dimension(ilg)        :: zspd   !< Variable description\f$[units]\f$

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


           p_surf = pressg


           temp_therm_mid = throw
           temp_therm_interface = tfrow

           call physical_height( z_therm_mid, p_therm_mid , z_therm_interface, p_therm_interface,  &  
                                 temp_therm_mid, temp_therm_interface, p_surf, phys_arrays%gtrow,  &
                                 shj, shtj,                                                        &
                                 ilg, il1, il2, ilev)
        
           print*, "---------- PBL DIAG ----------"
           print*, z_therm_mid(1,:)
           print*, z_therm_interface(1,:)
           print*, sgj(1,:)
           print*, shj(1,:)         
           print*, "----------- END PBL DIAG ------------"

           ! Estimate the wind speeds at predefined heights above the surface
           if (phys_diag%switch_pbl_state_heights) then 
               print*, "Carsten is in the new module"
               call pbl_state_heights( pbl_trow, pbl_qrow, pbl_urow, pbl_vrow, pbl_xrow,  & 
                                       throw, qrow, urow, vrow, xrow,                     &
                                       z_therm_mid, shtxkj, p_therm_mid,                  & 
                                       ilg, il1, il2, ilev, ntrac,                        & 
                                       cdm, zspd)                               
           end if
           ! Estimate wind gusts
           !if (switch_pbl_gust) then
           !    call pbl_gust()
           !end if 
   
           return
       end subroutine pbl_diag



       subroutine pbl_state_heights( pbl_trow, pbl_qrow, pbl_urow, pbl_vrow, pbl_xrow,  & 
                                     throw, qrow, urow, vrow, xrow,                     &
                                     z_therm_mid,  shtxkj, p_therm_mid,                 & 
                                     ilg, il1, il2, ilev, ntrac,                        &
                                     cdm, zspd)
          
           use interpolation,   only: pw_linear_inter_1d    
           use agcm_types_mod,  only: phys_options,    &       !> derived type for physical options
                                      phys_diag                !> derived type for physical diagnostics
           !          
           implicit none 
 
 
           real, dimension(ilg,phys_diag%iz_pbl_state),       intent(inout) :: pbl_trow
           real, dimension(ilg,phys_diag%iz_pbl_state),       intent(inout) :: pbl_qrow
           real, dimension(ilg,phys_diag%iz_pbl_state),       intent(inout) :: pbl_urow
           real, dimension(ilg,phys_diag%iz_pbl_state),       intent(inout) :: pbl_vrow
           real, dimension(ilg,phys_diag%iz_pbl_state,ntrac), intent(inout) :: pbl_xrow
          
           real, dimension(ilg,ilev), intent(in) :: z_therm_mid    !< Physical height of thermodynamic mid-levels \f$[m]\f$
           real, dimension(ilg,ilev), intent(in) :: shtxkj          !< sigma**(rgas/cpres) at layers tops \f$[unitless]\f$
           real, dimension(ilg,ilev), intent(in) :: p_therm_mid    !< Pressure on thermodynamic mid-levels \f$[Pa]\f$

           real, intent(in), dimension(ilg,ilev,ntrac) :: xrow !< Tracer mixing ratio\f$[units]\f$
           real, intent(in), dimension(ilg,ilev)       :: qrow  !< Physics internal field for specific humidity \f$[kg kg^{-1}]\f$
           real, intent(in), dimension(ilg,ilev)       :: urow !< u-wind (real).
           real, intent(in), dimension(ilg,ilev)       :: vrow !< v-wind (real).
           real, intent(in), dimension(ilg,ilev)       :: throw !< Physics internal field for temperature \f$[K]\f$

           real, intent(in), dimension(ilg)            :: cdm ! Drag coefficient
           real, intent(in), dimension(ilg)            :: zspd ! wind speed at lower model level sqrt(u**2+v**2)


           integer, intent(in) :: il1   !< Index of first atmospheric column for calculations \f$[unitless]\f$
           integer, intent(in) :: il2   !< Index of last atmospheric column for calculations \f$[unitless]\f$
           integer, intent(in) :: ilg   !< Total number of atmospheric columns \f$[unitless]\f$
           integer, intent(in) :: ilev  !< Total number of atmospheric levels \f$[unitless]\f$
           integer, intent(in) :: ntrac

           real :: ustar   !< friction velocity (\f$m s^{-1}\f$) 
           real :: rho     !< density (\f$ kg m^{-3}\f$)
           real :: rfx     !<  
           real :: tpot    !< 
           !real :: 

           ! Intger variables for loops
           integer :: i       ! index of the atmospheric column
           integer :: l       ! index of the atmospheric level
           integer :: trac    ! index of the tracer


           ! Initialize the 
           pbl_trow = 0
           do i = il1,il2
              l = 1

              if (phys_diag%z_pbl_state(1) < z_therm_mid(i,ilev)) then
                 ustar=zspd(i)*sqrt(cdm(i))
                 ! Calcuatiopn of air density  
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

                 print*, "--------------- PBL HEIGHTS ----------------"
                 do while (phys_diag%z_pbl_state(l) < z_therm_mid(i,ilev))
                    print*, "z:", phys_diag%z_pbl_state(l), z_therm_mid(i,ilev)
                    l = l + 1

                 end do 
              end if 
              print*, phys_diag%z_pbl_state(l:)
              
              call pw_linear_inter_1d(ilev, log(z_therm_mid(i,:)), throw(i,:),   &
                                     (phys_diag%iz_pbl_state)-l+1, log(phys_diag%z_pbl_state(l:)), pbl_trow(i,l:)) 
              call pw_linear_inter_1d(ilev, log(z_therm_mid(i,:)), urow(i,:),   &
                                     (phys_diag%iz_pbl_state)-l+1, log(phys_diag%z_pbl_state(l:)), pbl_urow(i,l:)) 
              call pw_linear_inter_1d(ilev, log(z_therm_mid(i,:)), vrow(i,:),   &
                                     (phys_diag%iz_pbl_state)-l+1, log(phys_diag%z_pbl_state(l:)), pbl_vrow(i,l:)) 
              call pw_linear_inter_1d(ilev, log(z_therm_mid(i,:)), qrow(i,:),   &
                                     (phys_diag%iz_pbl_state)-l+1, log(phys_diag%z_pbl_state(l:)), pbl_qrow(i,l:)) 
              do trac = 1,ntrac
                 call pw_linear_inter_1d(ilev, log(z_therm_mid(i,:)), xrow(i,:,trac),   &
                                        (phys_diag%iz_pbl_state)-l+1, log(phys_diag%z_pbl_state(l:)), pbl_xrow(i,l:,trac)) 
              end do 
              print*, "PBL - temp:", pbl_trow(i,:)
              print*, "SIM - temp:", throw(i,(ilev-phys_diag%iz_pbl_state):)
              print*, "PBL - u-wind:", pbl_urow(i,:)
              print*, "SIM - u-wind:", urow(i,(ilev-phys_diag%iz_pbl_state):)
              print*, "PBL - Q:", pbl_qrow(i,:)
              print*, "SIM - Q:", qrow(i,(ilev-phys_diag%iz_pbl_state):)
              print*, "CD :", cdm(i)
              print*, "surface wind", zspd(i), sqrt(urow(i,ilev)**2 + vrow(i,ilev)**2)
              do trac = 1,ntrac
                 print*, "PBL - X:", trac, pbl_xrow(i,:,trac)
                 print*, "SIM - X:", trac, xrow(i,(ilev-phys_diag%iz_pbl_state):,trac)
              end do
              print*, "--------------- END PBL HEIGHTS ----------------"
              
           end do
           return
       end subroutine pbl_state_heights


   
   end module pbl_diag_mod
   