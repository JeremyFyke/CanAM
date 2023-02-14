!> \file pbl_diag_mod.F90
!> \brief Brief description of the routine purpose.
!!
!! @author Carsten Abraham
!

module pbl_diag_mod


    implicit none

    public :: pbl_diag
    abstract interface 
      function func (z0,z,lmoninv,x1,x0,prandtl,ustar)
        real             :: func
        real, intent(in) :: z0, z, lmoninv, x1, x0, prandtl, ustar    
      end function func
    end interface 
   
    contains


       subroutine pbl_diag(phys_arrays, xrow, qrow, throw, urow, vrow, tfrow,  &
                           pressg,                                             & 
                           shj, shtj, sgj, sgbj, shtxkj,                       &
                           ilev, ntrac, il1, il2, ilg,                         &
                           cdm, cdh, zspd,ishf,z0_momentum,z0_heat)

           use agcm_types_mod,  only: phys_arrays_type

           use agcm_types_mod,  only: phys_options,    &       !> derived type for physical options
                                      phys_diag                !> derived type for physical diagnostics
           use phys_functions,  only: physical_height          !> routine to calculate the physical height above the surface

           use surface_layer,   only: stability_function_momentum,   &  !> Stability functions for momentum
                                      stability_function_heat           !> Stability functions for heat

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
           real, intent(in),    dimension(ilg)        :: cdh    !< Variable description\f$[units]\f$
           !real, intent(in),    dimension(ilg)        :: qfsrol !< Variable description\f$[units]\f$
           !real, intent(in),    dimension(ilg)        :: hfsrol !< Variable description\f$[units]\f$
           real, intent(in),    dimension(ilg)        :: zspd   !< Variable description\f$[units]\f$
           real, intent(in),    dimension(ilg)        :: z0_momentum
           real, intent(in),    dimension(ilg)        :: z0_heat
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
           if (phys_diag%switch_pbl_state_heights) then 
               print*, "Carsten is in the new module"
               print*, "The size of the cdm is ", size(cdm)
               print*, "The size of the cdh is ", size(cdh)
               print*, "The sizes of z0_momentum and z0_heat are ", size(z0_momentum),size(z0_heat)
               call pbl_state_heights( pbl_trow, pbl_qrow, pbl_urow, pbl_vrow, pbl_xrow,  & 
                                       throw, qrow, urow, vrow, xrow,                     &
                                       z_therm_mid, shtxkj, p_therm_mid,                  & 
                                       ilg, il1, il2, ilev, ntrac,                        & 
                                       cdm, cdh, zspd, phys_arrays%ilmorol, phys_arrays%uerol, &
                                       z0_momentum, z0_heat)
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



       subroutine pbl_state_heights( pbl_trow, pbl_qrow, pbl_urow, pbl_vrow, pbl_xrow,  & 
                                     throw, qrow, urow, vrow, xrow,                     &
                                     z_therm_mid,  shtxkj, p_therm_mid,                 & 
                                     ilg, il1, il2, ilev, ntrac,                        &
                                     cdm, cdh, zspd, inv_monin_obukhov_length, ustar,        &
                                     z0_momentum, z0_heat)
          
           use interpolation,   only: pw_linear_inter_1d    
           use agcm_types_mod,  only: phys_options,    &       !> derived type for physical options
                                      phys_diag                !> derived type for physical diagnostics
           use phys_consts,     only: vkc

           implicit none 

           real :: root,ax,bx,xzero,fzero,error
           integer :: iflag 
          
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

           real, intent(in), dimension(ilg)            :: cdm                       !< Drag coefficient
           real, intent(in), dimension(ilg)            :: cdh                       !< Drag coefficient
           real, intent(in), dimension(ilg)            :: zspd                      !< wind speed at lower model level sqrt(u**2+v**2)
           real, intent(in), dimension(ilg)            :: inv_monin_obukhov_length  !< Inverse Monin-Obukhov length \f$[m^{-1}]\f$
           real, intent(in), dimension(ilg)            :: ustar                     !< Friction velocity \f$[m s$^{-1}]\f$

           integer, intent(in) :: il1   !< Index of first atmospheric column for calculations \f$[unitless]\f$
           integer, intent(in) :: il2   !< Index of last atmospheric column for calculations \f$[unitless]\f$
           integer, intent(in) :: ilg   !< Total number of atmospheric columns \f$[unitless]\f$
           integer, intent(in) :: ilev  !< Total number of atmospheric levels \f$[unitless]\f$
           integer, intent(in) :: ntrac

           real, intent(in),    dimension(ilg)        :: z0_momentum
           real, intent(in),    dimension(ilg)        :: z0_heat
           
           real :: ustar1   !< friction velocity (\f$m s^{-1}\f$) 
           real :: rho     !< density (\f$ kg m^{-3}\f$)
           real :: rfx     !<  
           real :: tpot    !< 
           !real :: 

           ! Intger variables for loops
           integer :: i       ! index of the atmospheric column
           integer :: l       ! index of the atmospheric level
           integer :: trac    ! index of the tracer

           ax = epsilon(1.)*100
           bx = 0.2

      
           ! Initialize the 
           pbl_trow = 0
           do i = il1,il2
              l = 1

              if (phys_diag%z_pbl_state(1) < z_therm_mid(i,ilev)) then
                 ustar1=zspd(i)*sqrt(cdm(i))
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

                 !print*, "--------------- PBL HEIGHTS ----------------"
                 do while (phys_diag%z_pbl_state(l) < z_therm_mid(i,ilev))
                    print*, "z:", phys_diag%z_pbl_state(l), z_therm_mid(i,ilev)
                    print*, inv_monin_obukhov_length(i), vkc, ustar(i),ustar1,z0_momentum(i),z0_heat(i)
                    print*, cdh(i)/ustar(i)
                    l = l + 1

                 end do 
              end if 
              !print*, phys_diag%z_pbl_state(l:)
              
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
              
           end do
           return

          
       end subroutine pbl_state_heights


!*****************************************************************************************
!>
!  Bisected Direct Quadratic Regula Falsi (BDQRF) root solver method
!  to find the root of a 1D function.
!
!### See also
!  * R. G. Gottlieb, B. F. Thompson, "Bisected Direct Quadratic Regula Falsi",
!    Applied Mathematical Sciences, Vol. 4, 2010, no. 15, 709-718.
    subroutine bisect_direct_quadratic_regula_falsi(func_name,ax,bx, & 
                                    z,lmoninv,x1,x0,prandtl,ustar, &  
                                    xzero,fzero,iflag)

    implicit none

    character(*) :: func_name 
    real,intent(in)  :: ax      !! left endpoint of initial interval
    real,intent(in)  :: bx      !! right endpoint of initial interval
    real,intent(out) :: xzero   !! abscissa approximating a zero of `f` in the interval `ax`,`bx`
    real,intent(out) :: fzero   !! value of `f` at the root (`f(xzero)`)
    integer,intent(out)  :: iflag   !! status flag (`0`=root found, `-2`=max iterations reached)
   
    real, intent(in) :: z,lmoninv,x1,x0,prandtl,ustar

    procedure(func), pointer :: function_to_solve => null() !! user function to find the root of

    real :: xdn,ydn,xup,yup,d,xm,ym,a,b,y2
    integer :: i !! counter
   
    integer,parameter :: maxiter = 5000       

    if ( func_name == "func_z0" ) then 
        function_to_solve => func_z0
    end if 
    ! initialize:
    iflag = 0
    xzero = ax
    fzero = function_to_solve(ax,z,lmoninv,x1,x0,prandtl,ustar)
    y2    = function_to_solve(bx,z,lmoninv,x1,x0,prandtl,ustar)

    if (fzero<0.0) then
        xdn = ax
        ydn = fzero
        xup = bx
        yup = y2
    else
        xup = ax
        yup = fzero
        xdn = bx
        ydn = y2
    end if

    ! main loop:
    do i = 1, maxiter

        xm = bisect(xup,xdn)
        ym = function_to_solve(xm,z,lmoninv,x1,x0,prandtl,ustar)
        if (solution(xm,ym,xzero,fzero)) return ! Convergence

        d = (xup - xdn) / 2.0
        a = (yup + ydn - 2.0*ym)/(2.0*d**2)
        b = (yup - ydn)/(2.0*d)

        xzero = xm - 2.0*ym / (b * (1.0 + sqrt(1.0 - 4.0*a*ym/b**2)))
        fzero = function_to_solve(xzero,z,lmoninv,x1,x0,prandtl,ustar)
        if (solution(xzero,fzero,xzero,fzero)) return ! Convergence

        if (fzero>0.0) then
            yup = fzero
            xup = xzero
            if (ym<0.0) then
                ydn = ym
                xdn = xm
            end if
        else
            ydn = fzero
            xdn = xzero
            if (ym>0.0) then
                yup = ym
                xup = xm
            end if
        end if

        if (converged(xdn,xup) .or. i==maxiter) then
            call choose_best(xdn,xup,ydn,yup,xzero,fzero)
            if (i==maxiter) iflag = -2 ! maximum number of iterations
            return
        end if

    end do
    return
    end subroutine bisect_direct_quadratic_regula_falsi


!    subroutine bisection(me,ax,bx,fax,fbx,xzero,fzero,iflag)
!
!    implicit none
!
!    class(bisection_solver),intent(inout) :: me
!    real(wp),intent(in)    :: ax      !! left endpoint of initial interval
!    real(wp),intent(in)    :: bx      !! right endpoint of initial interval
!    real(wp),intent(in)    :: fax     !! `f(ax)`
!    real(wp),intent(in)    :: fbx     !! `f(ax)`
!    real(wp),intent(out)   :: xzero   !! abscissa approximating a zero of `f` in the interval `ax`,`bx`
!    real(wp),intent(out)   :: fzero   !! value of `f` at the root (`f(xzero)`)
!    integer,intent(out)    :: iflag   !! status flag (`0`=root found, `-2`=max iterations reached)
!
!    real(wp) :: x1,x2,x3,f1,f2,f3
!    integer :: i !! iteration counter
!    logical :: root_found !! convergence in x
!
!    ! initialize:
!    iflag = 0
!    x1    = ax
!    x2    = bx
!    f1    = fax
!    f2    = fbx
!
!    ! main loop
!    do i=1,me%maxiter
!
!        ! bisection of the inclusion interval:
!        !  x1------x3------x2
!        x3 = bisect(x1,x2)
!
!        ! calculate the new function value:
!        f3 = me%f(x3)
!        if (me%solution(x3,f3,xzero,fzero)) return
!
!        ! determine new inclusion interval:
!        if (f2*f3<0.0_wp) then
!            ! root lies between x2 and x3
!            x1 = x3
!            x2 = x2
!            f1 = f3
!            f2 = f2
!        else
!            ! root lies between x1 and x3
!            x2 = x3
!            f2 = f3
!        end if
!
!        ! check for convergence:
!        root_found = me%converged(x1,x2)
!        if (root_found .or. i==me%maxiter) then
!            call choose_best(x1,x2,f1,f2,xzero,fzero)
!            if (.not. root_found) iflag = -2  ! max iterations reached
!            exit
!        end if
!
!    end do
!
!    end subroutine bisection













    subroutine choose_best(x1,x2,f1,f2,xbest,fbest)

    implicit none

    real,intent(in) :: x1,x2
    real,intent(in) :: f1,f2
    real,intent(out) :: xbest
    real,intent(out) :: fbest

    if (abs(f1)<abs(f2)) then
        xbest = x1
        fbest = f1
    else
        xbest = x2
        fbest = f2
    end if

    end subroutine choose_best

!*****************************************************************************************
    ! Logical function whether the solution has been identified
    logical function solution(x,f,xzero,fzero)

    implicit none
    real,intent(in) :: x
    real,intent(in) :: f
    real,intent(inout) :: xzero
    real,intent(inout) :: fzero
    real, parameter :: ftol = epsilon(1.0) * 10    !1.0e-15_wp
    
    
    if (abs(f) <= ftol) then
        xzero = x
        fzero = f
        solution = .true.
    else
        solution = .false.
    end if

    end function solution
  
    !  Bisection step.

    function bisect(x1,x2) result(x3)

    implicit none

    real,intent(in) :: x1,x2
    real :: x3 !! point half way between x1 and x2

    x3 = (x1 + x2) / 2.0

    end function bisect 

!>
!  Determines convergence in x based on if the reltol or abstol is satisfied.

    function converged(a,b)

    implicit none


    real,intent(in) :: a !! old value
    real,intent(in) :: b !! new value
    logical :: converged
    real :: d
    real,parameter :: rtol = epsilon(1.0) * 100   !1.0e-13_wp
    real,parameter :: atol = epsilon(1.0) * 1     !1.0e-16_wp
    ! original way:
    ! converged = (abs(b-a) <= abs(b)*me%rtol + me%atol) exit

    d = abs(b-a)

    if (d <= atol) then
        ! absolute
        converged = .true.
    else
        ! relative
        if (a /= 0.0) then
            converged = d / abs(a) <= rtol
        else
            converged = .false.
        end if
    end if

    end function converged



   real function func_z0(z0,z,lmoninv,x1,x0,prandtl,ustar) result(f)
    
      use surface_layer, only : stability_function_momentum
      use phys_consts, only : vkc
   !! function to identify the equlibrium roughness length of 
   !! the aggregate wind speed.

      real, intent(in) :: z0,z,lmoninv,x1,x0,prandtl,ustar
      real             :: psi1, psi2
     
      psi1 = stability_function_momentum(z*lmoninv,"abdella1996")
      psi2 = stability_function_momentum(z0*lmoninv,"abdella1996")
      f = ustar * prandtl * ( log (z/z0) - psi1 + psi2 ) - vkc * (x1-x0)
   end function func_z0
   
   real function func_zh(zh,z,lmoninv,x1,x0,prandtl,ustar) result(f)
    
      use surface_layer, only : stability_function_heat
      use phys_consts, only : vkc
   !! function to identify the equlibrium roughness length of 
   !! the aggregate wind speed.

      real, intent(in) :: zh,z,lmoninv,x1,x0,prandtl,ustar
      real             :: psi1, psi2
     
      psi1 = stability_function_heat(z*lmoninv,"abdella1996")
      psi2 = stability_function_heat(zh*lmoninv,"abdella1996")
      f = ustar * prandtl * ( log (z/zh) - psi1 + psi2 ) - vkc * (x1-x0)
   end function func_zh


   end module pbl_diag_mod
   