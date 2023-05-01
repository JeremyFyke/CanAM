!> module: surface_layer.F90
!> The module contains functions and subroutines to 
!> calculate atmospheric boundary layer state in the
!> surface layer (constant flux layer)
!!
!! @author Carsten Abraham
!

module surface_layer

    use phys_consts, only : pi,     &      !> Pi 
                            vkc,    &      !> van Karman constant \f$[unitless]\f$
                            grav           !> Acceleration due to gravity \f$[m s-1]\f$
    use strings,     only : lowerc         !> routine to convert input strings into lower case characters

    implicit none


    public :: stability_function_momentum
    public :: stability_function_heat

    contains


    real function stability_function_momentum(stability_func_approx, zeta, mag_wind, & 
                                        Ri_b, z0_momentum, z0_heat, z_ref, z_eval, & 
                                        tvirta, tvirtg,crib) &
                                        result(psi_momentum)
        ! This function calculates the corrections to the 
        ! neutral turbulent gradient-momentum fluxes relationships for different atmospheric stabitlities
        implicit none

        real, intent(in), optional      :: zeta              !> height (z) divided by the 
                                                             !> Monin-Obukhov length (L_M)
        real, intent(in), optional      :: mag_wind          !> Magnitude of the wind speed (sqrt(u**2 + v*82))
                                                             !> at the lowest model level which is the top
                                                             !> of the atmospheric surface layer
        real, intent(in), optional      :: Ri_b              !> Bulk Richardson number of the suface layer \f$[]\f$
        real, intent(in), optional      :: z0_momentum       !> surface roughness for momentum \f$[m]\f$
        real, intent(in), optional      :: z0_heat       !> surface roughness for momentum \f$[m]\f$

        real, intent(in), optional      :: z_eval            !> Evaluation height \f$[m]\f$
        real, intent(in), optional      :: z_ref             !> Lowest model level \f$[m]\f$
        !real, intent(in), optional      :: wind_mag
        real, intent(in), optional      :: tvirta
        real, intent(in), optional      :: tvirtg
        real, intent(in), optional      :: crib

        character(*), intent(in)  :: stability_func_approx  !> stability function approximation       
        
        ! --- internal variables
        real :: x

        ! --- parameters Abdella 1996
        real, parameter :: gamma_m = 15.
        real, parameter :: a = 1.0
        real, parameter :: b = 0.667
        real, parameter :: c = 5.0
        real, parameter :: d = 0.35


        real, parameter :: beta = 1.2
        real :: aa 
        real :: aa1
        real :: as1
        real :: as2
        real :: as3 
        real :: xm
        real :: xh 
        real :: bh
        real :: bh1
        real :: bh2 
        real :: zs
        real :: rib0
        real :: rib
        real :: wts
        real :: wspeed
        real :: cpr
        real :: zi 
        real :: olfs
        real :: olfact
        real :: ustar
        real :: tstar
        real :: cdh
        real :: psim0
        real :: psim1
        real :: psih0
        real :: psih1
        real :: olsf
        real :: zl
        real :: zmol
        real :: zhol
        real :: wb
        real :: wstar
        real :: au1
        real, parameter :: Prandtl = 1.0
        real :: ols
        real :: zom
        real :: zoh
        real :: zmln
        real :: zoln

        ! Approximation to the stability functions according to 
        ! Abedalla and McFarlane 1996
        if ( lowerc(trim(stability_func_approx)) .eq. "abdella1996") then 
            if (present(zeta)) then
            ! Calculation of the stable branch
                if ( zeta .ge. 0. ) then     
                    psi_momentum = -1*( a * zeta + b * (zeta - c/d) * exp(-d*zeta) + b*c/d )
                else
                   ! Calculation of the unstable branch
                   x = (1-gamma_m * zeta ) ** 0.25
                   psi_momentum = 2. * log( (1.+x) / 2.) &
                                + log( (1.+x**2.) / 2.) &
                                - 2. * atan(x) + pi/2. 
                end if 
            ! Set the default to neutral conditions in case no input is provided
            else 
            ! If no input is given neutral conditions are assumed
                psi_momentum = 1.
            end if


        ! Approxmation to the stability function accoriding to 
        ! CanESM 5.1 lake module
        
        else if ( lowerc(trim(stability_func_approx)) == "canesm51_lakes" ) then 
            if  (present(zeta)) then 
    
                ! Calculation of the stable branch
                if (zeta < 0 ) then 
                    x = (1. - 16 * zeta ) ** 0.25
                    psi_momentum = 2.0 * log((1.0 + x)/2.0) & 
                                                 + log((1.0 + x**2 )/2.0) &
                                                 - 2.0 * atan(x) + pi/2.0
                else if (zeta >= 0 .and. zeta < 0.5 ) then 
                    psi_momentum = -5.0 * zeta
                else if (zeta >= 0.5 .and. zeta < 10.0 ) then 
                    psi_momentum = (0.5 / zeta**2 ) - (4.25 / zeta) &
                                                  - 7.0 * log(zeta) - 0.852
                else
                    psi_momentum = log(zeta) - 0.76 * zeta - 12.093
                end if 

            else 
            ! Set the default to neutral conditions
                psi_momentum = 1. 
            end if 

            
        ! Approxmation to the stability function according to 
        ! CanESM 5.1 operational version
       
        else if ( lowerc(trim(stability_func_approx)) == "canesm51") then 
            if ( present(Ri_b) .and. present(z0_momentum) .and. present(z0_heat) &
                 .and. present(z_ref) .and. present (z_eval) .and. present(mag_wind) & 
                 .and. present(tvirta) .and. present(tvirtg) .and. present(crib)) then
                
                zom=z0_momentum/z_ref
                zoh=z0_heat/z_ref
         
                aa=9.5285714
                aa1=14.285714
         
                rib=Ri_b
                
                if (rib>=0.0) then
                   zs=max(10.,5.*max(z0_momentum, z0_heat))
                   zs=z_ref*(1.+Ri_b)/(1.+(z_ref/zs)*Ri_b)
                !   zom=zom*z_ref/zs
                !   zoh=zoh*z_ref/zs
                   rib = rib*zs/z_ref
                end if 
               
                zmln=log(zom)
                zoln=log(zoh)
          
                if (rib<0.0) then
                    cpr=max(zoln/zmln,0.74)
                    cpr=min(cpr,1.0)
                    zi=1000.0
                    olsf=beta**3*zi*vkc**2/zmln**3
                    olfact=1.7*(log(1.+zom/zoh))**0.5+0.9
                    olsf=olsf*olfact
                    zl = -crib*tvirta*(mag_wind**2)/grav
                    zmol=zom*zl/olsf
                    zhol=zoh*zl/olsf
                    xm=(1.00-15.0*zmol)**(0.250)
                    xh=(1.00-9.0*zhol)**0.25
                    bh1=-log(-2.41*zmol)+log(((1.+xm)/2.)**2*(1.+xm**2)/2.)
                    bh1=bh1-2.*atan(xm)+atan(1.)*2.
                    bh1=bh1**1.5
                    bh2=-log(-0.25*zhol)+2.*log(((1.00+xh**2)/2.00))
                    bh=vkc**3.*beta**1.5/(bh1*(bh2)**1.5)
                    wb=sqrt(grav*(tvirtg-tvirta)*zi/tvirtg)
                    wstar=bh**(0.333333)*wb
                    rib0=rib
                    wspeed=sqrt(mag_wind**2+(beta*wstar)**2)
                    rib=rib0*mag_wind**2/wspeed**2
                    au1=1.+5.0*(zoln-zmln)*rib*(zoh/zom)**0.25
                    ols=-rib*zmln**2/(cpr*zoln)*(1.0+au1/ &
                    (1.0-rib/(zom*zoh)**0.25))
                    psim1=log(((1.00+(1.00-15.0*ols)**0.250)/2.00)**2* &
                        (1.0+(1.00-15.0*ols)**0.5)/2.0)-2.0*atan( &
                        (1.00-15.0*ols)**0.250)+atan(1.00)*2.00
                    psim0=log(((1.00+(1.00-15.0*ols*zom)**0.250)/2.00)**2 &
                        *(1.0+(1.00-15.0*ols*zom)**0.5)/2.0)-2.0* &
                        atan((1.00-15.0*ols*zom)**0.250)+atan(1.00)*2.0
                    psih1=log(((1.00+(1.00-9.0*ols)**0.50)/2.00)**2)
                    psih0=log(((1.00+(1.00-9.0*ols*zoh)**0.50)/2.00)**2)
    
                    ustar=vkc/(-zmln-psim1+psim0)
                    tstar=vkc/(-zoln-psih1+psih0)
                    cdh=ustar*tstar/Prandtl
                    wts=cdh*wspeed*(tvirtg-tvirta)
                    wstar=(grav*zi/tvirtg*wts)**(0.333333)
    
                    wspeed=sqrt(mag_wind**2+(beta*wstar)**2)
                    rib=rib0*mag_wind**2/wspeed**2
                    au1=1.+5.0*(zoln-zmln)*rib*(zoh/zom)**0.25
                    ols=-rib*zmln**2/(cpr*zoln)*(1.0+au1/ &
                        (1.0-rib/(zom*zoh)**0.25))

                    
                    ols = ols * z_eval/z_ref
                    psi_momentum = log(((1.00+(1.00-15.0*ols)**0.250)/2.00)**2* &
                                   (1.0+(1.00-15.0*ols)**0.5)/2.0)-2.0*atan( &
                                   (1.00-15.0*ols)**0.250)+atan(1.00)*2.00
                    !psim0=log(((1.00+(1.00-15.0*ols*zom(i))**0.250)/2.00)**2 &
                    !    *(1.0+(1.00-15.0*ols*zom(i))**0.5)/2.0)-2.0* &
                    !    atan((1.00-15.0*ols*zom(i))**0.250)+atan(1.00)*2.0
                    !psih1=log(((1.00+(1.00-9.0*ols)**0.50)/2.00)**2)
                    !psih0=log(((1.00+(1.00-9.0*ols*zoh(i))**0.50)/2.00)**2)
    
                else
    
                     wspeed=mag_wind
    
                     as1=10.0*zmln*(zom-1.0)
                     as2=5.00/(2.0-8.53*rib*exp(-3.35*rib)+0.05*rib**2)
                     as2=as2*Prandtl*sqrt(-zmln)/2.
                     as3=27./(8.*Prandtl**2)
         
                     ols=z_eval/z_ref * rib*(zmln**2+as3*as1*(rib**2+as2*rib)) &
                              /(as1*rib-Prandtl*zoln)
        
                     psi_momentum =-0.667*(ols-aa1)*exp(-0.35*ols)-aa-ols
                end if 
            else 
                psi_momentum = 1. 

            end if 
        end if 


        ! Approxmation to the stability function in operational CanESM 5.1 for land
        ! tiles other than lakes.
        ! COMMENT: It is unclear where those approximation exactly come from 
        ! but when Carsten took over boundary layer development it was the standard
        ! Best guess: loosely based on Abedella and Asaffi 2005 for the unstable branch

        

    end function stability_function_momentum


    real function stability_function_heat(stability_func_approx, zeta, mag_wind, & 
                                     Ri_b, z0_momentum, z0_heat, z_ref, z_eval, & 
                                     tvirta, tvirtg,crib) &
                                     result(psi_heat)

        ! This function calculates the corrections to the 
        ! neutral turbulent gradient-heat fuluxes relationship for different stabitlities
        implicit none

        ! Define the form of the stability correction
        character(*), intent(in)  :: stability_func_approx  !> stability function approximation       

        ! Depending on the approximation different inputs need to be defined
        ! In case the inputs are not provided neutral conditions are assumed 
        ! and returned. A warning will be written to standard output. 
        real, intent(in), optional      :: zeta           !> height (z) divided by the
                                                          !> Monin-Obukhov length (L) \f$[]\$
        real, intent(in), optional      :: mag_wind       !> Magnitude of the wind speed (sqrt(u**2 + v*82))
                                                          !> at the lowest model level which is the top
                                                          !> of the atmospheric surface layer
        real, intent(in), optional      :: Ri_b           !> Bulk Richardson number of the suface layer \f$[]\f$
        real, intent(in), optional      :: z0_momentum    !> surface roughness for heat \f$[m]\f$
        real, intent(in), optional      :: z0_heat        !> surface roughness for momentum \f$[m]\f$

        real, intent(in), optional      :: z_eval         !> Evaluation height \f$[m]\f$
        real, intent(in), optional      :: z_ref          !> Lowest model level \f$[m]\f$
        !real, intent(in), optional      :: wind_mag
        real, intent(in), optional      :: tvirta
        real, intent(in), optional      :: tvirtg
        real, intent(in), optional      :: crib


        ! --- internal variables
        real :: x
        !real :: zeta
       
        ! --- parameters
        real, parameter :: gamma_h = 9.
        real, parameter :: a = 1.0
        real, parameter :: b = 0.667
        real, parameter :: c = 5.
        real, parameter :: d = 0.35

        real, parameter :: beta = 1.2
        real :: aa 
        real :: aa1
        real :: as1
        real :: as2
        real :: as3 
        real :: xm
        real :: xh 
        real :: bh
        real :: bh1
        real :: bh2 
        real :: zs
        real :: rib0
        real :: rib
        real :: wts
        real :: wspeed
        real :: cpr
        real :: zi 
        real :: olfs
        real :: olfact
        real :: ustar
        real :: tstar
        real :: cdh
        real :: psim0
        real :: psim1
        real :: psih0
        real :: psih1
        real :: olsf
        real :: zl
        real :: zmol
        real :: zhol
        real :: wb
        real :: wstar
        real :: au1
        real, parameter :: Prandtl = 1.0
        real :: ols
        real :: zom
        real :: zoh
        real :: zmln
        real :: zoln

        ! Approximation to the stability functions according to 
        ! Abedalla and McFarlane 1996
        if ( lowerc(trim(stability_func_approx)) == "abdella1996" .and. present(zeta) ) then
            if (present(zeta)) then 
            ! Calculation of the stable branch
                if ( zeta >= 0. ) then     
                    psi_heat = -1.*(( 1. + 2./3. * a * zeta) ** 1.5 & 
                                             + b * (zeta - c/d) * exp(-d*zeta) + b*c/d - 1.)
                ! Calculation of the unstable branch
                else
                    x = ( 1. - gamma_h * zeta ) ** 0.5
                    psi_heat = 2. * log( (1.+x)/2. )
                end if 
            else
                ! If no input is provided neutral conditions are assumed
                psi_heat = 1.
            end if 
            
        else if ( lowerc(trim(stability_func_approx)) == "canesm51_lakes" .and. present(zeta)) then
            if (present(zeta)) then  
                ! Calculation of the unstable branch
                if (zeta < 0 ) then 
                    x = (1. - 16. * zeta ) ** 0.25
                    psi_heat = 2.0 * log((1.0 + x**2)/2.0)
                ! Calculation of the stable branch
                else if (zeta >= 0 .and. zeta < 0.5 ) then 
                    psi_heat = -5.0 * zeta
                else if (zeta >= 0.5 .and. zeta < 10.0 ) then 
                    psi_heat = (0.5 / zeta**2 ) - (4.25 / zeta) &
                                                   - 7.0 * log(zeta) - 0.852
                else
                    psi_heat = log(zeta) - 0.76 * zeta - 12.093
                end if 
            else
                psi_heat = 1. 
            end if 


        ! Approxmation to the stability function according to 
        ! CanESM 5.1 operational version
        else if ( lowerc(trim(stability_func_approx)) == "canesm51") then 
            if ( present(Ri_b) .and. present(z0_momentum) .and. present(z0_heat) &
                 .and. present(z_ref) .and. present (z_eval) .and. present(mag_wind) & 
                 .and. present(tvirta) .and. present(tvirtg) .and. present(crib)) then
                
                zom=z0_momentum/z_ref
                zoh=z0_heat/z_ref
         
                aa=9.5285714
                aa1=14.285714
         
                rib=Ri_b
                
                if (rib>=0.0) then
                   zs=max(10.,5.*max(z0_momentum, z0_heat))
                   zs=z_ref*(1.+Ri_b)/(1.+(z_ref/zs)*Ri_b)
                !   zom=zom*z_ref/zs
                !   zoh=zoh*z_ref/zs
                   rib = rib*zs/z_ref
                end if 
               
                zmln=log(zom)
                zoln=log(zoh)
          
                if (rib<0.0) then
                    cpr=max(zoln/zmln,0.74)
                    cpr=min(cpr,1.0)
                    zi=1000.0
                    olsf=beta**3*zi*vkc**2/zmln**3
                    olfact=1.7*(log(1.+zom/zoh))**0.5+0.9
                    olsf=olsf*olfact
                    zl = -crib*tvirta*(mag_wind**2)/grav
                    zmol=zom*zl/olsf
                    zhol=zoh*zl/olsf
                    xm=(1.00-15.0*zmol)**(0.250)
                    xh=(1.00-9.0*zhol)**0.25
                    bh1=-log(-2.41*zmol)+log(((1.+xm)/2.)**2*(1.+xm**2)/2.)
                    bh1=bh1-2.*atan(xm)+atan(1.)*2.
                    bh1=bh1**1.5
                    bh2=-log(-0.25*zhol)+2.*log(((1.00+xh**2)/2.00))
                    bh=vkc**3.*beta**1.5/(bh1*(bh2)**1.5)
                    wb=sqrt(grav*(tvirtg-tvirta)*zi/tvirtg)
                    wstar=bh**(0.333333)*wb
                    rib0=rib
                    wspeed=sqrt(mag_wind**2+(beta*wstar)**2)
                    rib=rib0*mag_wind**2/wspeed**2
                    au1=1.+5.0*(zoln-zmln)*rib*(zoh/zom)**0.25
                    ols=-rib*zmln**2/(cpr*zoln)*(1.0+au1/ &
                    (1.0-rib/(zom*zoh)**0.25))
                    psim1=log(((1.00+(1.00-15.0*ols)**0.250)/2.00)**2* &
                        (1.0+(1.00-15.0*ols)**0.5)/2.0)-2.0*atan( &
                        (1.00-15.0*ols)**0.250)+atan(1.00)*2.00
                    psim0=log(((1.00+(1.00-15.0*ols*zom)**0.250)/2.00)**2 &
                        *(1.0+(1.00-15.0*ols*zom)**0.5)/2.0)-2.0* &
                        atan((1.00-15.0*ols*zom)**0.250)+atan(1.00)*2.0
                    psih1=log(((1.00+(1.00-9.0*ols)**0.50)/2.00)**2)
                    psih0=log(((1.00+(1.00-9.0*ols*zoh)**0.50)/2.00)**2)
    
                    ustar=vkc/(-zmln-psim1+psim0)
                    tstar=vkc/(-zoln-psih1+psih0)
                    cdh=ustar*tstar/Prandtl
                    wts=cdh*wspeed*(tvirtg-tvirta)
                    wstar=(grav*zi/tvirtg*wts)**(0.333333)
    
                    wspeed=sqrt(mag_wind**2+(beta*wstar)**2)
                    rib=rib0*mag_wind**2/wspeed**2
                    au1=1.+5.0*(zoln-zmln)*rib*(zoh/zom)**0.25
                    ols=-rib*zmln**2/(cpr*zoln)*(1.0+au1/ &
                        (1.0-rib/(zom*zoh)**0.25))

                    
                    ols = ols * z_eval/z_ref
                    psi_heat = log(((1.00+(1.00-9.0*ols)**0.50)/2.00)**2)
              
                else
    
                     wspeed=mag_wind
    
                     as1=10.0*zmln*(zom-1.0)
                     as2=5.00/(2.0-8.53*rib*exp(-3.35*rib)+0.05*rib**2)
                     as2=as2*Prandtl*sqrt(-zmln)/2.
                     as3=27./(8.*Prandtl**2)
         
                     ols=z_eval/z_ref * rib*(zmln**2+as3*as1*(rib**2+as2*rib)) &
                              /(as1*rib-Prandtl*zoln)
       
                     psi_heat=-(1.0+2.0*ols/3.0)**1.5-0.667*(ols-aa1) &
                                           *exp(-0.35*ols)-aa+1.0                
                end if 
            else 
                psi_heat = 1. 

            end if 
        end if 

      
        ! Carsten to implement in the future new stability functions
        ! Approximation to the stabitlity functions according to 
        ! Abdella and Aseffa 2005
        !else if ( trim(stability_func_approx) == "abdella2005" ) then 
        !    if ( zeta >= 0 ) then
        !    else 
        !    end if 

    end function stability_function_heat


end module surface_layer