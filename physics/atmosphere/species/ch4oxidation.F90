!> \file
!> \brief Compute oxidation of prognostic methane with OH
!!
!! @author Cynthia Whaley and Daniel Garduno Ruiz
!
subroutine ch4oxidation(ntrac,ilg,ilev,il1,il2,pa,xrow,pressg,dshj, &
                        shj,th,zzoh,ztmst)
  !
  !
  use tracers_info_mod,  only: ich4
  use phys_consts, only : grav, rgas
  use agcm_types_mod,  only : phys_arrays_type, phys_options

  implicit none

  type(phys_arrays_type), intent(inout)  :: pa
  integer, intent(in) :: ntrac  !< Total number of tracers in atmospheric model \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilev  !< Number of vertical levels \f$[unitless]\f$
  real, intent(in) :: ztmst
  real, intent(inout), dimension(ilg,ilev,ntrac) :: xrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: th !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: dshj   !< Thickness of thermodynamic layers in eta coordinates \f$[unitless]\f$
  real, intent(in), dimension(ilg,ilev) :: shj   !< Eta-level for mid-point of thermodynamic layer \f$[unitless]\f$
  real, intent(in), dimension(ilg) :: pressg   !< Surface pressure \f$[Pa]\f$
  real, intent(in), dimension(ilg,ilev)  :: zzoh

  ! local variables and internal work arrays

  real :: p1, p2 ! rate constant parameters for CH4 + OH reaction \f$
  real :: k_boltzman ! boltzman constant \f$J/K\f$
  real :: ch4_ox_rate_const ! rate constant for CH4 + OH reaction \f$cm^3/(molecule s)\f$
  real :: ch4_ox_rate ! rate of CH4 + OH reaction \f$molecules/(cm^3 s)\f$
  real :: n_air ! air number density \f$[molecules/cm^3]\f$
  real :: dn_ch4p ! change in CH4 number density \f$[molecules/cm^3]\f$
  real :: df_ch4p ! change in CH4 mass mixing ratio \f$unitless\f$
  real :: ch4toair ! ch4/air molar mass rattio \f$unitless\f$
  real, dimension(ilg) :: oh_surface_ditribution !< surface distribution of OH \f$[no units]\f$

  real,   dimension(ilg,ilev)   :: ph ! peressure in Pa
  real,   dimension(ilg,ilev)   :: dp ! peressure diff in Pa
  integer :: il
  integer :: jk
  integer :: i
  
    ! ch4 flux from other natural sources: oceanic, termites and hydrates (~50Tg CH4/y)
    ! get a normalized surface oh filed using the maximum as the norm. 7.5e6 is the max
    ! OH number density in the predcribed fields (calculated offline to get a global value)
    ! oh_surface_distribution(:) = zzoh(:, ilev) / 7.5e6

    ! Distribute ~50 Tg CH4/y bases on the OH surface distribution
    ! 1.355e-11 was obtained by trial and error to get a global CH4 
    ! flux of ~50Tg CH4/y
    ! pa%ch4one(:) = oh_surface_ditribution(:) *  1.35e-11

    ! Prognostic CH4 oxidation with OH
    ch4toair = 16.04/28.9647
    !* calculate pressure.
    do jk = 1,ilev
      dp(il1:il2,jk) = pressg(il1:il2) * dshj(il1:il2,jk)
      ph(il1:il2,jk) = shj (il1:il2,ilev) * pressg(il1:il2)
    end do
    
    ! parameters for reaction CH4 + OH -> CH3 + H2O from JPL
    p1 = 2.45e-12
    p2 = -1775
    k_boltzman = 1.381e-23 ! J/K
    
    ! calculate reaction rate and update CH4 mixing ratio
    do jk = 1,ilev
      do il = il1,il2
        ! rate constant
        ch4_ox_rate_const = p1 * exp(p2/th(il, jk)) 

        ! calculate air number density from gas law
        n_air = ph(il, jk) / (k_boltzman * th(il, jk))

        ! convert molecules/m^3 to molecules/cm^3 
        n_air = n_air / 1.0e6

        ! calculate reaction rate. 1.0/ch4toair is to convert from
        ! mass to volume mixing ratio
        ch4_ox_rate = 0.85 * ch4_ox_rate_const * &
          xrow(il, jk, ich4) * (1.0/ch4toair) *  n_air * zzoh(il, jk)

        ! change in CH4 number density
        dn_ch4p = ch4_ox_rate * ztmst

        ! change in CH4 mass mixing ratio
        df_ch4p = dn_ch4p * ch4toair / n_air

        ! save loss rate. I calculate the loss rate as lr = df * dP /dt g
        ! where df is the change in mixing ratio due to OH
        pa%ch4poxkgm2s(il, jk) = df_ch4p * dp(il, jk) / (ztmst * grav)

        ! save OH number density
        pa%ohndrow(il, jk) = zzoh(il, jk)

        ! apply CH4 loss from reaction with OH
        if ( df_ch4p > xrow(il, jk, ich4)) then
          xrow(il, jk, ich4) = 0.0
        else
          xrow(il, jk, ich4) = xrow(il, jk, ich4) - df_ch4p
        end if
      end do
    end do

    ! update prognostic CH4 tracer converting from mass to volume mixing ratio
    pa%ch4prow(il1:il2, 1:ilev) = xrow(il1:il2,1:ilev,ich4) * 28.9647/16.04
    pa%ch4prol(il1:il2, 1:ilev) = pa%ch4prow(il1:il2, 1:ilev)

    return
end subroutine ch4oxidation
!> \file
!> This is an example of adding text at the end of the routine.
!! Your detailed description of the routine can be put here, including scientific
!! numerics, and another other important information.
!! Doxygen should be able to translate LaTeX and it is possible to include
!! references using "\cite", for example, \cite vonSalzen2013.
!! Equations can be included as well, as inline equations \f$ F=ma \f$,
!! or in the equation environment \n
!! (NOTE that HTML will not number the equation but it will in LaTeX),
!! \f{equation}{
!!  F_1=ma_1
!! \f}
!!

