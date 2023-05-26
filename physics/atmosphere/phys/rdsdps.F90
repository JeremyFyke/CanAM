!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine rdsdps(snow,zsnow,spcp,rhosno,reff,gcrow, &
                  reff0,delt,zsnmin,zsnmax,ilg,il1,il2,gcmin, &
                  gcmax)
  implicit none

  real, intent(in) :: reff0
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  real, intent(in)  :: delt   !< Timestep for atmospheric model \f$[seconds]\f$
  real, intent(in)  :: zsnmin !< Variable description\f$[units]\f$
  real, intent(in)  :: zsnmax !< Variable description\f$[units]\f$
  real, intent(in)  :: gcmin !< Variable description\f$[units]\f$
  real, intent(in)  :: gcmax !< Variable description\f$[units]\f$
  !
  !     * input/output arrays.
  !
  real, intent(in), dimension(ilg) :: snow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: zsnow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: spcp !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: rhosno !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: reff !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: gcrow !< Variable description\f$[units]\f$
  !==================================================================
  ! physical (adjustable) parameters
  !
  ! define and document here any adjustable parameters.
  ! this should be variable described using the doxygen format above as
  ! well as a description of its minimum/default/maximum.
  !
  ! here is an example,
  !
  ! real :: beta !< This is the adjustable factor for computing liquid cloud effective radius \f$[]\f$
  !           !! It is compute differently when using bulk or PAM aerosols.
  !           !! For bulk aerosols its minimum/default/maximum is (1.0/1.3/1.5).
  !==================================================================
  integer :: i
  real, dimension(ilg) :: taud !< Variable description\f$[units]\f$
  real, parameter :: spcmin = 1.157407407e-8
  real, parameter :: tauinf = 1.e+20
  !------------------------------------------------------------------------------
  do i = il1,il2
    if (gcrow(i) > gcmin .and. gcrow(i) < gcmax) then
      if (snow(i) > 0.) then
        reff(i) = max(reff0,reff(i))
        if (spcp(i) > spcmin) then
          if (zsnow(i) < zsnmax .and. zsnow(i) > zsnmin) then
            taud(i) = (zsnow(i) * rhosno(i))/spcp(i)
            reff(i) = reff0 + (reff(i) - reff0) * exp( - delt/taud(i))
          else if (zsnow(i) > zsnmax) then
            taud(i) = (zsnmax * rhosno(i))/spcp(i)
            reff(i) = reff0 + (reff(i) - reff0) * exp( - delt/taud(i))
          else
            taud(i) = 0.
            reff(i) = 0.
          end if
        else
          taud(i) = tauinf
        end if
      else
        taud(i) = 0.
        reff(i) = 0.
      end if
    end if
  end do ! loop 100

  return
end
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
!! Changes made before git 2018 and git version control can be found \ref rdsdps_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file 
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!! 
!!<table> 
!!<caption id="rdsdps_change_log">Changelog for rdsdps</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>			<th>User</th>				<th><b>Comments</b></th>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>No date</td>		<td>M. Namazi <br> K.Von Salzen</td>		<td>Snow grain due to deposition.									</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>
