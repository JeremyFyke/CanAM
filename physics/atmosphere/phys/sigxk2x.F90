!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine sigxk2x(shtxkj,shxkj, shj,shtj, nk,nk1,ilg,il1,il2,rgocp)
  !
  !     * define sigma**(rgas/cpres) at layers centres and tops.
  !
  implicit none
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: nk
  integer, intent(in) :: nk1
  real, intent(in) :: rgocp  !< Ideal gas constant divided by heat capacity for dry air \f$[unitless]\f$

  real, intent(inout), dimension(ilg,nk) :: shtxkj !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,nk) :: shxkj !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,nk1) :: shtj   !< Eta-level for top of thermodynamic layer, plus eta-level for surface (base of lowest layer) \f$[unitless]\f$
  real, intent(in), dimension(ilg,nk) :: shj   !< Eta-level for mid-point of thermodynamic layer \f$[unitless]\f$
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
  integer :: k
  !-----------------------------------------------------------------------
  do  k = 1,nk
    do i = il1,il2
      shxkj (i,k) = shj (i,k) ** rgocp
      shtxkj(i,k) = shtj(i,k) ** rgocp
    end do ! loop 100
  end do ! loop 500

  return
  !-----------------------------------------------------------------------
end subroutine sigxk2x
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
!! Changes made before git 2018 and git version control can be found \ref sigxk2x_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file 
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!! 
!!<table> 
!!<caption id="sigxk2x_change_log">Changelog for sigxk2x</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>			<th>User</th>				<th><b>Comments</b></th>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jun. 10/2003</td>		<td>M. Lazare</td>			<td>Change 1,lon to il1,il2 (passed in).								</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jul. 15/1988</td>		<td>M. Lazare</td>			<td>Previous version sigxk2.										</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>
