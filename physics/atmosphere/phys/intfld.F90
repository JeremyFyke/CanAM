!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine intfld(row, rol, il1, il2, ilg, stepsm)
  
  !     * input/output:
  !     * row  = current value array.
  !     * input:
  !     * rol  = target value array (valid at mday).
  !
  !     * il1    = start longitude index.
  !     * il2    = end   longitude index.
  !     * ilg    = dimension of longitude arrays.
  !     * stepsm = Number of timesteps from current step to date of target field.
  !
  implicit none

  integer, intent(in) :: il1
  integer, intent(in) :: il2
  integer, intent(in) :: ilg

  real, intent(inout), dimension(ilg) :: row !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: rol !< Variable description\f$[units]\f$

  real, intent(in) :: stepsm  !< Number of timesteps from current step to date of target field \f$[unitless]\f$

  integer :: i
  !
  !     * general interplation.
  !
  do i=il1,il2
    row  (i)  = ((stepsm-1.) * row  (i) + rol  (i)) / stepsm
  end do ! loop 210
  !
  return
end subroutine intfld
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
!! Changes made before git 2018 and git version control can be found \ref intfld_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file 
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!! 
!!<table> 
!!<caption id="intfld_change_log">Changelog for intfld</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>			<th>User</th>				<th><b>Comments</b></th>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>May. 03/14</td>		<td>M. Lazare</td>			<td>New routine for gcm18+:										<br>
!!									    <ul><li>Based on intgtio2 but no dependance on gcrow (hence "imask" removed also). 				<br>
!!										    Made general for any field by removing references to "gt".						</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Apr. 29/03</td>		<td>M. Lazare</td>			<td>Previous version intgtio2:										<br>
!!										    1,lon -> il1,il2.											</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Oct. 16/97</td>		<td>M. Lazare</td>			<td>Previous version intgtio.										</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>
