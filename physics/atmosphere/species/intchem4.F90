!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine intchem4(dmsorow, dmsorol, edmsrow, edmsrol, &
                    suz0row, suz0rol, pdsfrow, pdsfrol, &
                    ohrow,   ohrol,   h2o2row, h2o2rol, &
                    o3row,   o3rol,   no3row,  no3rol,  &
                    hno3row, hno3rol, nh3row,  nh3rol,  &
                    nh4row,  nh4rol,                    &
                    il1, il2, ilg, levox, stepsm)
  !
  !     * xxrow  = chemistry field    for previous timestep.
  !     * xxrol  = chemistry field    at next physics time.
  !
  !     * stepsm = Number of timesteps from current step to date of target field.
  !
  implicit none
  real, intent(in) :: stepsm  !< Number of timesteps from current step to date of target field \f$[unitless]\f$
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: levox      !< Number of vertical layers for oxidant input data \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  !
  !     * surface emissions/concentrations.
  !
  real, intent(inout), dimension(ilg) :: dmsorow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: dmsorol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: edmsrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: edmsrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: suz0row !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: suz0rol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: pdsfrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: pdsfrol !< Variable description\f$[units]\f$
  !
  !     * multi-level species.
  !
  real, intent(inout), dimension(ilg,levox) :: ohrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,levox) :: ohrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,levox) :: h2o2row !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,levox) :: h2o2rol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,levox) :: o3row !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,levox) :: o3rol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,levox) :: no3row !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,levox) :: no3rol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,levox) :: hno3row !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,levox) :: hno3rol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,levox) :: nh3row !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,levox) :: nh3rol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,levox) :: nh4row !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,levox) :: nh4rol !< Variable description\f$[units]\f$
  !
  integer :: i
  integer :: l
  !
  !     * general interpolation.
  !
  do i = il1,il2
    dmsorow(i)  = ((stepsm - 1.) * dmsorow(i) + dmsorol(i)) / stepsm
    edmsrow(i)  = ((stepsm - 1.) * edmsrow(i) + edmsrol(i)) / stepsm
    suz0row(i)  = ((stepsm - 1.) * suz0row(i) + suz0rol(i)) / stepsm
    pdsfrow(i)  = ((stepsm - 1.) * pdsfrow(i) + pdsfrol(i)) / stepsm
  end do ! loop 210
  !
  do l = 1,levox
    do i = il1,il2
      ohrow  (i,l) = ((stepsm - 1.) * ohrow  (i,l) + ohrol  (i,l)) /stepsm
      h2o2row(i,l) = ((stepsm - 1.) * h2o2row(i,l) + h2o2rol(i,l)) /stepsm
      o3row  (i,l) = ((stepsm - 1.) * o3row  (i,l) + o3rol  (i,l)) /stepsm
      no3row (i,l) = ((stepsm - 1.) * no3row (i,l) + no3rol (i,l)) /stepsm
      hno3row(i,l) = ((stepsm - 1.) * hno3row(i,l) + hno3rol(i,l)) /stepsm
      nh3row (i,l) = ((stepsm - 1.) * nh3row (i,l) + nh3rol (i,l)) /stepsm
      nh4row (i,l) = ((stepsm - 1.) * nh4row (i,l) + nh4rol (i,l)) /stepsm
    end do
  end do ! loop 250
  !
  return
end subroutine intchem4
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
!! Changes made before git 2018 and git version control can be found \ref intchem4_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file 
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!! 
!!<table> 
!!<caption id="intchem4_change_log">Changelog for intchem4</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>			<th>User</th>				<th><b>Comments</b></th>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Apr. 25/2012</td>		<td>Y. Peng</td>			<td>New version for gcm16: add suz0,pdsf for new dust scheme.						</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Feb. 07/2009</td>		<td>K. von Salzen</td>			<td>Previous version intchem3 for gcm15h/i: eost removed (now in separate routine intcac).		</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jan. 17/2008</td>		<td>X. Ma <br> M. Lazare</td>		<td>Previous version intchem2 for gcm15g:								<br></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Apr. 23/2004</td>		<td>M. Lazare</td>			<td>Previous version intchem up to gcm15f. 								<br>
!!										    Interpolation of chemistry fields, based on subroutine "getgtio" (for imask=0 case).		</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>
