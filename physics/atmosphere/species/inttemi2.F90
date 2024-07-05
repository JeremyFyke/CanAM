!> \file
!> \brief Interpolate temporally the transient emission data.
!!
!! @author Routine author name(s)
!
subroutine inttemi2(sairrow,sairrol,ssfcrow,ssfcrol,sbiorow, &
                    sbiorol,sshirow,sshirol,sstkrow,sstkrol, &
                    sfirrow,sfirrol,oairrow,oairrol,osfcrow, &
                    osfcrol,obiorow,obiorol,oshirow,oshirol, &
                    ostkrow,ostkrol,ofirrow,ofirrol,bairrow, &
                    bairrol,bsfcrow,bsfcrol,bbiorow,bbiorol, &
                    bshirow,bshirol,bstkrow,bstkrol,bfirrow, &
                    bfirrol,ilg,il1,il2,stepsm)
  !
  !     * interpolate transient emission data.
  !
  implicit none
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  real, intent(in) :: stepsm  !< Number of timesteps from current step to date of target field \f$[unitless]\f$
  !
  real, intent(inout), dimension(ilg) :: sairrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: sairrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: ssfcrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: ssfcrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: sbiorow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: sbiorol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: sshirow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: sshirol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: sstkrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: sstkrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: sfirrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: sfirrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: oairrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: oairrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: osfcrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: osfcrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: obiorow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: obiorol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: oshirow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: oshirol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: ostkrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: ostkrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: ofirrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: ofirrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: bairrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: bairrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: bsfcrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: bsfcrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: bbiorow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: bbiorol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: bshirow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: bshirol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: bstkrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: bstkrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: bfirrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: bfirrol !< Variable description\f$[units]\f$
  !
  integer :: i
  !
  !     * general interpolation.
  !
  do i = il1,il2
    sairrow(i) = ((stepsm - 1.0) * sairrow(i) + sairrol(i)) / stepsm
    ssfcrow(i) = ((stepsm - 1.0) * ssfcrow(i) + ssfcrol(i)) / stepsm
    sbiorow(i) = ((stepsm - 1.0) * sbiorow(i) + sbiorol(i)) / stepsm
    sshirow(i) = ((stepsm - 1.0) * sshirow(i) + sshirol(i)) / stepsm
    sstkrow(i) = ((stepsm - 1.0) * sstkrow(i) + sstkrol(i)) / stepsm
    sfirrow(i) = ((stepsm - 1.0) * sfirrow(i) + sfirrol(i)) / stepsm
    oairrow(i) = ((stepsm - 1.0) * oairrow(i) + oairrol(i)) / stepsm
    osfcrow(i) = ((stepsm - 1.0) * osfcrow(i) + osfcrol(i)) / stepsm
    obiorow(i) = ((stepsm - 1.0) * obiorow(i) + obiorol(i)) / stepsm
    oshirow(i) = ((stepsm - 1.0) * oshirow(i) + oshirol(i)) / stepsm
    ostkrow(i) = ((stepsm - 1.0) * ostkrow(i) + ostkrol(i)) / stepsm
    ofirrow(i) = ((stepsm - 1.0) * ofirrow(i) + ofirrol(i)) / stepsm
    bairrow(i) = ((stepsm - 1.0) * bairrow(i) + bairrol(i)) / stepsm
    bsfcrow(i) = ((stepsm - 1.0) * bsfcrow(i) + bsfcrol(i)) / stepsm
    bbiorow(i) = ((stepsm - 1.0) * bbiorow(i) + bbiorol(i)) / stepsm
    bshirow(i) = ((stepsm - 1.0) * bshirow(i) + bshirol(i)) / stepsm
    bstkrow(i) = ((stepsm - 1.0) * bstkrow(i) + bstkrol(i)) / stepsm
    bfirrow(i) = ((stepsm - 1.0) * bfirrow(i) + bfirrol(i)) / stepsm
  end do
  !
  return
end subroutine inttemi2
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
!! Changes made before git 2018 and git version control can be found \ref inttemi2_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file 
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!! 
!!<table> 
!!<caption id="inttemi2_change_log">Changelog for inttemi2</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>			<th>User</th>				<th><b>Comments</b></th>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jun. 18/2013</td>		<td>K. von Salzen</td>			<td>New version for gcm17+:										<br>
!!									    <ul><li>Add {sbio,sshi,obio,oshi,bbio,bshi}.								</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Apr. 20/2010</td>		<td>K. von Salzen</td>			<td>Previous version inttemi for gcm15i+.								</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>
