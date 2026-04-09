!> \file
!> \brief Interpolate temporally the transient emission data.
!!
!! @author Routine author name(s)
!
subroutine inttemi2(pa,ilg,il1,il2,stepsm)
  !
  !     * interpolate transient emission data.
  !
  use agcm_types_mod,   only: phys_arrays_type, phys_options
  !
  implicit none
  type(phys_arrays_type), intent(inout) :: pa
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  real, intent(in) :: stepsm  !< Number of timesteps from current step to date of target field \f$[unitless]\f$
  !
  integer :: i
  !
  !     * general interpolation.
  !
  
  do i = il1,il2
    pa%bairrow(i) = ((stepsm - 1.0) * pa%bairrow(i) + pa%bairrol(i)) / stepsm
    pa%bshirow(i) = ((stepsm - 1.0) * pa%bshirow(i) + pa%bshirol(i)) / stepsm
    pa%bstkrow(i) = ((stepsm - 1.0) * pa%bstkrow(i) + pa%bstkrol(i)) / stepsm
    pa%bfirrow(i) = ((stepsm - 1.0) * pa%bfirrow(i) + pa%bfirrol(i)) / stepsm
    pa%oairrow(i) = ((stepsm - 1.0) * pa%oairrow(i) + pa%oairrol(i)) / stepsm
    pa%oshirow(i) = ((stepsm - 1.0) * pa%oshirow(i) + pa%oshirol(i)) / stepsm
    pa%ostkrow(i) = ((stepsm - 1.0) * pa%ostkrow(i) + pa%ostkrol(i)) / stepsm
    pa%ofirrow(i) = ((stepsm - 1.0) * pa%ofirrow(i) + pa%ofirrol(i)) / stepsm
    pa%sairrow(i) = ((stepsm - 1.0) * pa%sairrow(i) + pa%sairrol(i)) / stepsm
    pa%sshirow(i) = ((stepsm - 1.0) * pa%sshirow(i) + pa%sshirol(i)) / stepsm
    pa%sstkrow(i) = ((stepsm - 1.0) * pa%sstkrow(i) + pa%sstkrol(i)) / stepsm
    pa%sfirrow(i) = ((stepsm - 1.0) * pa%sfirrow(i) + pa%sfirrol(i)) / stepsm
    if ( phys_options%prognostic_ch4==1) then
      pa%cairrow(i) = ((stepsm - 1.0) * pa%cairrow(i) + pa%cairrol(i)) / stepsm
      pa%cshirow(i) = ((stepsm - 1.0) * pa%cshirow(i) + pa%cshirol(i)) / stepsm
      pa%cstkrow(i) = ((stepsm - 1.0) * pa%cstkrow(i) + pa%cstkrol(i)) / stepsm
      pa%cfirrow(i) = ((stepsm - 1.0) * pa%cfirrow(i) + pa%cfirrol(i)) / stepsm
    end if
    if (phys_options%switch_new_lltrans) then
      pa%bsffrow(i) = ((stepsm - 1.0) * pa%bsffrow(i) + pa%bsffrol(i)) / stepsm
      pa%bsavrow(i) = ((stepsm - 1.0) * pa%bsavrow(i) + pa%bsavrol(i)) / stepsm      
      pa%babbrow(i) = ((stepsm - 1.0) * pa%babbrow(i) + pa%babbrol(i)) / stepsm
      pa%osffrow(i) = ((stepsm - 1.0) * pa%osffrow(i) + pa%osffrol(i)) / stepsm
      pa%osavrow(i) = ((stepsm - 1.0) * pa%osavrow(i) + pa%osavrol(i)) / stepsm      
      pa%oabbrow(i) = ((stepsm - 1.0) * pa%oabbrow(i) + pa%oabbrol(i)) / stepsm
      pa%ssffrow(i) = ((stepsm - 1.0) * pa%ssffrow(i) + pa%ssffrol(i)) / stepsm
      pa%ssavrow(i) = ((stepsm - 1.0) * pa%ssavrow(i) + pa%ssavrol(i)) / stepsm      
      pa%sabbrow(i) = ((stepsm - 1.0) * pa%sabbrow(i) + pa%sabbrol(i)) / stepsm
      if ( phys_options%prognostic_ch4==1) then
        pa%csffrow(i) = ((stepsm - 1.0) * pa%csffrow(i) + pa%csffrol(i)) / stepsm
        pa%csavrow(i) = ((stepsm - 1.0) * pa%csavrow(i) + pa%csavrol(i)) / stepsm      
        pa%cabbrow(i) = ((stepsm - 1.0) * pa%cabbrow(i) + pa%cabbrol(i)) / stepsm
        pa%cterrow(i) = ((stepsm - 1.0) * pa%cterrow(i) + pa%cterrol(i)) / stepsm
        pa%cothrow(i) = ((stepsm - 1.0) * pa%cothrow(i) + pa%cothrol(i)) / stepsm
        pa%csuprow(i) = ((stepsm - 1.0) * pa%csuprow(i) + pa%csuprol(i)) / stepsm
      end if
    else
      pa%bsfcrow(i) = ((stepsm - 1.0) * pa%bsfcrow(i) + pa%bsfcrol(i)) / stepsm
      pa%bbiorow(i) = ((stepsm - 1.0) * pa%bbiorow(i) + pa%bbiorol(i)) / stepsm
      pa%osfcrow(i) = ((stepsm - 1.0) * pa%osfcrow(i) + pa%osfcrol(i)) / stepsm
      pa%obiorow(i) = ((stepsm - 1.0) * pa%obiorow(i) + pa%obiorol(i)) / stepsm
      pa%ssfcrow(i) = ((stepsm - 1.0) * pa%ssfcrow(i) + pa%ssfcrol(i)) / stepsm
      pa%sbiorow(i) = ((stepsm - 1.0) * pa%sbiorow(i) + pa%sbiorol(i)) / stepsm
      if ( phys_options%prognostic_ch4==1 ) then
        pa%csfcrow(i) = ((stepsm - 1.0) * pa%csfcrow(i) + pa%csfcrol(i)) / stepsm
        pa%cbiorow(i) = ((stepsm - 1.0) * pa%cbiorow(i) + pa%cbiorol(i)) / stepsm
      end if
    end if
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
