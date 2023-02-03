!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine implvd7 (a,b,c, cl,x,xg, il1,il2,ilg,ilev,todt, &
                    tend,delsig,raus,work,vint)

  !     * calculate tendencies due to vertical diffusion in hybrid model.
  !     * the scheme is implicit backward.
  !     * a,b,c are respectively the lower, main and upper diag.

  implicit none
  integer :: i
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilev  !< Number of vertical levels \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer :: l
  real, intent(in) :: todt

  real, intent(in), dimension(ilg,ilev) :: a !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: b !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: c !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: x !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: work !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: cl !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: xg !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: vint !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: tend !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: delsig !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: raus !< Variable description\f$[units]\f$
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
  !-----------------------------------------------------------------------
  !     * get x+ (in array tend) from x-. save x(i,ilev) in vint(i).

  do i = il1,il2
    vint(i)   = x(i,ilev)
    x(i,ilev) = x(i,ilev) + todt * cl(i) * xg(i)
  end do ! loop 100

  call vrossr(tend, a,b,c,x,work,ilg,il1,il2,ilev)

  do i = il1,il2
    x(i,ilev) = vint(i)
  end do ! loop 150

  !     * get tendency from x- and x+.

  do l = 1,ilev
    do i = il1,il2
      tend(i,l) = (tend(i,l) - x(i,l)) * (1./todt)
    end do
  end do ! loop 200

  !     * calculate vertical integral vint.

  do i = il1,il2
    vint(i) = 0.
  end do ! loop 300

  do l = 1,ilev
    do i = il1,il2
      vint(i) = vint(i) + tend(i,l) * delsig(i,l)
    end do
  end do ! loop 400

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
!! Changes made before git 2018 and git version control can be found \ref implvd7_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file 
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!! 
!!<table> 
!!<caption id="implvd7_change_log">Changelog for implvd7</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>			<th>User</th>				<th><b>Comments</b></th>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Dec. 07/1989</td>		<td>D. Verseghy</td>			<td>Same as previous version implvd6 except for removal of update of surface fluxes.			</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>
