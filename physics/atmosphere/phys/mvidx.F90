integer function mvidx(v,n,x)

  !     * given a monotonic vector v of length n and a value x,
  !     * return the index mvidx such that x is between
  !     * v(mvidx) and v(mvidx+1).
  !     *
  !     * v must be monotonic, either increasing of decreasing.
  !     * there is no check on whether or not this vector is
  !     * monotonic.
  !     *
  !     * this function returns 1 or n-1 if x is out of range.
  !     *
  !     * input:
  !     *
  !     *   real    :: v(n) ...monitonic vector (increasing or decreasing)
  !     *   integer :: n    ...size of v
  !     *   real    :: x    ...single real :: value
  !     *
  !     * output:
  !     *
  !     *   v(mvidx) .le/>= x <=/>= v(mvidx+1)
  !
  !-----------------------------------------------------------------------
  implicit none

  integer,  intent(in) :: n !<
  real,  intent(in) :: x !<
  real,  intent(in), dimension(n) :: v !<

  integer :: jl !<
  integer :: jm !<
  integer :: ju !<
  !-----------------------------------------------------------------------

  if (x == v(1)) then
    mvidx = 1
    return
  end if
  if (x == v(n)) then
    mvidx = n - 1
    return
  end if
  jl = 1
  ju = n
  do while (ju - jl > 1)
    jm = (ju + jl)/2
    if ((v(n) > v(1)).eqv.(x > v(jm))) then
      jl = jm
    else
      ju = jm
    end if
  end do
  mvidx = jl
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
!! Changes made before git 2018 and git version control can be found \ref mvidx_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file 
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!! 
!!<table> 
!!<caption id="mvidx_change_log">Changelog for mvidx</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>			<th>User</th>				<th><b>Comments</b></th>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>May. 12/2004</td>		<td>L. Solheim</td>			<td>Initial commit											</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>
