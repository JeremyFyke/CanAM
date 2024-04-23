!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine tqgcal (tsg,qsg,tsh,qsh,sg,sh, &
                   ilev,ilg,is,if)
  !
  !     * set temperature and moisture arrays for physics on momentum levels.
  !     * for hybrid version of model.
  !     * sgb are momentum layer interfaces,
  !     * sg  are momentum mid layer positions.
  !     * sh  are thermodynamics mid layer positions.
  !
  implicit none
  !
  !     * control parameters.
  !
  integer, intent(in) :: is !< Variable description\f$[units]\f$
  integer, intent(in) :: if !< Variable description\f$[units]\f$
  integer, intent(in) :: ilg   !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: ilev   !< Number of vertical levels \f$[unitless]\f$
  integer :: i !< Variable description\f$[units]\f$
  integer :: l !< Variable description\f$[units]\f$
  !
  !     * output.
  !
  real, intent(inout), dimension(ilg,ilev) :: tsg !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: qsg !< Variable description\f$[units]\f$
  !
  !     * input.
  !
  real, intent(in), dimension(ilg,ilev) :: tsh !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: qsh !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: sg !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: sh !< Variable description\f$[units]\f$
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
  do i = is,if
    tsg(i,1) = tsh(i,1)
    qsg(i,1) = qsh(i,1)
  end do
  !
  do l = 2,ilev
    do i = is,if
      tsg(i,l)   = (tsh(i,l - 1) * log(sh(i  ,l)/sg(i  ,l)) &
                   + tsh(i,l) * log(sg(i  ,l)/sh(i,l - 1))) &
                   /log(sh(i  ,l)/sh(i,l - 1))
      !
      qsg(i,l)   = (qsh(i,l - 1) * log(sh(i  ,l)/sg(i  ,l)) &
                   + qsh(i,l) * log(sg(i  ,l)/sh(i,l - 1))) &
                   /log(sh(i  ,l)/sh(i,l - 1))
    end do
  end do
  !
  return
  !-----------------------------------------------------------------------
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
!! Changes made before git 2018 and git version control can be found \ref tqgcal_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file 
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!! 
!!<table> 
!!<caption id="tqgcal_change_log">Changelog for tqgcal</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>			<th>User</th>				<th><b>Comments</b></th>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jun. 24/2014</td>		<td>M. Lazare</td>			<td>Derived from tgcal2.										</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>
