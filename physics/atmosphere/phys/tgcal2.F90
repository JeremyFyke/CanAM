!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine tgcal2 (tsg, tsgb, tsh, sg, sgb, sh, ilev, ilg, il1, il2)
  !     * set temperature arrays for physics on momentum levels
  !     * for hybrid version of model.
  !     * sgb are momentum layer interfaces,
  !     * sg  are momentum mid layer positions.
  !     * sh  are thermodynamics mid layer positions.
  !     *
  !     *     momentum            thermodynamics
  !     * mid layer  interface  mid layer   tsh(th)
  !     *
  !     */////////////////////////////////////////////////////////////////
  !     *                      ---------------------
  !     *......sg(1)..........
  !     *                      ...sh(1)......tsh(2)
  !     *-------------- sgb(1)
  !     *                      ---------------------
  !     *......sg(2)..........
  !     *                      ...sh(2)......tsh(3)
  !     *-------------- sgb(2)
  !     *                      ---------------------
  !     *......sg(3)..........
  !     *                      ...sh(3)......tsh(4)
  !     *-------------- sgb(3)
  !     *                      ---------------------
  !     *......sg(4)..........
  !     *                      ...sh(4)......tsh(5)
  !     *-------------- sgb(4)
  !     *                      ---------------------
  !     *......sg(5)..........
  !     *                      ...sh(5)......tsh(6)
  !     *
  !     *////////////// sgb(5)=1. ////////////////////////////////////////

  implicit none
  integer, intent(in) :: il1
  integer, intent(in) :: ilev  !< Number of vertical levels \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: il2

  real, intent(out), dimension(ilg,ilev) :: tsg !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg,ilev) :: tsgb !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: tsh !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: sg !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: sgb !< Variable description\f$[units]\f$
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
  integer :: i
  integer :: l
  !-----------------------------------------------------------------------
  !     * momentum mid layer temperatures.
  !
  do i = il1,il2
    tsg(i,1) = tsh(i,1)
  end do ! loop 400
  !
  do l = 2,ilev
    do i = il1,il2
      tsg(i,l)   = (tsh(i,l-1) * log(sh(i  ,l)/sg(i  ,l)) &
                   + tsh(i,l) * log(sg(i  ,l)/sh(i,l - 1))) &
                   /log(sh(i  ,l)/sh(i,l - 1))
    end do
  end do ! loop 450
  !
  !     * momentum layer interface temperatures.
  !
  do l = 1,ilev - 1
    do i = il1,il2
      tsgb(i,l) = (tsh(i,l) * log(sh (i,l + 1)/sgb(i  ,l)) &
                  + tsh(i,l + 1) * log(sgb(i  ,l)/sh (i  ,l))) &
                  /log(sh (i,l + 1)/sh (i  ,l))
    end do
  end do ! loop 500
  !
  !     * for compatibility with former staggered model...
  !
  do  i = il1,il2
    tsgb(i,ilev) = tsh(i,ilev)
    !
  end do ! loop 550
  return
  !-----------------------------------------------------------------------
end subroutine tgcal2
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
!! Changes made before git 2018 and git version control can be found \ref tgcal2_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file 
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!! 
!!<table> 
!!<caption id="tgcal2_change_log">Changelog for tgcal2</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>			<th>User</th>				<th><b>Comments</b></th>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jul. 15/1988</td>		<td>M. Lazare</td>			<td>Change (nk,i) arrays to proper (i,nk).								</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jan. 29/1988</td>		<td>R. Laprise</td>			<td>Initial commit											</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>
