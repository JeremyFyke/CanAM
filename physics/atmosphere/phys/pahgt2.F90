!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine pahgt2(pf, ph, zf, zh, throw, tfrow, shj, shtj, pressg, &
                  ilg, ilev, il1, il2, ilevp1)
  use phys_consts, only : grav, rgas
  implicit none
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilev  !< Number of vertical levels \f$[unitless]\f$
  integer, intent(in) :: ilevp1  !< Number of vertical levels plus 1 \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  !
  real, intent(out), dimension(ilg,ilev)   :: pf !< pressure at grid cell interfaces \f$[hPa]\f$
  real, intent(in),  dimension(ilg,ilev)   :: ph !< pressure field \f$[hPa]\f$
  real, intent(out), dimension(ilg,ilev)   :: zf !< height above ground at grid cell interfaces \f$[m]\f$
  real, intent(out), dimension(ilg,ilev)   :: zh !< height or altitude above ground \f$[m]\f$
  real, intent(in),  dimension(ilg,ilev)   :: throw   !< Physics internal field for temperature, including moon layer at atmospheric model top \f$[K]\f$
  real, intent(in),  dimension(ilg,ilevp1) :: tfrow !< Variable description\f$[units]\f$
  real, intent(in),  dimension(ilg,ilevp1) :: shtj   !< Eta-level for top of thermodynamic layer, plus eta-level for surface (base of lowest layer) \f$[unitless]\f$
  real, intent(in),  dimension(ilg,ilev)   :: shj   !< Eta-level for mid-point of thermodynamic layer \f$[unitless]\f$
  real, intent(in),  dimension(ilg)        :: pressg   !< Surface pressure \f$[mb]\f$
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
  !
  integer :: i
  integer :: ilevm
  integer :: l
  real :: rog
  real, dimension(ilg,ilev-1) :: term1
  real, dimension(ilg,ilev-1) :: term2
  !
  !---------------------------------------------------------------------
  !     * calculate height and pressure.
  !
  do l = 1,ilev
    pf(il1:il2,l) = shtj(il1:il2,l + 1) * pressg(il1:il2)
  end do
  rog = rgas/grav
  ilevm = ilev - 1
  zf(il1:il2,ilev) = 0.
  do l = 1,ilevm
    term1(il1:il2, l) = pf(il1:il2,l + 1)/pf(il1:il2,l)
  end do
  do l = 1,ilevm
    do i = il1, il2
      term2(i,l) = log(term1(i,l))
    end do
  end do
  do l = ilevm,1, - 1
    zf(il1:il2,l) = zf(il1:il2,l + 1) + rog * throw(il1:il2,l + 1) * term2(il1:il2,l)
  end do
  do l = 1,ilevm
    term1(il1:il2,l) = ph(il1:il2,l + 1)/ph(il1:il2,l)
  end do
  do l = 1,ilevm
    do i = il1,il2
      term2(i,l) = log(term1(i,l))
    end do
  end do
  zh(il1:il2,ilev) = rog * tfrow(il1:il2,ilev + 1) &
                  * log(pressg(il1:il2)/ph(il1:il2,ilev))
  do l = ilevm,1, - 1
    zh(il1:il2,l) = zh(il1:il2,l + 1) + rog * tfrow(il1:il2,l + 1) * term2(il1:il2,l)
  end do
  !
  return
end subroutine pahgt2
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
!! Changes made before git 2018 and git version control can be found \ref pahgt2_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file 
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!! 
!!<table> 
!!<caption id="pahgt2_change_log">Changelog for pahgt2</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>			<th>User</th>				<th><b>Comments</b></th>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>May. 24/2017</td>		<td>M. Lazare</td>			<td>For conversion to new xc40:										<br>
!!									    <ul><li>Replace ibm intrinsics by generic for portability.							</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jun. 03,2013</td>		<td>Knut Von Salzen</td>		<td>New version for gcm17+ which also calculates mid-layer information (ph,zh).				</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jul. 27,2009</td>		<td>Knut Von Salzen</td>		<td>Previous version pahgt2 for gcm15h+ for calculation of pressure and height at model levels.		</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>
