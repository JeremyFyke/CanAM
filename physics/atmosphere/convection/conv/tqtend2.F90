!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!

subroutine tqtend2(dqdt,dsdt,q,s,qs,qu,su,mc,du,qhat,shat,dp, &
                   mu,md,sd,qd,ql,dqldt,dsr, &
                   dsubcld,mb,jt,mx, &
                   dt,ilev,ilg,il1g,il2g,msg)
 
  use phys_consts, only : cpres
  implicit none
  real, intent(in) :: dt
  integer, intent(in) :: il1g  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2g  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilev  !< Number of vertical levels \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: msg

  real, intent(inout), dimension(ilg,ilev) :: dqdt !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: dsdt !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: dqldt !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: dsr !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: q !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: s !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: qs !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: qu !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: su !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: mc !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: du !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: qhat !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: shat !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: dp !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: mu !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: md !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: sd !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: qd !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: ql !< Variable description\f$[units]\f$

  real, intent(in), dimension(ilg) :: dsubcld !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: mb !< Variable description\f$[units]\f$

  integer, intent(in), dimension(ilg) :: jt !< Variable description\f$[units]\f$
  integer, intent(in), dimension(ilg) :: mx !< Variable description\f$[units]\f$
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


  !     * internal work fields:

  real :: acor1
  real :: acort
  real :: beta
  integer :: il
  integer :: j
  integer :: k
  integer :: l
  real :: qdif
  real :: qtemp
  real :: rnu
  real :: sdif

  real  , dimension(ilg,ilev)  :: facq
  real  , dimension(ilg,ilev)  :: facs
  real  , dimension(ilg,ilev)  :: dsds
  real  , dimension(ilg,ilev)  :: dqdq
  real  , dimension(ilg)       :: rl
  real  , dimension(ilg)       :: acor
  !----------------------------------------------------------------------------
  rnu = 1.
  do k = msg + 1,ilev
    do il = il1g,il2g
      dsdt(il,k) = 0.
      dqdt(il,k) = 0.
      dqldt(il,k) = 0.
      if (k >= jt(il) .and. k < ilev) then
        sdif = 0.
        if (s(il,k) > 0. .or. s(il,k + 1) > 0.) &
            sdif = abs((s(il,k) - s(il,k + 1))/max(s(il,k),s(il,k + 1)))
        if (sdif > 1.e-3) then
          dsds(il,k) =   s(il,k + 1)/(s(il,k) - s(il,k + 1)) &
                       - log(s(il,k)/s(il,k + 1) ) &
                       * (s(il,k + 1)/(s(il,k) - s(il,k + 1)) ) ** 2
        else
          dsds(il,k) = 0.5
        end if
        qdif = 0.
        if (q(il,k) > 0. .or. q(il,k + 1) > 0.) &
            qdif = abs((q(il,k) - q(il,k + 1))/max(q(il,k),q(il,k + 1)))
        if (qdif > 1.e-3) then
          dqdq(il,k) =   q(il,k + 1)/(q(il,k) - q(il,k + 1)) &
                       - log(q(il,k)/q(il,k + 1) ) &
                       * (q(il,k + 1)/(q(il,k) - q(il,k + 1)) ) ** 2
        else
          dqdq(il,k) = 0.5
        end if
        facs(il,k) = 1./(  1. + mc(il,k + 1) * dt * dsr(il,k) &
                     /dp(il,k) * rnu * dsds(il,k) )
        facq(il,k) = 1./(  1. + mc(il,k + 1) * dt * dsr(il,k) &
                     /dp(il,k) * rnu * dqdq(il,k) )
      end if
    end do
  end do ! loop 20
  !
  do j = msg + 1,ilev - 1
    do il = il1g,il2g
      if (j == jt(il) .and. mb(il) > 0.) then
        rl (il) = 2.501e6
        dsdt(il,j) = facs(il,j) * dsr(il,j)/dp(il,j) &
                     * (mu(il,j + 1) * (su(il,j + 1) - shat(il,j + 1) &
                     - rl(il)/cpres * ql(il,j + 1)       ) + &
                     md(il,j + 1) * (sd(il,j + 1) - shat(il,j + 1)) )
        dqdt(il,j) = facq(il,j) * dsr(il,j)/dp(il,j) &
                     * (mu(il,j + 1) * (qu(il,j + 1) - qhat(il,j + 1) &
                     + ql(il,j + 1)                 ) + &
                     md(il,j + 1) * (qd(il,j + 1) - qhat(il,j + 1)) )
      end if
    end do
  end do ! loop 100
  !
  beta = 1.
  do j = msg + 1,ilev
    do il = il1g,il2g
      if (j > jt(il) .and. j < mx(il) .and. mb(il) > 0.) then
        rl (il) = 2.501e6
        shat(il,j) = shat(il,j) + dsdt(il,j - 1) * dt * rnu * dsds(il,j - 1)
        qhat(il,j) = qhat(il,j) + dqdt(il,j - 1) * dt * rnu * dqdq(il,j - 1)
        dsdt(il,j) = facs(il,j) &
                     * dsr(il,j) * ((mc(il,j) * (shat(il,j) - s(il,j)) &
                     + mc(il,j + 1) * (s(il,j) - shat(il,j + 1)))/dp(il,j) &
                     - rl(il)/cpres * du(il,j) * (beta * ql(il,j) + (1 - beta) * ql(il,j + 1))  )
        dqdt(il,j) = facq(il,j) &
                     * dsr(il,j) * ((mc(il,j) * (qhat(il,j) - q(il,j)) &
                     + mc(il,j + 1) * (q(il,j) - qhat(il,j + 1)))/dp(il,j) &
                     + du(il,j) * (qs(il,j) - q(il,j)) &
                     + du(il,j) * (beta * ql(il,j) + (1 - beta) * ql(il,j + 1)) )
      end if
    end do
  end do ! loop 200
  !
  do j = msg + 1,ilev
    do il = il1g,il2g
      if (j == mx(il) .and. mb(il) > 0.) then
        shat(il,j) = shat(il,j) + dsdt(il,j - 1) * dt * rnu * dsds(il,j - 1)
        qhat(il,j) = qhat(il,j) + dqdt(il,j - 1) * dt * rnu * dqdq(il,j - 1)
        dsdt(il,j) = (1./dsubcld(il)) &
                     * (mu(il,j) * (shat(il,j) - su(il,j)) &
                     + md(il,j) * (shat(il,j) - sd(il,j)) )
        dqdt(il,j) = (1./dsubcld(il)) &
                     * (mu(il,j) * (qhat(il,j) - qu(il,j)) &
                     + md(il,j) * (qhat(il,j) - qd(il,j)) )
      end if
    end do
  end do ! loop 300
  !
  !     * rescale tendencies to protect against pathological :: cases where small
  !     * humidity values may be made negative because of undershooting negative
  !     * humidity tendencies. the same scaling must be applied to both humidity
  !     * and temperature tendencies to preserve conservation constraints
  !
  do il = il1g,il2g
    acor (il) = 1.
  end do ! loop 320
  !
  do l = msg + 1,ilev
    do il = il1g,il2g
      qtemp = q(il,l) + dt * dqdt(il,l)
      if (qtemp < 0. ) then
        acort = - q(il,l)/(dqdt(il,l) * dt)
        acor1 = max(min(acor(il),acort),0.)
        acor(il) = (3. - 2. * acor1) * acor1 ** 3
      end if
    end do
  end do ! loop 325
  !
  do l = msg + 1,ilev
    do il = il1g,il2g
      dsdt(il,l) = dsdt(il,l) * acor(il)
      dqdt(il,l) = dqdt(il,l) * acor(il)
    end do
  end do ! loop 330
  !
  return
end subroutine tqtend2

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
!! Changes made before git 2018 and git version control can be found \ref tqtend2_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!!
!!<table>
!!<caption id="tqtend2_change_log">Changelog for tqtend2</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>                   <th>User</th>                      	       <th><b>Comments</b></th>		 					   	</tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>May 03/2018 </td>          <td>N. Mcfarlane</td>              		<td>Added code to prevent statcld crashes.					</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>May 27/2006 </td>          <td>M. Lazare</td>    				<td>New version for gcm15f:							<br>
!!										    <ul><li>Now uses internal work arrays instead of passed workspace.			</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>May 05/2003 </td>          <td>K.von Salzen</td>			    	<td>Previous version tqtend:							<br>
!!										    <ul><li>Correct problems with moisture and energy conservation (i.e. air density).	</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Sept. 21/2001 </td>        <td>K.von Salzen</td>              		<td>Previous version q1q26.							</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>

