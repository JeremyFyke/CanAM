!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine convec14(th,pressg,del,shj,shtj, &
                    ilev,ilevm,lev,ilg,il1,il2,rgocp)
  !     * performs dry and moist convective adjustments.

  !     **************** index of variables ***********************
  !     *  i    => input arrays.
  !     * i/o   => input/output arrays.
  !     *  w    => work arrays.
  !     * ic    => input data constants.
  !     *  c    => data constants pertaining to subroutine itself.

  !  i  * del      local sigma half-level thickness (i.e. dshj).
  !  c  * dtdscr   asymptotic value for multiple adjustment criteria.
  !  w  * dtf      temperature change caused by a convective adjustment.
  !  w  * dtfmax   maximum mass-weighted dtf in a column.
  !  w  * gam,gac  stability factor and its critical value.
  !  w  * iadj     indicates whether further adjustment required(=1) or not.
  !  w  * icon     holds position of gathered points vs longitude index.
  ! ic  * ilev     number of model levels
  ! ic  * ilevm    ilev-1
  ! ic  * ilg      lon+2 = size of grid slice.
  ! ic  * il1,il2  start and end longitude indices for latitude circle.
  !  w  * iter     number of iterations at each longitude point.
  ! ic  * lev      ilev+1
  !  c  * mad      logical :: switch to indicate whether to multiple adjust.
  !  c  * nups     number of dry unstable points.
  !  w  * p        grid slice of ambient pressure in mbs.
  !  i  * pressg   row of surface pressure in pa.
  ! ic  * rgocp    rgas/cp = "KAPA".
  !  i  * shj      grid slice of local half-level sigma values.
  !  i  * shtj     grid slice of local half-level sigma interface values.
  !  w  * st       stability matrices.
  !  w  * t        gathered grid slice of temperature.
  ! i/o * th       grid slice of temperature.

  !     ***********************************************************
  implicit none
  real :: dtdscr
  integer :: i
  integer :: il
  integer, intent(inout) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(inout) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(inout) :: ilev  !< Number of vertical levels \f$[unitless]\f$
  integer, intent(inout) :: ilevm  !< Number of vertical levels minus 1 \f$[unitless]\f$
  integer, intent(inout) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer :: j
  integer :: jno
  integer :: jyes
  integer :: k
  integer :: l
  integer :: len
  integer :: lengath
  integer, intent(inout) :: lev  !< Number of vertical levels plus 1 \f$[unitless]\f$
  integer :: nups
  real, intent(inout) :: rgocp  !< Ideal gas constant divided by heat capacity for dry air \f$[unitless]\f$
  real :: tt

  !     * i/o fields:

  real  ,  intent(inout), dimension(ilg,ilev) :: th !< Variable description\f$[units]\f$
  real  ,  intent(in),    dimension(ilg,ilev) :: del !< Variable description\f$[units]\f$
  real  ,  intent(in),    dimension(ilg,ilev) :: shj   !< Eta-level for mid-point of thermodynamic layer \f$[unitless]\f$
  real  ,  intent(in),    dimension(ilg,lev)  :: shtj   !< Eta-level for top of thermodynamic layer, plus eta-level for surface (base of lowest layer) \f$[unitless]\f$
  real  ,  intent(in),    dimension(ilg)      :: pressg   !< Surface pressure \f$[Pa]\f$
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

  !     * work fields:

  real  ,  dimension(ilg,ilevm,6) :: st
  real  ,  dimension(ilg,ilev) :: t
  real  ,  dimension(ilg,ilev) :: p
  real  ,  dimension(ilg) :: gac
  real  ,  dimension(ilg) :: gam
  real  ,  dimension(ilg) :: dtf
  real  ,  dimension(ilg) :: dtfmax
  integer, dimension(ilg) :: icon
  integer, dimension(ilg) :: iter
  integer, dimension(ilg) :: iadj

  logical :: mad
  !
  data mad   /.true./
  data dtdscr/0.002 /
  !======================================================================
  !     * calculate row of stability matrices.
  !
  call stawcl4 (st,shtj(1,2),shtj,shj, &
                ilevm,ilev,ilev + 1,il1,il2,ilg,rgocp)
  !
  !     * initialize necessary arrays.
  !
  do il = il1,il2
    icon(il)  = il
    iadj(il)  = 0
    iter(il)  = 0
  end do ! loop 50
  !
  do l = ilev,1, - 1
    do il = il1,il2
      p(il,l)   = shj(il,l) * pressg(il) * 0.01
    end do
  end do ! loop 60
  !
  len     = il2 - il1 + 1
  lengath = len
  !
  !     ****************************************************************
  !     * begin iteration loop *****************************************
  !     ****************************************************************
100 continue
  !
  !     * calculate gathered temperature and specific humidity grid
  !     * slices. do-loop index "K" refers to gathered longitude points
  !     * from now on, while index "IL" refers to scattered out values.
  !     * THE ARRAY "ICON" CONTAINS THE GATHERED POINTS' LOCATIONS.
  !
  do l = 1,ilev
    do k = 1,lengath
      t(k,l) = th(icon(k),l)
    end do
  end do ! loop 110
  !
  !     * update iteration counter array.
  !     * initialize threshold for dry adjustment.
  !
  do k = 1,lengath
    iter(icon(k)) = iter(icon(k)) + 1
    dtfmax(k)     = 0.0
  end do ! loop 120
  !
  !     * convective adjustment "BOOTSTRAPPING" loop.
  !     * index "J" refers to lower level and index "I" to upper level.
  !
  do j = ilev,2, - 1
    i    = j - 1
    !
    !         * first dry adjustment loop which does not care where things
    !         * might get unphysical with est>=p. this includes the
    !         * initialization of certain arrays.
    !
    do k = 1,lengath
      gac(k)     = 0.0
      dtf(k)     = 0.0
      tt         = st(icon(k),i,1) * t(k,i) + st(icon(k),i,2) * t(k,j)
      gam(k)     = tt + st(icon(k),i,3) * (t(k,i) - t(k,j))
      !
      !             * now dry adjust.
      !
      if (gam(k) < gac(k)) then
        dtf(k)    = st(icon(k),i,4) * (gac(k) - gam(k))
        dtfmax(k) = max( dtfmax(k), &
                    abs(dtf(k)) * del(icon(k),j))
        t(k,i)    = t(k,i) + dtf(k) * st(icon(k),i,5)
        t(k,j)    = t(k,j) + dtf(k)
      end if
      !
      !             * update whether gathered longitude point needs further
      !             * adjusting.
      !
      if (dtfmax(k) > dtdscr)    iadj(icon(k)) = 1
    end do ! loop 125
  end do ! loop 200
  !
  !     ****************************************************************
  !     * end of iteration loop ****************************************
  !     ****************************************************************
  !
  !     * gather back temperature.
  !
  do l = 1,ilev
    do k = 1,lengath
      th(icon(k),l) = t(k,l)
    end do
  end do ! loop 230
  !
  if (mad) then
    !
    !         * recalculate gathered indices.
    !
    jyes = 0
    jno  = len + 1
    do il = il1,il2
      if (iadj(il) /= 0) then
        jyes       = jyes + 1
        icon(jyes) = il
      else
        jno        = jno  - 1
        icon(jno)  = il
      end if
    end do ! loop 240
    lengath = jyes
    if (lengath > 0) then
      !
      !             * re-initialize adjustment indicator array and start over.
      !
      do il = il1,il2
        iadj(il) = 0.
      end do ! loop 245
      go to 100
    end if
  end if
  !
  !     * calculate number of wet/dry unstable points in this latitude.
  !
  do il = il1,il2
    if (iter(il) /= 1)                     nups  = nups + 1
  end do ! loop 250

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
!! Changes made before git 2018 and git version control can be found \ref convec14_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file 
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!! 
!!<table> 
!!<caption id="convec14_change_log">Changelog for convec14</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>			<th>User</th>				<th><b>Comments</b></th>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Feb. 25/2008</td>		<td>M. Lazare</td>			<td>Cosmetic bugfix:											<br>
!!										    shtj has proper declaration for number of levels (lev, not ilev).					</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Sep. 11/2006</td>		<td>M. Lazare</td>			<td>New version for gcm15f:										<br>
!!									    <ul><li>Calls new stawcl4 instead of stawcl2.</li><li>Work arrays now local.				</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>May. 01/2006</td>		<td>M. Lazare <br> K. von Salzen</td>	<td>Previous version convec13 for gcm15e:								<br>
!!									    <ul><li>No moisture processes (dry adjustment only), hence all calculations, i/o and work fields 		</br>
!!										    related to moisture removed.									</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Dec. 10/2004</td>		<td>M. Lazare</td>			<td>Previous version convec12 for gcm15d.								</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>
