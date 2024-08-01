!> \file
!> \brief Determines which levels to put wildfire, aircraft, stack, etc emissions in. 
!!
!! @author Routine author name(s)
!
subroutine xttemi2(xemis, x2demisa, x2demiss, x2demisk, x2demisf, &
                   fbbcrow, fairrow, pressg, dshj, zf, zfs, ztmst, zair, &
                   levwf, levair, il1, il2, ilg, ilev, ntrac, cffeps_plume, &
		   throw,gp,fienrow,fabrow,zh, ph,shj,pltop)

  use phys_consts, only : grav
  implicit none
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilev !< Number of vertical levels \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: levair     !< Number of vertical layers for aircraft emissions input data \f$[unitless]\f$
  integer, intent(in) :: levwf      !< Number of vertical layers for wildfire emissions input data \f$[unitless]\f$
  integer, intent(in) :: ntrac  !< Total number of tracers in atmospheric model \f$[unitless]\f$
  real, intent(in) :: ztmst     !< advective time step for atmospheric model \f$[seconds]\f$
  !
  real, intent(in), dimension(levair) :: zair  !< Reference heights for aircraft emissions \f$[m]\f$
  real, intent(in), dimension(ilg) :: pressg   !< Surface pressure \f$[Pa]\f$
  real, intent(in), dimension(ilg) :: fienrow  !< Fire energy \f$[J]\f$
  real, intent(in), dimension(ilg) :: fabrow   !< Fire area burned \f$[km^2]\f$
  real, intent(in), dimension(ilg,ilev)  :: shj   !< Eta-level for mid-point of thermodynamic layer \f$[unitless]\f$
  real, intent(in), dimension(ilg,ilev)  :: throw !< Physics internal field for temperature \f$[K]\f$
  real, intent(in), dimension(ilg,ilev)  :: dshj   !< Thickness of thermodynamic layers in eta coordinates \f$[unitless]\f$
  real, intent(in), dimension(ilg,ilev)  :: zf !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev)  :: gp !< geopotential height\f$[m^2/s^2]\f$
  real, intent(in), dimension(ilg,ilev)  :: zh !< height above ground \f$[m]\f$
  real, intent(in), dimension(ilg,ilev)  :: ph !< pressure \f$[hPa]\f$
  real, intent(in), dimension(ilg,ilev + 1) :: zfs !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,levwf) :: fbbcrow !< fraction of BB emissions by level (from input file) \f$[unitless]\f$
  real, intent(in), dimension(ilg,levair) :: fairrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntrac) :: x2demisa !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntrac) :: x2demiss !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntrac) :: x2demisk !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ntrac) :: x2demisf !< 2D wildfire emissions\f$[kg/m^2/s]\f$
  real, intent(out), dimension(ilg,ilev,ntrac) :: xemis !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg)      :: pltop	! fire plume top height from cffeps_plume [m] 
  logical, intent(in) :: cffeps_plume !< logical switch to use cffeps fire plume height or not \f$[unitless]\f$
  !==================================================================
  ! physical (adjustable) parameters
  !
  !      integer, dimension(2000) ::  llow,lhgh
  real, dimension(6), parameter :: zwf = [100., 500., 1000., 2000., 3000., 6000.]
  !
  !==================================================================
  !
  real :: dul
  real :: dz
  real :: emitmp
  real :: fact
  integer :: il
  integer :: k
  integer :: l
  integer :: n
  real :: rlh
  real :: ruh
  real :: wgt
  real :: zmax
  real :: zmin
  integer, dimension(ilg) :: llow
  integer, dimension(ilg) :: lhgh
  real, dimension(ilg,ilev,ntrac) :: zfire ! fire emissions vertical distribution from cffeps_plume
  !
  !-------------------------------------------------------------------
  !     * check dimensions.
  !
  if (levwf  /= 6) call xit("xttemi2", - 1)
  if (levair /= 25) call xit("xttemi2", - 2)
  !
  !-------------------------------------------------------------------
  !     * surface emissions. insert 2d emissions into first model layer
  !     * above ground.
  !
  do n = 1,ntrac
    do il = il1,il2
      fact = ztmst * grav/(dshj(il,ilev) * pressg(il))
      xemis(il,ilev,n) = xemis(il,ilev,n) + fact * x2demiss(il,n)
    end do
  end do
  !
  !-------------------------------------------------------------------
  !     * determine layer corresponding to stack emissions (100-300m).
  !
  zmin = 100.
  zmax = 300.
  dz = zmax - zmin
  llow(il1:il2) = ilev
  lhgh(il1:il2) = ilev
  do l = ilev,1, - 1
    do il = il1,il2
      if (zf(il,l) <= zmin) llow(il) = l
      if (zf(il,l) <= zmax) lhgh(il) = l
    end do
  end do
  !
  !     * stack emissions.
  !
  do l = 1,ilev
    do il = il1,il2
      fact = ztmst * grav/(dshj(il,l) * pressg(il))
      if (l == llow(il) .and. l == lhgh(il) ) then
        wgt = 1.
      else if (l == lhgh(il) ) then
        wgt = (zmax - zf(il,l))/dz
      else if (l > lhgh(il) .and. l < llow(il) .and. l > 1) then
        wgt = (zf(il,l - 1) - zf(il,l))/dz
      else if (l == llow(il) .and. l > 1) then
        wgt = (zf(il,l - 1) - zmin)/dz
      else
        wgt = 0.
      end if
      do n = 1,ntrac
        emitmp = x2demisk(il,n)
        xemis(il,l,n) = xemis(il,l,n) + wgt * emitmp * fact
      end do
    end do
  end do
  !
  !-------------------------------------------------------------------
  !     * wild fire emissions.
  !
  ! [CW] Fire vertical distribution either from CFFEPS or ...
  if(cffeps_plume) then
     call plumeheight(x2demisf,fienrow,fabrow,throw,pressg, &
	              il1,il2,ilg,ilev,ntrac,zfire,pltop,zh,ph,shj)	
     do l = 1,ilev
       do il = il1,il2
         do n = 1,ntrac
	   xemis(il,l,n) = xemis(il,l,n) + zfire(il,l,n)
	 end do
       end do
     end do
 
  ! [CW] ... from FBBC from input file
  else
    do k = 1,levwf
      ruh = zwf(k)
      if (k == 1) then
        rlh = 0.
      else
        rlh = zwf(k - 1)
      end if
      dul = ruh - rlh
     !
     !       * determine layer corresponding to emissions.
     !
      llow(il1:il2) = ilev
      lhgh(il1:il2) = ilev
      !
      do l = ilev,1, - 1
        do il = il1,il2
          if (zf(il,l) <= rlh)   llow(il) = l
          if (zf(il,l) <= ruh)   lhgh(il) = l
        end do
      end do
      do l = 1,ilev
        do il = il1,il2
          fact = ztmst * grav/(dshj(il,l) * pressg(il))
          if (l == llow(il) .and. l == lhgh(il) ) then
            wgt = 1.
          else if (l == lhgh(il) ) then
            wgt = ( ruh - zf(il,l) )/dul
          else if (l > lhgh(il) .and. l < llow(il) .and. l > 1) then
            wgt = (zf(il,l - 1) - zf(il,l))/dul
          else if (l == llow(il) .and. l > 1) then
            wgt = ( zf(il,l - 1) - rlh)/dul
          else
            wgt = 0.
          end if
          do n = 1,ntrac
            emitmp = fbbcrow(il,k) * x2demisf(il,n)
            xemis(il,l,n) = xemis(il,l,n) + wgt * emitmp * fact
          end do
        end do
      end do
    end do
  end if 
  !
  !-------------------------------------------------------------------
  !     * aircraft emissions.
  !
  do k = 1,levair
    ruh = zair(k)
    if (k == 1) then
      rlh = 0.
    else
      rlh = zair(k - 1)
    end if
    dul = ruh - rlh
    !
    !       * determine layer corresponding to emissions.
    !
    llow(il1:il2) = ilev
    lhgh(il1:il2) = ilev
    !
    do l = ilev + 1,1, - 1
      do il = il1,il2
        if (zfs(il,l) <= rlh)   llow(il) = l
        if (zfs(il,l) <= ruh)   lhgh(il) = l
      end do
    end do
    do l = 1,ilev
      do il = il1,il2
        fact = ztmst * grav/(dshj(il,l) * pressg(il))
        if (l == llow(il) .and. l == lhgh(il) ) then
          wgt = 1.
        else if (l == lhgh(il) ) then
          wgt = ( ruh - zfs(il,l) )/dul
        else if (l > lhgh(il) .and. l < llow(il) .and. l > 1) then
          wgt = (zfs(il,l - 1) - zfs(il,l))/dul
        else if (l == llow(il) .and. l > 1) then
          wgt = ( zfs(il,l - 1) - rlh)/dul
        else
          wgt = 0.
        end if
        do n = 1,ntrac
          emitmp = fairrow(il,k) * x2demisa(il,n)
          xemis(il,l,n) = xemis(il,l,n) + wgt * emitmp * fact
        end do
      end do
    end do
  end do
  !
  return
end subroutine xttemi2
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
!! Changes made before git 2018 and git version control can be found \ref xttemi2_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file 
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!! 
!!<table> 
!!<caption id="xttemi2_change_log">Changelog for xttemi2</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>			<th>User</th>				<th><b>Comments</b></th>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Apr. 28/2012</td>		<td>K. von Salzen <br> M. Lazare</td>	<td>New version for gcm16:										<br>
!!									    <ul><li>Initialize llow and lhgh to ilev instead of zero, to avoid possible invalid memory references.	</li>
!!										<li>Bugfix for incorrect memory reference:								<br> 
!!										    llow(l)->llow(il).											</li>
!!										<li>Eliminate resetting of llow to ilev if rlh is not positive.						</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Apr. 26/2010</td>		<td>K. von Salzen</td>			<td>Previous version xttemi for gcm15h.									</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>
