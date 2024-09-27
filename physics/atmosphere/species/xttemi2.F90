!> \file
!> \brief Determines which levels to put wildfire, aircraft, stack, etc emissions in. 
!!
!! @author Routine author name(s)
!
subroutine xttemi2(pa, xemis, pressg, dshj, zf, zfs, ztmst, zair, &
                   levwf, levair, throw, zh, ph, shj, pltop,      & 
                   il1, il2, ilg, ilev, ntrac, arearow)
  use phys_consts, only : grav
  use agcm_types_mod,   only: phys_arrays_type, phys_options
  use tracers_info_mod, only: ibco, ibcy, ioco, iocy, iso2

  implicit none
  integer, intent(in) :: il1   !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2   !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilg   !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: ilev  !< Number of vertical levels \f$[unitless]\f$
  integer, intent(in) :: levair   !< Number of vertical layers for aircraft emissions input data \f$[unitless]\f$
  integer, intent(in) :: levwf    !< Number of vertical layers for wildfire emissions input data \f$[unitless]\f$
  integer, intent(in) :: ntrac    !< Total number of tracers in atmospheric model \f$[unitless]\f$
  !
  type(phys_arrays_type), intent(inout) :: pa
  !
  real, intent(in) :: ztmst                        !< advection time step \f$[seconds]\f$ 
  real, intent(in), dimension(ilg) :: pressg       !< Surface pressure \f$[Pa]\f$
  real, intent(in), dimension(ilg,ilev)   :: throw !< Physics internal field for temperature \f$[K]\f$
  real, intent(in), dimension(ilg,ilev)   :: dshj  !< Thickness of thermodynamic layers in eta coordinates \f$[unitless]\f$
  real, intent(in), dimension(ilg,ilev)   :: shj   !< Eta-level for mid-point of thermodynamic layer \f$[unitless]\f$
  real, intent(in), dimension(ilg,ilev)   :: ph    !< pressure \f$[hPa]\f$
  real, intent(in), dimension(ilg,ilev)   :: zh    !< height above ground \f$[m]\f$
  real, intent(in), dimension(ilg,ilev)   :: zf    !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev+1) :: zfs   !< Variable description\f$[units]\f$
  real, intent(in), dimension(levair) :: zair      !< Reference heights for aircraft emissions \f$[m]\f$
  real, intent(in), dimension(ilg)    :: arearow   !< grid cell area\f$[km^2]\f$

  !
  real, intent(out), dimension(ilg,ilev,ntrac) :: xemis !< 3D emissions for each tracer \f$[kgC/m^2/sec]\f$
  real, intent(out), dimension(ilg)            :: pltop !< Fire plume top height from cffeps_plume \f$[m]\f$ 


  !==================================================================
  ! physical (adjustable) parameters
  !
  !  related to wildfire emission injection height
  real, dimension(6), parameter :: zwf = [100., 500., 1000., 2000., 3000., 6000.]
  !
  !==================================================================
  !
  real :: dul
  real :: dz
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
  real :: fbco
  real :: fbcy
  real :: foco
  real :: focy
  real :: fso2
  integer, dimension(ilg) :: llow
  integer, dimension(ilg) :: lhgh
  real, dimension(ilg,ntrac) :: x2demiss !< 2d emissions: surface sources
  real, dimension(ilg,ntrac) :: x2demisk !< 2d emissions: stack emissions
  real, dimension(ilg,ntrac) :: x2demisa !< 2d emissions: aviation
  real, dimension(ilg,ntrac) :: x2demisf !< 2d emissions: elevated fires
  real, dimension(ilg,ilev,ntrac) :: zfire ! fire emissions vertical distribution from cffeps_plume
  !
  !-------------------------------------------------------------------
  !     * check dimensions.
  !
  if (levwf  /= 6) call xit("xttemi2", - 1)
  if (levair /= 25) call xit("xttemi2", - 2)
  !
  !==================================================================
  !
  !     * The bulk scheme groups aerosol emissions into 4 categories: 
  !
  !       SURFACE:  anthro + bioburn surface emissions, injected in 1st model layer
  !       STACK:    anthro stack emissions, injected between 100-300m
  !       AVIATION: aviation emissions, injected in 3D according to FAIR
  !       3D FIRES: biomass burning emissions that get injected in 3D 
  !                 according to FBBC (climatological plume heights)
  !
  !      start by grouping the input emission sectors into those 4 categories
  !      in vars x2demiss, x2demisk, x2demisa, x2demisf respectively 
  !      so that we can output these variables
  !
  !      then inject these emissions into the appropriate levels in xemis. 
  !
  !
  !    * As of Aug 2024 we have the option to use prognostic fire emissions
  !      from CLASSIC/CTEM and to calculate fire plume height instead of using FBBC.
  !
  !        * ctem_fire=.true.: use CLASSIC/CTEM fire emissions
  !
  !              - do not include surface biomass burning in "SURFACE" emissions
  !                (thus also requires switch_new_lltrans=.true.)
  !              - replace "3D FIRE" emissions with those from CLASSIC/CTEM, 
  !                which will include both surface-level and elevated emissions
  !                (best done with cffeps_plume=.true. so that the suface-level
  !                emissions actually are emitted at the surface instead of at 
  !                the climatological plume height indicated by FBBC, but can 
  !                technically be run with cffeps_plume=.false. if desired)
  !
  !        * cffeps_plume=.true.: use CFFEPS plume rise algorithm to calcualte
  !          injection height, instead of using climatological plume heights from FBBC
  !
  !              - only impacts the "3D FIRES" emissions
  !              - requires ctem_fire=.true. and thus switch_new_lltrans=.true. 
  !
  !==================================================================

  ! initialize arrays
  
  x2demiss(il1:il2,:) = 0.
  x2demisk(il1:il2,:) = 0.
  x2demisa(il1:il2,:) = 0.
  x2demisf(il1:il2,:) = 0.

  ! BC and OC emissions get divided between hydrophyobic and hydrophilic tracers
  !     ibco/ibcy get 80%/20% of BC emissions
  !     ioco/iocy get 50%/50% of OC emissions
  !     iso2 gets 100% of SO2 emissions
  
  fbco = 0.8
  fbcy = 0.2
  foco = 0.5
  focy = 0.5
  fso2 = 1.0

 !---------------------------------------------------------------------
 !     * surface emissions
 !      = old lltrans sector SFC
 !      = new lltrans sectors ABB + SFF + SHI + SAV
 !     (contains a mix of anthro and biomass burning sources)
 !     If using fire emissions from CLASSIC/CTEM, do not 
 !     include the surface burning component SAV

  ! combine input emission sectors to calcuate surface emissions, 
  ! and distribute amongst tracers

  if (phys_options%switch_new_lltrans) then 

    if (phys_options%ctem_fire) then
      ! If using prognostic fire emissions, do not include prescribed 
      ! surface-level biomass burning in the "surface" emissions category

      x2demiss(il1:il2,ibco) = ( pa%babbrow(il1:il2) & ! anthro biomass burning (BC)
                               + pa%bsffrow(il1:il2) & ! surface fossil fuels (BC)
                               + pa%bshirow(il1:il2) & ! anthro shipping (BC)
                               ) * fbco

      x2demiss(il1:il2,ibcy) = ( pa%babbrow(il1:il2) & ! anthro biomass burning (BC)
                               + pa%bsffrow(il1:il2) & ! surface fossil fuels (BC)
                               + pa%bshirow(il1:il2) & ! anthro shipping (BC)
                               ) * fbcy

      x2demiss(il1:il2,ioco) = ( pa%oabbrow(il1:il2) & ! anthro biomass burning (OC)
                               + pa%osffrow(il1:il2) & ! surface fossil fuels (BC)
                               + pa%oshirow(il1:il2) & ! anthro shipping (OC)
                               ) * foco

      x2demiss(il1:il2,iocy) = ( pa%oabbrow(il1:il2) & ! anthro biomass burning (OC)
                               + pa%osffrow(il1:il2) & ! surface fossil fuels (BC)
                               + pa%oshirow(il1:il2) & ! anthro shipping (OC)
                               ) * focy
    
      x2demiss(il1:il2,iso2) = ( pa%sabbrow(il1:il2) & ! anthro biomass burning (SO2)
                               + pa%ssffrow(il1:il2) & ! surface fossil fuels (BC)
                               + pa%sshirow(il1:il2) & ! anthro shipping (SO2)
                               ) * fso2

    else
      ! If using prescribed fire emissions, do include prescribed 
      ! surface-level biomass burning in the "surface" emissions category

      x2demiss(il1:il2,ibco) = ( pa%babbrow(il1:il2) & ! anthro biomass burning (BC)
                               + pa%bsffrow(il1:il2) & ! surface fossil fuels (BC)
                               + pa%bshirow(il1:il2) & ! anthro shipping (BC)
                               + pa%bsavrow(il1:il2) & ! sava, peat, agri burning (BC)
                               ) * fbco

      x2demiss(il1:il2,ibcy) = ( pa%babbrow(il1:il2) & ! anthro biomass burning (BC)
                               + pa%bsffrow(il1:il2) & ! surface fossil fuels (BC)
                               + pa%bshirow(il1:il2) & ! anthro shipping (BC)
                               + pa%bsavrow(il1:il2) & ! sava, peat, agri burning (BC)
                               ) * fbcy

      x2demiss(il1:il2,ioco) = ( pa%oabbrow(il1:il2) & ! anthro biomass burning (OC)
                               + pa%osffrow(il1:il2) & ! surface fossil fuels (BC)
                               + pa%oshirow(il1:il2) & ! anthro shipping (OC)
                               + pa%osavrow(il1:il2) & ! sava, peat, agri burning (OC)
                               ) * foco

      x2demiss(il1:il2,iocy) = ( pa%oabbrow(il1:il2) & ! anthro biomass burning (OC)
                               + pa%osffrow(il1:il2) & ! surface fossil fuels (BC)
                               + pa%oshirow(il1:il2) & ! anthro shipping (OC)
                               + pa%osavrow(il1:il2) & ! sava, peat, agri burning (OC)
                               ) * focy

      x2demiss(il1:il2,iso2) = ( pa%sabbrow(il1:il2) & ! anthro biomass burning (SO2)
                               + pa%ssffrow(il1:il2) & ! surface fossil fuels (BC)
                               + pa%sshirow(il1:il2) & ! anthro shipping (SO2)
                               + pa%ssavrow(il1:il2) & ! sava, peat, agri burning (SO2)
                               ) * fso2
    end if

  else ! old emission sectors
    
    x2demiss(il1:il2,ibco) = pa%bsfcrow(il1:il2) * fbco
    x2demiss(il1:il2,ibcy) = pa%bsfcrow(il1:il2) * fbcy
    x2demiss(il1:il2,ioco) = pa%osfcrow(il1:il2) * foco
    x2demiss(il1:il2,iocy) = pa%osfcrow(il1:il2) * focy
    x2demiss(il1:il2,iso2) = pa%ssfcrow(il1:il2) * fso2

  end if

  ! use x2demiss to update xemis (inject into near-surface layer)
  do n = 1,ntrac
    do il = il1,il2
      fact = ztmst * grav/(dshj(il,ilev) * pressg(il)) ! scale factor to convert units
      xemis(il,ilev,n) = xemis(il,ilev,n) + x2demiss(il,n) * fact
    end do
  end do


!-------------------------------------------------------------------
!     * stack emissions
!     = lltrans sector STK
!     (same for old and new lltrans)

  ! distribute stack emissions amongst tracers
  x2demisk(il1:il2,ibco) = pa%bstkrow(il1:il2) * fbco
  x2demisk(il1:il2,ibcy) = pa%bstkrow(il1:il2) * fbcy
  x2demisk(il1:il2,ioco) = pa%ostkrow(il1:il2) * foco
  x2demisk(il1:il2,iocy) = pa%ostkrow(il1:il2) * focy
  x2demisk(il1:il2,iso2) = pa%sstkrow(il1:il2) * fso2

  ! determine injection height (will be 100-300m)
  zmin = 100.
  zmax = 300.
  dz = zmax - zmin
  llow(il1:il2) = ilev
  lhgh(il1:il2) = ilev
  ! determine possible min/max height in each column 
  do l = ilev,1, - 1
    do il = il1,il2
      if (zf(il,l) <= zmin) llow(il) = l
      if (zf(il,l) <= zmax) lhgh(il) = l
    end do
  end do
  ! calculate weights for injection as a fn of height
  do l = 1,ilev
    do il = il1,il2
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
      ! scale factor to convert units
      fact = ztmst * grav/(dshj(il,l) * pressg(il)) 
      ! use x2demisk to update xemis (distributed b/w llow and lhigh)
      do n = 1,ntrac
        xemis(il,l,n) = xemis(il,l,n) + x2demisk(il,n) * wgt * fact
      end do
    end do
  end do


!-------------------------------------------------------------------
!     * aviation emissions.
!     = lltrans sector AIR
!     (same for old and new lltrans)

  ! distribute aviation emissions amongst tracers
  x2demisa(il1:il2,ibco) = pa%bairrow(il1:il2) * fbco
  x2demisa(il1:il2,ibcy) = pa%bairrow(il1:il2) * fbcy
  x2demisa(il1:il2,ioco) = pa%oairrow(il1:il2) * foco
  x2demisa(il1:il2,iocy) = pa%oairrow(il1:il2) * focy
  x2demisa(il1:il2,iso2) = pa%sairrow(il1:il2) * fso2

  ! determine vertical distribution of emissions
  do k = 1,levair
    ruh = zair(k)
    if (k == 1) then
      rlh = 0.
    else
      rlh = zair(k - 1)
    end if
    dul = ruh - rlh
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
    ! calculate injection weights
    do l = 1,ilev
      do il = il1,il2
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
        ! scale factor to convert units
        fact = ztmst * grav/(dshj(il,l) * pressg(il))
        end if
        ! use x2demisa to update xemis (distributed b/w llow and lhigh)
        do n = 1,ntrac
          xemis(il,l,n) = xemis(il,l,n) + x2demisa(il,n) * pa%fairrow(il,k) * wgt * fact
        end do
      end do
    end do
  end do



!-------------------------------------------------------------------
!     * elevated wild fire emissions
!     = lltrans sector FIR (same for old and new lltrans)
!       OR fire emissions out of CLASSIC/CTEM (if ctem_fire=.true.)
!     (remember that if using prescribed emissions, some biomass burning 
!      emissions are emitted at the surface from the SAV sector)
!     If ctem_fire=.true., also have the option to calculate injection
!     height using CFFEPS plume rise algorithm (if cffeps_plume=.true.)

  ! distribute biomass burning emissions amongst tracers

  if (phys_options%ctem_fire) then 
    if (phys_options%agcm_classic) then 
      ! CLASSIC comes in kgC/m2/sec, which is what xemis expects
      x2demisf(il1:il2,ibco) = pa%embcrow(il1:il2)  * fbco 
      x2demisf(il1:il2,ibcy) = pa%embcrow(il1:il2)  * fbcy  
      x2demisf(il1:il2,ioco) = pa%emocrow(il1:il2)  * foco  
      x2demisf(il1:il2,iocy) = pa%emocrow(il1:il2)  * focy  
      x2demisf(il1:il2,iso2) = pa%emso2row(il1:il2) * fso2  
    else 
      ! CTEM comes in g/m2/day, so convert to kgC/m^2/sec
      x2demisf(il1:il2,ibco) = pa%embcrow(il1:il2)  * fbco / 1000. / 86400. 
      x2demisf(il1:il2,ibcy) = pa%embcrow(il1:il2)  * fbcy / 1000. / 86400. 
      x2demisf(il1:il2,ibco) = pa%emocrow(il1:il2)  * foco / 1000. / 86400. 
      x2demisf(il1:il2,ibcy) = pa%emocrow(il1:il2)  * focy / 1000. / 86400. 
      x2demisf(il1:il2,iso2) = pa%emso2row(il1:il2) * fso2 / 1000. / 86400. 
    end if
  else
    ! prescribed 3D fire emissions from lltrans
    x2demisf(il1:il2,ibco) = pa%bfirrow(il1:il2) * fbco
    x2demisf(il1:il2,ibcy) = pa%bfirrow(il1:il2) * fbcy
    x2demisf(il1:il2,ioco) = pa%ofirrow(il1:il2) * foco
    x2demisf(il1:il2,iocy) = pa%ofirrow(il1:il2) * focy
    x2demisf(il1:il2,iso2) = pa%sfirrow(il1:il2) * fso2
  end if 

  ! determine injection height (from FBBC or CFFEPS plume rise algorithm)
  
  ! injection height from CFFEPS plume rise algorithm
  if (phys_options%cffeps_plume) then
    call plumeheight(x2demisf,pa%fienrow,pa%fabrow,throw,pressg, &
                     il1,il2,ilg,ilev,ntrac,zfire,pltop,zh,ph,shj, &
		     ztmst,arearow)

    !!! DEBUGGING
      do il = il1,il2
        do n = 1,ntrac
         if (n==ibco .and. zfire(il,l,n)>0.) then
	     write(*,*) 'xemis before (sum of all levels)', sum(xemis(il,:,n))
	     write(*,*) 'x2demisf is:', x2demisf(il,n)
	     write(*,*) 'zfire is (sum of all levels):', sum(zfire(il,:,n))
	  end if
	end do
      end do
    !!!
	     	     
    do l = 1,ilev
      do il = il1,il2
        fact = ztmst * grav/(dshj(il,l) * pressg(il)) ! use scale factor to convert units
        do n = 1,ntrac
	  xemis(il,l,n) = xemis(il,l,n) + zfire(il,l,n) * fact
        end do
      end do
    end do

    !!! DEBUGGING
      do il = il1,il2
        do n = 1,ntrac    
          if (n==ibco .and. zfire(il,l,n)>0.) then
	     write(*,*) 'xemis after (sum of all levels)', sum(xemis(il,:,n))
	  end if
	end do
     end do    
   !!! 
     
  ! injection height from FBBC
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
      llow(il1:il2) = ilev
      lhgh(il1:il2) = ilev
      !
      do l = ilev,1, - 1
        do il = il1,il2
          if (zf(il,l) <= rlh)   llow(il) = l
          if (zf(il,l) <= ruh)   lhgh(il) = l
        end do
      end do
      ! calculate weights
      do l = 1,ilev
        do il = il1,il2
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
          ! scale factor to convert units
          fact = ztmst * grav/(dshj(il,l) * pressg(il))
          ! use x2demisa to update xemis (distributed b/w llow and lhigh)
          do n = 1,ntrac
            xemis(il,l,n) = xemis(il,l,n) + x2demisf(il,n) * pa%fbbcrow(il,k) * wgt * fact
          end do
        end do
      end do
    end do
  end if 
  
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
