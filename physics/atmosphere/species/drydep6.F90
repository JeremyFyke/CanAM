!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine drydep6(xrow, flndrow, gtrowl, gtrowi, ph, throw, fact3d, &
                   sicnrow, snorow, zsoi, qrow, hmfnrow, zfor, depb, &
                   dd4, dd6, ddd, dda, ddc, ddb, ddo, dds, ddp,      &
                   lsvchem, lpam, ilg, il1, il2, ilev, ntrac)

  !    This routine calculates the  dry deposition flux.
  !
  !    purpose
  !   ---------
  !    the lower boundary condition for calculating the
  !    turbulent exchange in the boundary layer is
  !    determined by the emission and the dry deposition flux.
  !
  use phys_consts, only : rgas, rgasv, t1s
  use tracers_info_mod, only: iso2, iso4, ibco, ibcy, &
                              ioco, iocy, issa, issc, idua, iduc, itpb

  implicit none
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilev  !< Number of vertical levels \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: ntrac  !< Total number of tracers in atmospheric model \f$[unitless]\f$
  logical, intent(in) :: lpam  !< Switch to use PAM aerosol scheme \f$[unitless]\f$
  logical, intent(in) :: lsvchem  !< Switch to save extra chemistry diagnostics \f$[unitless]\f$

  real, intent(in), dimension(ilg) :: gtrowl !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: gtrowi !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: fact3d   ! scale factor to convert units
  real, intent(in), dimension(ilg,ilev) :: ph     !< Pressure levels\f$[Pa]\f$
  real, intent(in), dimension(ilg,ilev) :: throw   !< Physics internal field for temperature \f$[K]\f$
  real, intent(in), dimension(ilg) :: sicnrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: snorow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: qrow   !< Physics internal field for specific humidity \f$[kg kg^{-1}]\f$
  real, intent(inout), dimension(ilg,ilev,ntrac) :: xrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: flndrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: hmfnrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: zsoi !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: zfor !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: dd4 !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: dd6 !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: ddd !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: dda !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: ddc !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: ddb !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: ddo !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: ddp !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: dds !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: depb !< Variable description\f$[units]\f$
  !
  real :: fac
  real :: fac1
  real :: fac1l
  real :: fac1nl
  real :: fac2
  real :: fac2l
  real :: fac2nl
  real :: fac3
  real :: fac3nl
  real :: fac4
  real :: fac4nl
  real :: fac5
  real :: fac6
  integer :: il
  real :: zmaxvdry
  real :: zrho0
  real :: zvd2ice
  real :: zvd2nof
  real :: zvd4ice
  real :: zvd4nof
  real :: zvddust
  real :: zvdphob
  real :: zvdrd1
  real :: zvdrd1l
  real :: zvdrd1nl
  real :: zvdrd2
  real :: zvdrd2l
  real :: zvdrd2nl
  real :: zzdp
  real :: zzfcrow

  real   :: zvwc2 !< Variable description\f$[units]\f$
  real   :: zvw02 !< Variable description\f$[units]\f$
  real   :: zvwc4 !< Variable description\f$[units]\f$
  real   :: zvw04 !< Variable description\f$[units]\f$
  real   :: zsncri !< Variable description\f$[units]\f$
  real   :: alfa !< Variable description\f$[units]\f$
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
  !=====================================================================
  !     m water equivalent  critical snow height (from *surf*)
  zsncri = 0.025
  !
  !     coefficients for zvdrd = function of soil moisture
  !
  zvwc2 = (0.8e-2 - 0.2e-2)/(1. - 0.9)
  zvw02 = zvwc2 - 0.8e-2
  zvwc4 = (0.2e-2 - 0.025e-2)/(1. - 0.9)
  zvw04 = zvwc4 - 0.2e-2
  zvdphob = 2.5e-4
  zvddust = 1.e-2
  !
  !
  !*      2.    dry deposition.
  !             --- ----------
  do il = il1,il2
    zrho0 = ph(il,ilev) / (rgas * throw(il,ilev) &
            * (1. + (rgasv/rgas - 1.) * qrow(il,ilev)))
    !
    zzdp = zrho0 * fact3d(il,ilev)

    zmaxvdry = 1./zzdp
    zvdrd1nl = 0.
    zvdrd2nl = 0.
    zvdrd1l = 0.
    zvdrd2l = 0.
    !
    ddd(il) = 0.0
    dda(il) = 0.0
    ddc(il) = 0.0
    ddb(il) = 0.0
    ddo(il) = 0.0
    dds(il) = 0.0
    ddp(il) = 0.0
    !
    !      * dry deposition of so2, so4.
    !
    !      - sea(water or seaice) -
    if (flndrow(il) < 1.) then
      !        - melting/not melting seaice-
      if (gtrowi(il) >= (t1s - 0.1)) then
        zvd2ice = 0.8e-2
        zvd4ice = 0.2e-2
      else
        zvd2ice = 0.1e-2
        zvd4ice = 0.025e-2
      end if
      alfa = sicnrow(il)
      zvdrd1nl = (1. - alfa) * 1.0e-2 + alfa * zvd2ice
      zvdrd2nl = (1. - alfa) * 0.2e-2 + alfa * zvd4ice
      zvdrd1nl = min(max(zvdrd1nl,0.),zmaxvdry)
      zvdrd2nl = min(max(zvdrd2nl,0.),zmaxvdry)
    end if
    !
    !      - land -
    if (flndrow(il) > 0.) then
      !        - non-forest areas -
      !        - snow/no snow -
      if (snorow(il) > zsncri) then
        !          - melting/not melting snow -
        if (hmfnrow(il) > 0.) then
          zvd2nof = 0.8e-2
          zvd4nof = 0.2e-2
        else
          zvd2nof = 0.1e-2
          zvd4nof = 0.025e-2
        end if
      else
        !          - frozen/not frozen soil -
        if (gtrowl(il) <= t1s) then
          zvd2nof = 0.2e-2
          zvd4nof = 0.025e-2
        else
          !          - wet/dry -
          if (zsoi(il) >= 0.99) then
            zvd2nof = 0.8e-2
            zvd4nof = 0.2e-2
          else if (zsoi(il) < 0.9) then
            zvd2nof = 0.2e-2
            zvd4nof = 0.025e-2
          else
            zvd2nof = zvwc2 * zsoi(il) - zvw02
            zvd4nof = zvwc4 * zsoi(il) - zvw04
          end if
        end if
      end if
      zzfcrow = max(zfor(il),0.)
      zvdrd1l = zzfcrow * 0.8e-2 &
                + (1. - zzfcrow) * zvd2nof
      zvdrd2l = zzfcrow * 0.2e-2 &
                + (1. - zzfcrow) * zvd4nof
      zvdrd1l = min(max(zvdrd1l,0.),zmaxvdry)
      zvdrd2l = min(max(zvdrd2l,0.),zmaxvdry)
    end if
    zvdrd1 = flndrow(il) * zvdrd1l + (1. - flndrow(il)) * zvdrd1nl
    zvdrd2 = flndrow(il) * zvdrd2l + (1. - flndrow(il)) * zvdrd2nl
    !
    fac    = zzdp * sicnrow(il)
    fac1nl = 1. - zvdrd1nl * zzdp
    fac2nl = 1. - zvdrd2nl * zzdp
    fac3nl = 1. - zvdrd2nl * fac
    fac4nl = 1. - zvddust * fac
    fac1l  = 1. - zvdrd1l * zzdp
    fac2l  = 1. - zvdrd2l * zzdp
    fac1   = flndrow(il) * fac1l + (1. - flndrow(il)) * fac1nl
    fac2   = flndrow(il) * fac2l + (1. - flndrow(il)) * fac2nl
    fac3   = 1. - zvdphob * zzdp
    fac4   = 1. - zvddust * zzdp
    fac5   = flndrow(il) * fac2l + (1. - flndrow(il)) * fac3nl
    fac6   = flndrow(il) * fac4  + (1. - flndrow(il)) * fac4nl
    !
    !      * sulphate is done regardless of "lpam".
    !
    xrow(il,ilev,iso2) = xrow(il,ilev,iso2) * fac1
    if (lsvchem) then
      dd4(il) = xrow(il,ilev,iso2) * zvdrd1 * zrho0
    end if
    !
    if (.not. lpam) then
      if (lsvchem) then
        dd6(il) = xrow(il,ilev,iso4) * zvdrd2 * zrho0
        dda(il) = dda(il) + xrow(il,ilev,idua) * zvdrd2 * zrho0
        ddc(il) = ddc(il) + xrow(il,ilev,iduc) * zvddust * zrho0
        ddd(il) = ddd(il) + dda(il) + ddc(il)
        ddb(il) = ddb(il) + xrow(il,ilev,ibco) * zvdphob * zrho0
        ddb(il) = ddb(il) + xrow(il,ilev,ibcy) * zvdrd2 * zrho0
        ddo(il) = ddo(il) + xrow(il,ilev,ioco) * zvdphob * zrho0
        ddo(il) = ddo(il) + xrow(il,ilev,iocy) * zvdrd2 * zrho0
        dds(il) = dds(il) + xrow(il,ilev,issa) * zvdrd2 * zrho0
        dds(il) = dds(il) + xrow(il,ilev,issc) * zvddust * zrho0

        if (itpb > 0) ddp(il) = ddp(il) + xrow(il,ilev,itpb) * zvdrd2 * zrho0
      end if
      depb(il) = depb(il) + (xrow(il,ilev,ibco) * zvdphob &
                 + xrow(il,ilev,ibcy) * zvdrd2) * zrho0
      xrow(il,ilev,iso4) = xrow(il,ilev,iso4) * fac2
      xrow(il,ilev,ibcy) = xrow(il,ilev,ibcy) * fac2
      xrow(il,ilev,iocy) = xrow(il,ilev,iocy) * fac2
      xrow(il,ilev,ibco) = xrow(il,ilev,ibco) * fac3
      xrow(il,ilev,ioco) = xrow(il,ilev,ioco) * fac3
      xrow(il,ilev,idua) = xrow(il,ilev,idua) * fac2
      xrow(il,ilev,iduc) = xrow(il,ilev,iduc) * fac4
      xrow(il,ilev,issa) = xrow(il,ilev,issa) * fac5
      xrow(il,ilev,issc) = xrow(il,ilev,issc) * fac6
      if (itpb > 0) xrow(il,ilev,itpb) = xrow(il,ilev,itpb) * fac2
    end if
  end do ! loop 205
  !
  return
end subroutine drydep6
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
!! Changes made before git 2018 and git version control can be found \ref drydep6_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!!
!!<table>
!!<caption id="drydep6_change_log">Changelog for drydep6</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>			<th>User</th>				<th><b>Comments</b></th>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>May. 12/2014</td>		<td>M. Lazare</td>			<td>New version for gcm18+:											<br>
!!									    <ul><li>Fractional land (flndrow) replaces discrete ground cover (gcrow).						</li>
!!										<li>Changed call sequences.											</li>
!!										<li>Gt over land (gtrowl) and seaice (gtrowi) are passed in, instead of general gtrow, and used in their 	<br>
!!										    respective sections.											</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jun. 19/2013</td>		<td>K. von Salzen <br> M. Namazi
!!					<br> M. Lazare	</td>			<td>Previous version drydep5 for gcm17:										<br>
!!									    <ul><li>Pass in "ipam" switch to not do calculations/diagnostics on most fields (except iso2) if using pla.		</li>
!!										<li>Also pass in and calculate bc deposition (depb) if using bulk.						</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Apr. 25/2010</td>		<td>M. Lazare</td>			<td>Previous version drydep4 for gcm15i,gcm16:									<br>
!!									    <ul><li>Dda,ddc removed and ddd,ddb,ddo,dds added for diagnostic fields under control of "isvchem" 			<br>
!!										    (dust, black carbon, organic carbon and sea-salt, respectively).						</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Dec. 18/2007</td>		<td>M. Lazare</td>			<td>Previous version for gcm15g/h:										<br>
!!										    Pass in "adelt" from physics as ztmst and use directly, rather than passing in delt and forming ztmst=2.	</br>
!!										    *delt inside.												</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jun. 20/2006</td>		<td>M. Lazare</td>			<td>Previous version drydep2 for gcm15f:									<br>
!!									    <ul><li>Use variable instead of constant in intrinsics such as "max", so that can compile in 32-bit mode 		</br>
!!										    with real(8).												</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Dec. 20/2002</td>		<td>K. von Salzen</td>			<td>Final previous version drydep for gcm15b/c/d/e:								<br>
!!									    <ul><li>Remove "itrind" common block and pass indices instead.							</li>
!!										<li>Remove xaddrow calculations.										</li>
!!										<li>Add dust fields.												</li>
!!										<li>Optimize loops.												</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Sep. 21/2001</td>		<td>K. Von Salzen</td>			<td>Correct calculation of xaddrow. now optionally save  dd4, dd6.						</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Nov. 16/2000</td>		<td>M. Lazare</td>			<td>Pass in sicnrow instead of sicrow to better define "alfa", and correct "if" condition on gcrow so 		<br>
!!										    that first branch is water/ice instead of just water.							</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jan. 1995</td>		<td>U. Schlese</td>			<td>dkrz-hamburg												</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Aug. 1991</td>		<td>J. Feichter</td>			<td>uni/hamburg													</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>
