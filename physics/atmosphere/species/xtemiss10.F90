!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine xtemiss10(xemis, xrow, ilg, il1, il2, ilev, ntrac, ztmst, th, &
                     gtrowbs, ustarbs, gtroww, pressg, dshj, dmsorow, edmsrow, &
                     shj, sicnrow, edsorow, edslrow, zspdso, zspdsbs, &
                     flndrow, fwatrow, fnrol, spotrow, st01row, &
                     st02row, st03row, st04row, st06row, &
                     st13row, st14row, st15row, st16row, &
                     st17row, suz0row, pdsfrow, lsvdust, &
                     fallrow, fa10row, fa2row, fa1row, &
                     duwdrow, dustrow, duthrow, usmkrow, esdrow, &
                     bsfrac, smfrac, lpam, sicn_crt, lsvchem, switch_new_duinit)
  !
  !     * this routine calculates the oceanic surface dms emission
  !     * (from specified concentrations), the surface dust emissions
  !     * (accumulation and coarse modes) and the volcanic dry
  !     * dry deposition flux.
  !
  !     * jun 11/2018 - k.vonsalzen.  - increase cuscale from 1.0 to
  !     *                               1.6 for cmip6.
  !     * aug 09/2017 - m.lazare.     - remove unused "maskrow".
  !     * aug 07/2017 - m.lazare.     - new git version.
  !     * sep 13/2014 - k.vonsalzen/  new version for gcm18+:
  !     *               m.lazare.     - ustarbs passed in and used to
  !     *                               define ustar in dustemi3, instead
  !     *                               of previous calculation.
  !     *                             - unused snorow and cdm removed.
  !     *                             - zspdsbs (surface bare soil averaged
  !     *                               windspeed) is passed in and used
  !     *                               (including passing in to dustemi3)
  !     *                               rather than the grid-average surface
  !     *                               wind components and gustiness separately.
  !     *                             - zspdso (surface-level wind including
  !     *                               gustiness, over oceans) is passed in and
  !     *                               used instead of the grid-average lowest-
  !     *                               level wind "zspd".
  !     *                             - ictemmod removed since no longer
  !     *                               needed to distinguish between
  !     *                               surface flux for class vs ctem.
  !     *                             - flndrow and fwatrow are passed in
  !     *                               instead of {gcrow} and used
  !     *                               to determine separate
  !     *                               emissions over land/noland,
  !     *                               as follows:
  !     *                             - afac is scaled by
  !     *                               fwatrow(il) in loop 10 and
  !     *                               if condition on gc,mask modified to
  !     *                               use flndrow instead.
  !     *                             - zdmscon is scaled by fwatrow(il)
  !     *                               in loop 20 and if condition on gc,mask
  !     *                               modified to use flndrow instead.
  !     *                             - edmsrow is scaled by flndrow(il) in
  !     *                               loop 30 for dms emissions from land
  !     *                               sources and if condition modified.
  !     *                             - separate gtrow for land and water
  !     *                               (gtrowbs and gtroww, respectively)
  !     *                               are passed in rather than one
  !     *                               gtrow. gtrowbs is passed on to
  !     *                               the new dustemi3 while gtroww
  !     *                               is used in the seasalt emissions.
  !     *                             - a new version of the dust
  !     *                               emissions is called (dustemi3)
  !     *                               with {gcrow,maskrow} replaced
  !     *                               by flndrow.
  !     *                             - sicn_crt is used to determine
  !     *                               open water for seasalt emissions.
  !     * nov 15/2013 - k.vonsalzen/  cuscale value now dependant on
  !     *               m.lazare.     ctem switch "ictemmod" (higher
  !     *                             tuned value for ctem).
  !     * jun 18/2013 - k.vonsalzen/  previous version xtemiss9 for gcm17+:
  !     *               m.lazare.     - passes in "ipam" and skips around
  !     *                               seasalt and dust emissions (**not**
  !     *                               dms emissions) for pla.
  !     *                             - uses "duparm1" with "cuscale"
  !     *                               removed (defined in this routine now).
  !     *                             - calls new "duinit1", passin in
  !     *                               "cuscale".
  !     *                             - calls new "dustemi2", passing in
  !     *                               "cuscale".
  !     *                             - more accurate schmidt number calculation.
  !     * apr 24/2012 - y.peng/       previous version xtemiss8 for gcm16:
  !     *               k.vonsalzen.  - new dust scheme.
  !     *                               this includes new "duparm" module
  !     *                               and new subroutines "duinit" and
  !     *                               dustemi, which are called.
  !     * apr 26/2010 - k.vonsalzen/  previous version xtemiss7 for gcm15i:
  !     *               m.lazare.     - dafx,dafc replaced by esd (both modes).
  !     *                             - bsfrac used for dust production,
  !     *                               instead of equivilent (1.-vgfrac).
  !     *                             - emissions now stored into general
  !     *                               "emis" array, instead of updating
  !     *                               xrow at this point.
  !     *                             - a different upliftc is used for
  !     *                               ctem (based on tuning), with "ictemmod"
  !     *                               passed in accordingly.
  !     *                             - virtual temperature effect is added
  !     *                               to calculate moist air density,
  !     *                               rather than just using dry air density
  !     *                               for "zrho0".
  !     * feb 16/2008 - k.vonsalzen.  previous version xtemiss6 for gcm15h:
  !     *                             - add dms dust source over land.
  !     * jan 17/2008 - k.vonsalzen/  previous version xtemiss5 for gcm15g:
  !     *               m.lazare/     - add gustiness effect for all species
  !     *               x.ma.           consistently through passing in and
  !     *                               using "zspd" which has gustiness
  !     *                               incorporated into it in physics driver.
  !     *                             - remove calculation of removed tsem.
  !     *                             - pass in "adelt" from physics as
  !     *                               ztmst and use directly, rather than
  !     *                               passing in delt and forming
  !     *                               ztmst=2.*delt inside.
  !     *                             - remove updating of so2 from old
  !     *                               volcanoes formulation and remove
  !     *                               passing in of now removed evol,hvol.
  !     *                             - remove calculation of unused "tsem"
  !     *                               and tdem->edso.
  !     * jun 19/2006 - m.lazare.     previous version xtemiss4 for gcm15f:
  !     *                             - use variable instead of constant
  !     *                               in intrinsics such as "max",
  !     *                               so that can compile in 32-bit mode
  !     *                               with real(8).
  !     *                             - "keeptim" common block removed (wasn't
  !     *                               used).
  !     *                             - work arrays now local.
  !     * dec 12/2005 - c.reader/     previous version xtemiss3 for gcm15d/e:
  !     *               m.lazare.     - drag partition formulation for spedt.
  !     *                             - gustiness parameterization added for dust.
  !     *                             - suppression of dust over frozen ground.
  !     *                             - limit zsst to min(zsst,36.) so that
  !     *                               schmidt number is positive and thus
  !     *                               dms flux formulation is not ill-behaved.
  !     * dec 07/2004 - c.reader/     previous version xtemiss2 for gcm15c:
  !     *               m.lazare.     - volcanic emissions nowconsistent
  !     *                               with specified "hvol" field being
  !     *                               above ground and not sea-level
  !     *                               (and volcanic eruptions permitted
  !     *                               in lowest layer).
  !     *                             - many changes to dust emissions
  !     *                               (new upliftc, pass in cdm and use
  !     *                               to calculate ustar,wlt1 and spedt
  !     *                               now calculated rather than
  !     *                               specified data constants,wlt2 and
  !     *                               snowt no longer used and thus
  !     *                               removed as well, plfx0=0. for
  !     *                               ustar<=spedt).
  !     * oct 24/2002 - k.vonsalzen/- previous version xtemiss for gcm15b
  !     *               m.lazare/     (modified from lohman original).
  !     *               c.reader.
  !     * mike lazare,ulrike lohman  cccma,dalhousie   08/2000
  !     * johann feichter          uni/hamburg         08/91
  !     * modified  u. schlese    dkrz-hamburg        jan-95
  !
  use phys_consts, only : grav, rgas
  use duparm1
  use tracers_info_mod, only: iso2, idms, issa, issc, idua, iduc

  implicit none
  integer, intent(in) :: il1
  integer, intent(in) :: il2
  integer, intent(in) :: ilev
  integer, intent(in) :: ilg
  integer, intent(in) :: ntrac
  logical, intent(in) :: lpam     !< Switch to use PAM aerosol scheme \f$[unitless]\f$
  logical, intent(in) :: lsvdust  !< Switch to save extra aerosol (dust) diagnostics \f$[unitless]\f$
  logical, intent(in) :: lsvchem  !< Switch to save extra chemistry diagnostics \f$[unitless]\f$
  logical, intent(in) :: switch_new_duinit  !<
  real, intent(in) :: sicn_crt
  real, intent(in) :: ztmst
  !
  !     * i/o fields.
  !
  real, intent(in), dimension(ilg) :: gtrowbs !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: ustarbs !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: gtroww !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: dshj !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: pressg !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: dmsorow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: edmsrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev,ntrac) :: xemis !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev,ntrac) :: xrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: zspdso !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: zspdsbs !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: flndrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: fwatrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: sicnrow !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: edsorow !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: edslrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: shj !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: th !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: bsfrac !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: smfrac !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: esdrow !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: fallrow !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: fa10row !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: fa2row !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: fa1row !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: duwdrow !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: dustrow !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: duthrow !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: usmkrow !< Variable description\f$[units]\f$
  !
  real, intent(in), dimension(ilg) :: fnrol !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: suz0row !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: pdsfrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: spotrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: st01row !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: st02row !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: st03row !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: st04row !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: st06row !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: st13row !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: st14row !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: st15row !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: st16row !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: st17row !< Variable description\f$[units]\f$

  real :: afac
  real :: alpha
  real :: amwr
  real :: asq
  real :: assa
  real :: assc
  real :: atune
  real :: cuscale
  real :: dztr
  real :: edmslnd
  real :: fact
  real :: gamma
  integer :: il
  real :: zdmscon
  real :: zdmsemiss
  real :: zka
  real :: zkw
  real :: zrho0
  real :: zschmidt
  real :: zspdgust
  real :: zsst
  real :: zvdms
  !
  real :: ssfrac1 !< Variable description\f$[units]\f$
  real :: ssfrac2 !< Variable description\f$[units]\f$
  real :: wlt1 !< Variable description\f$[units]\f$
  real :: pflx1 !< Variable description\f$[units]\f$
  real :: pflx2 !< Variable description\f$[units]\f$
  real :: spedt !< Variable description\f$[units]\f$
  real :: upliftc !< Variable description\f$[units]\f$
  !
  !==================================================================
  ! physical (adjustable) parameters
  !
  real, parameter, dimension(7) :: apaa = [0.  , -5.49,  -30.18,   10.69,   17.55,   7.56,   7.56]
  real, parameter, dimension(7) :: apac = [0.  , -2.63, -104.15, -239.02, -139.53, -44.08, -44.08]
  real, parameter, dimension(7) :: apba = [.490, 1.405,   4.148,    .433,   -.095,   .571,   .571]
  real, parameter, dimension(7) :: apbc = [.295,  .732,  12.012,  24.274,  16.621, 10.257, 10.257]
  !
  !     * variable arguments for min/max intrinsics.
  !
  real, parameter :: sstmax = 36.
  real, parameter :: sstmin = -1.8
  real, parameter :: opem4 = 0.0001
  real, parameter :: wlt1min = 0.1
  real, parameter :: wlt1max = 0.15
  !==================================================================
  !
  !     * internal work fields.
  !
  real, dimension(nclass) :: uth
  real, dimension(nats,nclass) :: srel
  real, dimension(nats,nclass) :: srelv
  real, dimension(nats,nclass) :: su_srelv
  !
  real, parameter :: one = 1.
  !
  ! --------------------------------------------------------------
  !     * tuning parameter for bulk dust
  !     * (scale factor for wind stress threshold).
  !
  cuscale = 1.6
  !
  !     * 1.   surface emission.
  !            ------- --------
  !
  !     * dry sea salt concentration in first model layer (in kg/kg).
  !     * dust source flux calculation.
  !
  atune = 1.3
  if (.not. lpam) then
    do il = il1,il2
      if (fwatrow(il) > 0. .and. sicnrow(il) <= sicn_crt) then
        zrho0 = shj(il,ilev) * pressg(il)/(rgas * th(il,ilev))
        dztr = (dshj(il,ilev) * pressg(il))/grav
        afac = fwatrow(il) * (1. - sicnrow(il))
        zspdgust = zspdso(il)
        if (zspdgust <= 6. ) then
          assa = (apaa(1) + apba(1) * zspdgust)/zrho0 * 1.e-09
          assc = (apac(1) + apbc(1) * zspdgust)/zrho0 * 1.e-09
        else if (zspdgust <= 9. ) then
          assa = (apaa(2) + apba(2) * zspdgust)/zrho0 * 1.e-09
          assc = (apac(2) + apbc(2) * zspdgust)/zrho0 * 1.e-09
        else if (zspdgust <= 11. ) then
          assa = (apaa(3) + apba(3) * zspdgust)/zrho0 * 1.e-09
          assc = (apac(3) + apbc(3) * zspdgust)/zrho0 * 1.e-09
        else if (zspdgust <= 13. ) then
          assa = (apaa(4) + apba(4) * zspdgust)/zrho0 * 1.e-09
          assc = (apac(4) + apbc(4) * zspdgust)/zrho0 * 1.e-09
        else if (zspdgust <= 15. ) then
          assa = (apaa(5) + apba(5) * zspdgust)/zrho0 * 1.e-09
          assc = (apac(5) + apbc(5) * zspdgust)/zrho0 * 1.e-09
        else if (zspdgust <= 18. ) then
          assa = (apaa(6) + apba(6) * zspdgust)/zrho0 * 1.e-09
          assc = (apac(6) + apbc(6) * zspdgust)/zrho0 * 1.e-09
        else
          assa = (apaa(7) + apba(7) * zspdgust)/zrho0 * 1.e-09
          assc = (apac(7) + apbc(7) * zspdgust)/zrho0 * 1.e-09
        end if
        xemis(il,ilev,issa) = xemis(il,ilev,issa) + &
                              afac * (atune * assa - xrow(il,ilev,issa))
        xemis(il,ilev,issc) = xemis(il,ilev,issc) + &
                              afac * (atune * assc - xrow(il,ilev,issc))
      end if
    end do ! loop 10
    !
    if (switch_new_duinit) then
      call duinit1(uth,srel,srelv,su_srelv,cuscale) ! updated version of PAM/dust/duinit.F90 (Oct 2019, PAM commit 78460308)
    else
      call duinit0(uth,srel,srelv,su_srelv,cuscale) ! older version of PAM/dust/duinit.F90
    endif
    !
    call dustemi3 &
     (flndrow,gtrowbs,pressg,dshj,smfrac,fnrol,bsfrac, &
     zspdsbs,ustarbs,suz0row,pdsfrow, &
     spotrow,st01row,st02row,st03row,st04row,st06row, &
     st13row,st14row,st15row,st16row,st17row, &
     esdrow,xemis,idua,iduc,lsvdust, &
     uth,srel,srelv,su_srelv,fallrow,fa10row,fa2row,fa1row, &
     duwdrow,dustrow,duthrow,usmkrow, &
     ilg,il1,il2,ilev,ntrac,ztmst,cuscale)
  end if
  !
  !     * calculate dms emissions following liss+merlivat
  !     * dms seawater conc. from kettle et al.
  !     * limit zsst so formulation for schmidt number remains
  !     * positive and reasonably so.
  !
  edslrow = 0.0
  edsorow = 0.0
  do il = il1,il2
    if (fwatrow(il) > 0. .and. sicnrow(il) <= sicn_crt) then
      zdmscon = dmsorow(il) * fwatrow(il) * (1. - sicnrow(il))
      zsst = max( sstmin, min(gtroww(il) - 273.15,sstmax) )
      !
      !       * schmidt number according to saltzman et al. (1993).
      !
      zschmidt = 2674.0 - 147.12 * zsst + 3.726 * zsst ** 2 - 0.038 * zsst ** 3
      !
      !       * gas transfer velocity at schmidt number of 600
      !       * according to nigtingale et al. (2000).
      !
      zkw = 0.222 * zspdso(il) ** 2 + 0.333 * zspdso(il)
      !
      !       * gas transfer velocity at current schmidt number, airside
      !       * transfer velocity, and final transfer velocity (mcgillis
      !       * et al., 2000).
      !
      zkw = zkw * sqrt(600./zschmidt)
      amwr = 18.0153/62.13
      zka = 659. * zspdso(il) * sqrt(amwr)
      alpha = exp(3525./(zsst + 273.15) - 9.464)
      gamma = 1./(1. + zka/(alpha * zkw))
      zvdms = zkw * (1. - gamma)
      !
      !       * dms flux in kg/m2/sec, converted from nanomol/ltr*cm/hour.
      !
      zdmsemiss = zdmscon * zvdms * 32.064e-11/3600.
      !
      !       * nanomol/ltr*cm/hour --> kg/m**2/sec
      !
      xemis(il,ilev,idms) = xemis(il,ilev,idms) + zdmsemiss * &
                            ztmst * grav/(dshj(il,ilev) * pressg(il))
      if (lsvchem) then
        edsorow(il) = zdmsemiss
      end if
    end if
  end do ! loop 20
  !
  !     * dms emissions from land sources.
  !
  do il = il1,il2
    if (flndrow(il) > 0.) then
      fact = ztmst * grav/(dshj(il,ilev) * pressg(il))
      edmslnd = edmsrow(il) * flndrow(il)
      xemis(il,ilev,idms) = xemis(il,ilev,idms) + edmslnd * fact
      if (lsvchem) then
        edslrow(il) = edmslnd
      end if
    end if
  end do ! loop 30
  !
  !     * end of surface emissions
  !
  return
end subroutine xtemiss10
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
!! Changes made before git 2018 and git version control can be found \ref xtemiss10_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file 
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!! 
!!<table> 
!!<caption id="xtemiss10_change_log">Changelog for xtemiss10</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>			<th>User</th>				<th><b>Comments</b></th>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jun. 11/2018</td>		<td>K. Vonsalzen</td>			<td><ul><li>Increase cuscale from 1.0 to 1.6 for cmip6.							</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Aug. 09/2017</td>		<td>M. Lazare</td>			<td><ul><li>Remove unused "maskrow".									</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Aug. 07/2017</td>		<td>M. Lazare</td>			<td><ul><li>New git version.										</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Sep. 13/2014</td>		<td>K. Vonsalzen <br> M. Lazare</td>	<td>New version for gcm18+:										<br>
!!									    <ul><li>Ustarbs passed in and used to define ustar in dustemi3, instead of previous calculation.		</li>
!!										<li>Unused snorow and cdm removed.</li><li>Zspdsbs (surface bare soil averaged windspeed) is passed in  <br>
!!										    and used (including passing in to dustemi3) rather than the grid-average surface wind components 	<br>
!!										    and gustiness separately.										</li>
!!										<li>Zspdso (surface-level wind including gustiness, over oceans) is passed in and used instead of the 	<br>
!!										    grid-average lowest-level wind "zspd".</li><li>Ictemmod removed since no longer needed to 		<br>
!!										    distinguish between surface flux for class vs ctem.</li><li>Flndrow and fwatrow are passed in 	<br>
!!										    instead of {gcrow} and used to determine separate emissions over land/noland, as follows:		</li>
!!										<li>Afac is scaled by fwatrow(il) in loop 10 and if condition on gc,mask modified to use flndrow instead.</li>
!!										<li>Zdmscon is scaled by fwatrow(il) in loop 20 and if condition on gc, mask modified to use flndrow instead.</li>
!!										<li>Edmsrow is scaled by flndrow(il) in loop 30 for dms emissions from land sources and if condition modified.</li>
!!!										<li>Separate gtrow for land and water (gtrowbs and gtroww, respectively) are passed in rather than one gtrow. <br>
!!										    gtrowbs is passed on to the new dustemi3 while gtroww is used in the seasalt emissions.		</li>
!!										<li>A new version of the dust emissions is called (dustemi3) with {gcrow,maskrow} replaced by flndrow.	</li>
!!										<li>Sicn_crt is used to determine open water for seasalt emissions.					</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Nov. 15/2013</td>		<td>K. Vonsalzen <br> M. Lazare</td>	<td>Cuscale value now dependant on ctem switch "ictemmod" (higher tuned value for ctem).		</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jun. 18/2013</td>		<td>K. Vonsalzen <br> M. Lazare</td>	<td>Previous version xtemiss9 for gcm17+:								<br>
!!									    <ul><li>Passes in "ipam" and skips around seasalt and dust emissions (**not** dms emissions) for pla.	</li>
!!									       	<li>Uses "duparm1" with "cuscale" removed (defined in this routine now).				</li>
!!									        <li>Calls new "duinit1", passin in "cuscale".								</li>
!!									        <li>Calls new "dustemi2", passing in "cuscale".								</li>
!!										<li>More accurate schmidt number calculation.								</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Apr. 24/2012</td>		<td>Y. Peng <br> K. Vonsalzen</td>	<td>Previous version xtemiss8 for gcm16:								<br>
!!									    <ul><li>New dust scheme. this includes new "duparm" module and new subroutines "duinit" and dustemi, 	<br>
!!										    which are called.											</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Apr. 26/2010</td>		<td>K. Vonsalzen <br> M. Lazare</td>	<td>Previous version xtemiss7 for gcm15i:								<br>
!!				    					    <ul><li>Dafx,dafc replaced by esd (both modes).								</li>
!!										<li>Bsfrac used for dust production, instead of equivilent (1.-vgfrac).					</li>
!!										<li>Emissions now stored into general "emis" array, instead of updating xrow at this point.		</li>
!!										<li>A different upliftc is used for ctem (based on tuning), with "ictemmod" passed in accordingly.	</li>
!!										<li>Virtual temperature effect is added to calculate moist air density, rather than just using 		<br>
!!										    dry air density for "zrho0".									</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Feb. 16/2008</td>		<td>K. Vonsalzen</td>			<td>Previous version xtemiss6 for gcm15h:								<br>
!!									    <ul><li>Add dms dust source over land.									</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jan. 17/2008</td>		<td>K. Vonsalzen <br> M. Lazare 														<br> 
!!					    X. Ma			</td>   <td>Previous version xtemiss5 for gcm15g:								<br>
!!									    <ul><li>Add gustiness effect for all species consistently through passing in and using "zspd" which has 
!!										    gustiness incorporated into it in physics driver.							</li>
!!									       	<li>Remove calculation of removed tsem.									</li>
!!									       	<li>Pass in "adelt" from physics as ztmst and use directly, rather than passing in delt and 		<br>
!!										    forming ztmst=2.*delt inside.									</li>
!!									       	<li>Remove updating of so2 from old volcanoes formulation and remove passing in of now removed evol,hvol.</li>
!!										<li>Remove calculation of unused "tsem" and tdem->edso.</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jun. 19/2006</td>		<td>M. Lazare</td>			<td>Previous version xtemiss4 for gcm15f:								<br>
!!									    <ul><li>Use variable instead of constant in intrinsics such as "max", so that can compile in 32-bit 	<br>
!!										    mode with real(8).</li><li>"keeptim" common block removed (wasn't used).				</li>
!!										<li>Work arrays now local.										</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Dec. 12/2005</td>		<td>C. Reader <br> M. Lazare</td>	<td>Previous version xtemiss3 for gcm15d/e:								<br>
!!									    <ul><li>Drag partition formulation for spedt.								</li>
!!										<li>Gustiness parameterization added for dust.</li><li>Suppression of dust over frozen ground.		</li>
!!										<li>Limit zsst to min(zsst,36.) so that schmidt number is positive and thus dms flux formulation is 	<br>
!!										    not ill-behaved.											</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Dec. 07/2004</td>		<td>C. Reader <br> M. Lazare</td>	<td>Previous version xtemiss2 for gcm15c:								<br>
!!									    <ul><li>Volcanic emissions nowconsistent with specified "hvol" field being above ground and not sea-level 	<br>
!!										    (and volcanic eruptions permitted in lowest layer).							</li>
!!										<li>Many changes to dust emissions (new upliftc, pass in cdm and use to calculate ustar,wlt1 and spedt  <br>
!!										    now calculated rather than specified data constants,wlt2 and snowt no longer used and thus removed 	<br>
!!										    as well, plfx0=0. for ustar<=spedt).								</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Oct. 24/2002</td>		<td>K. Vonsalzen <br> M. Lazare 														<br> 
!!					    C. Reader		</td>	<td><ul><li>Previous version xtemiss for gcm15b (modified from lohman original).				</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Aug. 2000</td>		<td>Mike Lazare <br> Ulrike Lohman</td>	<td>Cccma,dalhousie											</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Aug. 1991</td>		<td>Johann Feichter</td>		<td>Uni/hamburg												</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jan. 1995</td>		<td>U. Schlese</td>			<td>dkrz-hamburg											</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>
