!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine oxistr3(il1,     il2,     ilev,    ilg,     ntrac,   kchem,  &
                   nh3row,  nh4row,  hno3row, zzo3,    xrow,    zmlwc,  &
                   zclf,    th,      roarow,  kcalc,   ilwcp,   dqldt,  &
                   ztmst,   zxtp1c,  zso4,    slo3row, slhprow, phlrow, &
                   lev,     lsvchem, zmtof,   zhenry)
  !-------------------------------------------------------------------------
  !
  !     * calculates in-cloud chemical processes for sulphur species
  !     * in stratiform clouds (i.e. mixing processes are not considered).
  !
  !-----------------------------------------------------------------------
  use tracers_info_mod, only: ihpo, issa, issc
  implicit none

  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilev  !< Number of vertical levels \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: lev  !< Number of vertical levels plus 1 \f$[unitless]\f$
  integer, intent(in) :: ntrac  !< Total number of tracers in atmospheric model \f$[unitless]\f$
  logical, intent(in) :: lsvchem  !< Switch to save extra chemistry diagnostics \f$[unitless]\f$
  real, intent(in) :: ztmst
  logical, intent(in) :: kchem !< Variable description\f$[units]\f$
  !
  integer, intent(in), dimension(ilg) :: ilwcp   !< Tracer index for cloud liquid water \f$[unitless]\f$
  logical, intent(in), dimension(ilg,ilev) :: kcalc !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: zclf !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev,ntrac) :: xrow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: zmlwc !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: zzo3 !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: hno3row !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: nh3row !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: nh4row !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: roarow !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: th !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: dqldt !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: zxtp1c !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: zso4 !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: zmtof   !< Fall rate within model grid \f$[m/s]\f$
  real, intent(inout), dimension(ilg,ilev) :: zhenry !< Variable description\f$[units]\f$
  !
  !     * output diagnostic fields.
  !
  real, intent(out), dimension(ilg) :: slo3row !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg) :: slhprow !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg,ilev) :: phlrow !< Variable description\f$[units]\f$
  !
  integer, parameter :: neqp = 13
  integer, dimension(ilg) :: ichem !< Variable description\f$[units]\f$
  real(kind=8), dimension(ilg,ilev,neqp) :: achpa !< Variable description\f$[units]\f$
  real, dimension(ilg,ilev) :: aresid !< Variable description\f$[units]\f$
  real, dimension(ilg,ilev) :: ogtso2 !< Variable description\f$[units]\f$
  real, dimension(ilg,ilev) :: agtso4 !< Variable description\f$[units]\f$
  real, dimension(ilg,ilev) :: agto3 !< Variable description\f$[units]\f$
  real, dimension(ilg,ilev) :: ogtco2 !< Variable description\f$[units]\f$
  real, dimension(ilg,ilev) :: agtho2 !< Variable description\f$[units]\f$
  real, dimension(ilg,ilev) :: ogthno3 !< Variable description\f$[units]\f$
  real, dimension(ilg,ilev) :: ogtnh3 !< Variable description\f$[units]\f$
  real, dimension(ilg,ilev) :: antso2 !< Variable description\f$[units]\f$
  real, dimension(ilg,ilev) :: antho2 !< Variable description\f$[units]\f$
  real, dimension(ilg,ilev) :: antso4 !< Variable description\f$[units]\f$
  real, dimension(ilg,ilev) :: aoh2o2 !< Variable description\f$[units]\f$
  real, dimension(ilg,ilev) :: thg !< Variable description\f$[units]\f$
  real, dimension(ilg,ilev) :: wrk1 !< Variable description\f$[units]\f$
  real, dimension(ilg,ilev) :: wrk2 !< Variable description\f$[units]\f$
  real, dimension(ilg,ilev) :: wrk3 !< Variable description\f$[units]\f$
  real, dimension(ilg) :: af1v !< Variable description\f$[units]\f$
  real, dimension(ilg) :: af2v !< Variable description\f$[units]\f$
  real, dimension(ilg) :: amhv !< Variable description\f$[units]\f$
  real :: adeltax
  real :: afact
  real :: afras
  real :: agtco2
  real :: agthno3
  real :: agtnh3
  real :: agtso2
  real :: alwcvmr
  real :: amssani
  real :: asrso2
  real :: asum
  real :: atempo
  real :: atimst
  integer :: il
  integer :: ilgg
  integer :: indti
  integer :: jno
  integer :: jyes
  integer :: l
  !
  !==================================================================
  ! physical (adjustable) parameters
  !
  real(kind=8), parameter :: ycom3l = 1.d+03
  real, parameter :: ymass  = 32.06e-03
  real, parameter :: ymolga = 28.84
  real, parameter :: yrhow  = 1.e+03
  integer, parameter :: ysub = 2
  real(kind=8), parameter :: amhmax = 1.d-01
  real(kind=8), parameter :: amhmin = 1.d-10
  !
  !==================================================================
  !
  real, parameter :: zero   = 0.
  !
  !     * scalar promotion.
  !
  real(kind=8) :: amso3
  real(kind=8) :: amnh4
  real(kind=8) :: amno3
  real(kind=8) :: amso4
  real(kind=8) :: assmr
  real(kind=8) :: aconvf
  real(kind=8) :: amssso4
  real(kind=8) :: amsscl
  real(kind=8) :: amssant
  real(kind=8) :: amsscat
  real(kind=8) :: amcl
  real(kind=8) :: amhcl
  real(kind=8) :: agthcl
  real(kind=8) :: adelta
  real(kind=8) :: afoh
  real(kind=8) :: amh
  real(kind=8) :: atval
  real(kind=8) :: afnh4
  real(kind=8) :: afno3
  real(kind=8) :: afcl
  real(kind=8) :: afhso
  real(kind=8) :: afco3
  real(kind=8) :: atvo3
  real(kind=8) :: af1
  real(kind=8) :: afrah
  real(kind=8) :: af2
  real(kind=8) :: apara
  real(kind=8) :: aparb
  real(kind=8) :: aparc
  real(kind=8) :: apard
  real(kind=8) :: atvalx
  !
  !-----------------------------------------------------------------------
  !
  !     * initializations.
  !
  atimst = ztmst/real(ysub)
  do l = 1,ilev
    do il = il1,il2
      aresid(il,l) = 0.
      wrk1(il,l)   = 0.
      wrk2(il,l)   = 0.
      wrk3(il,l)   = 0.
    end do
  end do ! loop 5
  !
  if (lsvchem) then
     slo3row = 0.0
     slhprow = 0.0
     phlrow  = 0.0
  end if
  !
  !     * determine grid points at which the situation permits
  !     * chemical calculations.
  !
  jyes = 0
  jno = il2 - il1 + 2
  do il = il1,il2
    if (ilwcp(il) == 1) then
      jyes        = jyes + 1
      ichem(jyes) = il
    else
      jno         = jno - 1
      ichem(jno) = il
    end if
  end do ! loop 20
  ilgg = jyes
  !
  !     * henry's law constants.
  !
  do l = 1,ilev
    do il = 1,ilgg
      thg(il,l) = th(ichem(il),l)
    end do
  end do ! loop 30
  !
  call oequip2(ilg,ilev,neqp,1,1,ilgg,achpa,thg)
  !
  !     * unit conversions.
  !
  if (kchem) then
    do l = 1,ilev
      do il = 1,ilgg
        if (kcalc(ichem(il),l) ) then
          !
          !              sulphur dioxide. conversion kg-s/kg -> mol/l.
          ogtso2(il,l) = zxtp1c(ichem(il),l) * roarow(ichem(il),l) &
                         /(ymass * ycom3l)
          !
          !              sulphate. conversion kg-s/kg -> mol/l.
          agtso4(il,l) = zso4(ichem(il),l) * roarow(ichem(il),l) &
                         /(ymass * ycom3l)
          !
          !              ozone in mol/l.
          agto3(il,l) = zzo3(ichem(il),l) * 1.e+06 &
                        /(6.022045e+23 * ycom3l)
          !
          !              hydrogen peroxide. conversion kg-s/kg -> mol/l.
          agtho2(il,l) = xrow(ichem(il),l,ihpo) * roarow(ichem(il),l) &
                         /(ymass * ycom3l)
          aoh2o2(il,l) = agtho2(il,l)
          !
          !              nitric acid. conversion vmr -> mol/l.
          ogthno3(il,l) = hno3row(ichem(il),l) * roarow(ichem(il),l) &
                          /ymolga
          !
          !              ammonia. conversion vmr -> mol/l.
          ogtnh3(il,l) = (nh3row(ichem(il),l) + nh4row(ichem(il),l)) &
                         * roarow(ichem(il),l)/ymolga
          !
          !              carbon dioxide. conversion vmr -> mol/l.
          ogtco2(il,l) = 370.e-06 * roarow(ichem(il),l)/ymolga
        end if
      end do
    end do ! loop 100
  end if
  !
  !     * s(iv) oxidation. chemical sources/sinks are considered
  !     * for sulphur dioxide, hydrogen peroxide, ozone. they
  !     * are only applied if all of these three tracers plus
  !     * sulphate are available. the corresponding sulphate
  !     * production rate is given by af1*[o3]*[so2]+af2*[h2o2]*[so2]
  !     * (in kg-sulphur/kg-air/sec), where the concentrations
  !     * refer to the total (gas phase + dissolved) species (in
  !     * kg-sulphur/kg-air). the internal time step in these
  !     * calculations is given by: time_step(model)/ysub.
  !
  do indti = 1, ysub
    !
    !      *** initialization.
    !
    do l = 1,ilev
      do il = 1,ilgg
        if (kcalc(ichem(il),l) ) then
          antso2(il,l) = ogtso2(il,l)
          antho2(il,l) = agtho2(il,l)
          antso4(il,l) = agtso4(il,l)
        end if
      end do
    end do ! loop 310
    !
    !      *** chemical fields.
    !
    do l = 1,ilev
      do il = 1,ilgg
        if (kcalc(ichem(il),l) ) then
          !
          !             liquid water volume mixing ratio.
          !
          !             atempo  = max(zmlwc(il,l)-dqldt(il,l),zero)
          atempo  = max(zmlwc(ichem(il),l),zero)
          alwcvmr = atempo * roarow(ichem(il),l)/yrhow
          !
          !             total (aq. + gas phase) concentrations.
          !
          agtso2  = ogtso2(il,l)
          agtco2  = ogtco2(il,l)
          agthno3 = ogthno3(il,l)
          agtnh3  = ogtnh3(il,l)
          !
          !             molarities.
          !
          amso3 = 0.
          amnh4 = agtnh3 /alwcvmr
          amno3 = agthno3/alwcvmr
          amso4 = agtso4(il,l)/alwcvmr
          !
          !             sea salt species.
          !
          assmr = xrow(ichem(il),l,issa) + xrow(ichem(il),l,issc)
          aconvf = roarow(ichem(il),l)/(alwcvmr * ycom3l)
          !
          !             calculate molarities of sea salt species assuming a typical
          !             composition of sea water. no anions other than sulphate and
          !             chloride are considered. all cations, except h+, are lumped
          !             together. the ph of the sea water is assumed to be 8.2.
          !             h+ is accounted for in the ion balance and in the calculation
          !             of hydrogen chlorine in the gas phase.
          !
          amssso4 = 0.077 * aconvf/96.058e-03 * assmr
          amsscl = 0.552 * aconvf/35.453e-03 * assmr
          amssani = 0.
          amsscat = (amsscl + 2. * amssso4 + amssani) * (1. - 1.048e-08)
          amso4 = amso4 + amssso4
          amcl = amsscl
          amhcl = amsscl * 6.31e-09/achpa(il,l,10)
          agthcl = (amsscl + amhcl) * alwcvmr
          !              agthcl=amsscl*alwcvmr
          !
          !             initial guess h+ molarity from initial ion
          !             molarities.
          !
          adelta = amno3 + 2. * (amso4 + amso3) + amcl + amssani - amnh4 - amsscat
          afoh = 1.e-14
          amh = 0.5 * ( adelta + sqrt(adelta ** 2 + 4. * (afoh &
                + achpa(il,l,2) * agtso2 + achpa(il,l,5) * agtco2)) )
          amh = max(min(amh,amhmax),amhmin)
          !
          !             equilibrium parameters for soluble species.
          !
          atval = achpa(il,l,1) + achpa(il,l,2)/amh &
                  + achpa(il,l,3)/amh ** 2
          afras = 1./( 1. + alwcvmr * atval)
          afnh4 = 1./( 1. + agtnh3/(1./achpa(il,l,9) &
                  + alwcvmr * amh) )
          afno3 = agthno3/( 1./achpa(il,l,8) + alwcvmr/amh)
          !
          !             first iteration h+ molarity calculation.
          !
          afcl = agthcl/( 1./achpa(il,l,10) + alwcvmr/amh)
          afhso = agtso2 * afras * achpa(il,l,2)
          afco3 = agtco2 * achpa(il,l,5)
          amso3 = ( agtso2 * afras * achpa(il,l,3) )/amh ** 2
          adelta = afnh4 * ( 2. * (amso4 + amso3) + amssani - amsscat)
          amh = 0.5 * ( adelta + sqrt(adelta ** 2 + 4. * afnh4 * (afoh &
                + afco3 + afhso + afno3 + afcl)) )
          amh = max(min(amh,amhmax),amhmin)
          atval = achpa(il,l,1) + achpa(il,l,2)/amh &
                  + achpa(il,l,3)/amh ** 2
          afras = 1./( 1. + alwcvmr * atval)
          afnh4 = 1./( 1. + agtnh3/(1./achpa(il,l,9) &
                  + alwcvmr * amh) )
          afno3 = agthno3/( 1./achpa(il,l,8) + alwcvmr/amh)
          !
          !             second iteration h+ molarity calculation.
          !
          afcl = agthcl/( 1./achpa(il,l,10) + alwcvmr/amh)
          afhso = agtso2 * afras * achpa(il,l,2)
          afco3 = agtco2 * achpa(il,l,5)
          amso3 = ( agtso2 * afras * achpa(il,l,3) )/amh ** 2
          adelta = afnh4 * ( 2. * (amso4 + amso3) + amssani - amsscat)
          amh = 0.5 * ( adelta + sqrt(adelta ** 2 + 4. * afnh4 * (afoh &
                + afco3 + afhso + afno3 + afcl)) )
          amh = max(min(amh,amhmax),amhmin)
          atval = achpa(il,l,1) + achpa(il,l,2)/amh &
                  + achpa(il,l,3)/amh ** 2
          afras = 1./( 1. + alwcvmr * atval)
          !
          !             ozone oxidation parameter (in 1/sec).
          !
          atvo3 = 1./( 1. + alwcvmr * achpa(il,l,7) )
          af1 = ( achpa(il,l,11) + achpa(il,l,12)/amh) * afras &
                * atval * atvo3 * achpa(il,l,7) * alwcvmr
          af1 = af1 * agto3(il,l)
          !
          !             hydrogen peroxide oxidation parameter
          !             (in litre-air/mol/sec).
          !
          afrah = 1./( 1. + alwcvmr * achpa(il,l,6) )
          af2 = ( achpa(il,l,13)/(0.1 + amh) ) * afras &
                * achpa(il,l,1) * afrah * achpa(il,l,6) * alwcvmr
          !
          !             semi-implicit integration.
          apard = agtho2(il,l)
          apara = ( 1. + atimst * af1) * atimst * af2
          aparc = - agtso2
          aparb = 1. + atimst * ( af1 + af2 * (apard + aparc) )
          atvalx = - aparb/( 2. * apara)
          antso2(il,l) = atvalx + sqrt( atvalx ** 2 - aparc/apara)
          antso2(il,l) = max(antso2(il,l),zero)
          antso2(il,l) = min(antso2(il,l),agtso2)
          antho2(il,l) = apard/(1. + atimst * af2 * antso2(il,l))
          antho2(il,l) = max(antho2(il,l),zero)
          antho2(il,l) = min(antho2(il,l),agtho2(il,l))
          adelta = agtso2 - antso2(il,l)
          antso4(il,l) = agtso4(il,l) + adelta
          antso4(il,l) = max(antso4(il,l),zero)
          wrk1(il,l)   = wrk1(il,l) + af1/real(ysub)
          wrk2(il,l)   = wrk2(il,l) + af2 * agtho2(il,l)/real(ysub)
          amhv(il)     = amh
          !
          !           *** scavenging ratios, i.e. fraction of tracer that
          !           *** is dissolved. only for so2 so far.
          !
          asrso2 = max( 1. - afras, zero)
          zhenry(il,l) = zhenry(il,l) + asrso2/real(ysub)
        end if
      end do ! loop 350
      !
      !         * diagnostic fields, saved optionally.
      !
      if (lsvchem) then
        do il = 1,ilgg
          if (kcalc(ichem(il),l) ) then
            if (amhv(il) > 1.e-20) then
              phlrow(ichem(il),l) = - log10(amhv(il))
            else
              phlrow(ichem(il),l) = 0.
            end if
          end if
        end do ! loop 355
      end if
    end do ! loop 360
    !
    !        * update fields.
    !
    do l = 1,ilev
      do il = 1,ilgg
        if (kcalc(ichem(il),l) ) then
          adelta = ogtso2(il,l) - antso2(il,l)
          aresid(ichem(il),l) = aresid(ichem(il),l) + adelta
          !
          !---           final concentrations after atimst
          ogtso2(il,l) = antso2(il,l)
          agtho2(il,l) = antho2(il,l)
          agtso4(il,l) = antso4(il,l)
        end if
      end do
    end do ! loop 380
  end do ! loop 400
  !
  !     * final results.
  !
  do l = 1,ilev
    do il = il1,il2
      if (kcalc(il,l) ) then
        !
        !          *** sulphate fraction produced by h2o2.
        !
        adeltax = aresid(il,l) * ycom3l * ymass/roarow(il,l)
        adeltax = max(zero,adeltax)
        adeltax = min(zxtp1c(il,l),adeltax)
        wrk3(il,l) = adeltax
        !
        !         *** sulphur dioxide in kg/kg.
        !
        zxtp1c(il,l) = zxtp1c(il,l) - adeltax
        !
        !         *** sulphate in kg/kg.
        !
        zso4(il,l) = zso4(il,l) + adeltax
      end if
    end do
  end do ! loop 500
  !
  !     * diagnostics of production rates.
  !
  if (lsvchem) then
    do l = 1,ilev
      do il = 1,ilgg
        if (kcalc(ichem(il),l) ) then
          afact = wrk3(ichem(il),l) * zclf(ichem(il),l) * zmtof(ichem(il),l)
          asum = wrk1(il,l) + wrk2(il,l)
          if (asum /= 0. ) then
            slo3row(ichem(il)) = slo3row(ichem(il)) + wrk1(il,l) * afact / asum
            slhprow(ichem(il)) = slhprow(ichem(il)) + wrk2(il,l) * afact / asum
          end if
        end if
      end do
    end do ! loop 520
  end if
  !
  do l = 1,ilev
    do il = 1,ilgg
      if (kcalc(ichem(il),l) ) then
        !
        !         *** hydrogen peroxide.
        !
        adeltax = zclf(ichem(il),l) * (agtho2(il,l) - aoh2o2(il,l)) &
                  * ycom3l * ymass/roarow(ichem(il),l)
        xrow(ichem(il),l,ihpo) = xrow(ichem(il),l,ihpo) + adeltax
      end if
    end do
  end do ! loop 550

  !
  return
end subroutine oxistr3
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
!! Changes made before git 2018 and git version control can be found \ref oxistr3_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file 
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!! 
!!<table> 
!!<caption id="oxistr3_change_log">Changelog for oxistr3</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>			<th>User</th>				<th><b>Comments</b></th>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Apr. 25/10</td>		<td>K. von Salzen <br> M. Lazare</td>	<td>New version for gcm15i:										<br>
!!									    <ul><li>Diagnostic array clphrow removed and calculation of diagnostic array phlrow revised 		<br>
!!										    (used to be based on clphrow), under control of "isvchem".						</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Nov. 23/06</td>		<td>M. Lazare</td>			<td>Code revision (including promoted scalars) to run accurately in 32-bit. this also includes a revised 
!!										    call to a new oequip2.										</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jun. 20/06</td>		<td>M. Lazare</td>			<td>Previous version oxistr2 for gcm15f/g/h:								<br>
!!								          <ul><li>Use variable instead of constant in intrinsics such as "max", so that can compile in 32-bit mode with real(8).</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Dec. 20/02</td>		<td>K. von Salzen</td>			<td>Previous final version oxistr for gcm15b/c/d/e:							<br>
!!									    <ul><li>Remove "itrind" common block and pass indices instead.						</li>
!!										<li>Bugfix to diagnostic calculations involving wrk2.							</li>
!!										<li>Include sea-salt in molarity.									</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jun. 18/02</td>		<td>K. von Salzen</td>			<td>Bugfixes to diagnostic calculations of slo3row, shhprow involving added work arrays:		<br>
!!										    wrk1,wrk2,wrk3.											</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Mar. 20/02</td>		<td>M. Lazare</td>			<td>Buxfixes to:											<br>
!!										    a. Pass lev and use properly xrow(l+1) instead of xrow(l). 						<br>
!!										    b. Save amh, af1, af2 into new work vectors to be passed to loop 355 for diagnostic calculations.	</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Oct. 17/01</td>		<td>K. von Salzen</td>			<td>Revised for gcm15											</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Apr. 29/98</td>		<td>K. von Salzen</td>			<td>New subroutine											</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>
