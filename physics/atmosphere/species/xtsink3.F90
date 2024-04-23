!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine xtsink3(xrow, pressg, dshj, shj, th, rh, shtj1, &
                   ilg, il1, il2, ilev, ntrac, ztmst)
  !
  !     * calculates change due to sedimentation for black/organic carbon,
  !     * fine- and coarse-mode dust, and coarse-mode seasalt.
  !
  use phys_consts, only : grav, rgas, pi
  use tracers_info_mod, only: ibco, ibcy, ioco, iocy, issc, idua, iduc
  use agcm_types_mod, only: phys_options

  implicit none
  integer, intent(in) :: il1   !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2   !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilev  !< Number of vertical levels \f$[unitless]\f$
  integer, intent(in) :: ilg   !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: ntrac !< Total number of tracers in atmospheric model \f$[unitless]\f$

  real, intent(in) :: ztmst
  !
  real, intent(inout), dimension(ilg,ilev,ntrac) :: xrow !< Variable description\f$[units]\f$
  !
  real, intent(in), dimension(ilg,ilev) :: dshj   !< Thickness of thermodynamic layers in eta coordinates \f$[unitless]\f$
  real, intent(in), dimension(ilg)      :: pressg !< Surface pressure \f$[Pa]\f$
  real, intent(in), dimension(ilg,ilev) :: rh     !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: shj    !< Eta-level for mid-point of thermodynamic layer \f$[unitless]\f$
  real, intent(in), dimension(ilg,ilev) :: th     !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg)      :: shtj1  !< Eta-level for top of thermodynamic layer, plus eta-level for surface (base of lowest layer) \f$[unitless]\f$

  !==================================================================
  ! physical (adjustable) parameters
  !
  real, parameter, dimension(0:6) :: acoef = &
             [ .8077e+01, -.2060e+01, -.3918e+00, -.2110e+01, &
              -.2180e+01, -.7830e+00, -.9358e-01 ]

  real, parameter :: ymasna = 22.98977e-03  ! molecular weight na
  real, parameter :: ymascl = 35.453e-03    ! molecular weight cl
  real, parameter :: yrhod  = 2.165         ! density dry nacl
  real, parameter :: yrhow  = 1.            ! density h2o2
  real, parameter :: yrdry  = 1.750         ! mode radius (dry) coarse sea salt
  !
  real, parameter :: rhmax = 0.99
  !
  !==================================================================
  !
  !     * the following are internal work fields:
  !
  real :: adens
  real :: afac
  real :: afakt
  real :: aratr
  real :: atmp
  real :: cfactdc
  real :: cfactda
  real :: cfacts
  real :: dfac
  real :: fact
  integer :: il
  integer :: ind
  integer :: isd
  integer :: iv
  integer :: jk
  real :: p
  real :: rsddensdc
  real :: rsddensda
  real :: rsddenss
  real :: rsdmdn
  real :: rsdms
  real :: rsdmsdc
  real :: rsdmsda
  real :: rsdmsn
  real :: sfac
  real :: sqrtzpi
  real :: vsd
  real :: vsrdc
  real :: vsrda
  real :: vsrs
  real :: vss
  real :: xxd
  real :: xxs
  real :: z1
  real :: z2
  real :: za
  real :: zb
  real :: zc
  real :: zdecay
  real :: zdeltac
  real :: zdeltaa
  real :: zdeltas
  real :: zdp1
  real :: zdp2
  real :: zdxtdtb
  real :: zdxtdto
  real :: zdz
  real :: zeta
  real :: zfac
  real :: zlambda0
  real :: zmass
  real :: zmin
  real :: zpref
  real :: zrd
  real :: zrdcini
  real :: zrdaini
  real :: zrsini
  real :: zrhoair
  real :: zrs
  real :: zsed
  real :: zszdc1
  real :: zszdc2
  real :: zszdc3
  real :: zszda1
  real :: zszda2
  real :: zszda3
  real :: zszs1
  real :: zszs2
  real :: zszs3
  real :: ztc
  real :: ztref
  real :: zxnewb
  real :: zxnewo
  !
  integer, parameter :: inc = 10  ! number of classes in the size distr.
  real  ,  dimension(inc)  :: rsdmdc
  real  ,  dimension(inc)  :: rsdmda
  !
  !     * work fields for itteration.
  !
  real  ,  dimension(ilg)  :: zlambda
  real  ,  dimension(ilg)  :: xdc
  real  ,  dimension(ilg)  :: xda
  real  ,  dimension(ilg)  :: xs
  real  ,  dimension(ilg)  :: vseddc
  real  ,  dimension(ilg)  :: vsedda
  real  ,  dimension(ilg)  :: vseds
  real  ,  dimension(ilg)  :: zkdc
  real  ,  dimension(ilg)  :: zkda
  real  ,  dimension(ilg)  :: zks
  !
  !     * added work arrays (new) for mass-vector intrinsics.
  !
  real  ,  dimension(ilg)  :: zkndc
  real  ,  dimension(ilg)  :: zknda
  real  ,  dimension(ilg)  :: zkns
  real  ,  dimension(ilg)  :: zckndc
  real  ,  dimension(ilg)  :: zcknda
  real  ,  dimension(ilg)  :: zckns
  real  ,  dimension(ilg)  :: efactdc
  real  ,  dimension(ilg)  :: efactda
  real  ,  dimension(ilg)  :: efacts
  !
  !     * fields for hygroscopic particle properties.
  !
  real, dimension(ilg,ilev) :: awrk
  real, dimension(ilg) :: rsdmss
  !
  integer, dimension(8) :: date_time
  !
  !=================================================================
  !
  !  set parameters
  !
  !=================================================================
  !
  !  quantities needed for all tracers
  !
  zfac = log(0.5) * ztmst     ! ??
  zlambda0 = 0.0000066        ! used to calc. the mean free way path
  ztref = 293.15              ! reference temperature
  zpref = 101325              ! reference pressure
  za = 1.257                  ! a,b and c are constants
  zb = 0.4                    !   needed for the calculation
  zc = - 1.1                  !   of the fall speed
  zmin = 1.e-20               ! lower limit of tracer
  sqrtzpi = sqrt(pi)
  !
  !  coarse mode mineral dust
  !
  zdeltac = 1.2                ! integration interval in micrometers
  rsddensdc = 2.6              ! density of the coarse mode mineral dust aerosols (micm)
  zszdc1 = 2.15                ! sigma
  zszdc2 = 1.9                 ! radius
  zszdc3 = sqrt(2.) * log(zszdc1)!
  zrdcini = 0.02               ! starting point in mu for coarse dust
  !
  !  fine mode mineral dust
  !
  if (phys_options%fine_dust_sed) then
    zdeltaa = 0.4                ! integration interval in micrometers
    rsddensda = 2.6              ! density of the fine mode mineral dust aerosols (micm)
    zszda1 = 2.0                 ! sigma
    zszda2 = 0.39                ! radius
    zszda3 = sqrt(2.) * log(zszda1)!
    zrdaini = 0.2                ! starting point in mu for fine dust
  end if
  !
  !  coarse mode sea salt
  !
  zdeltas = 1.2               ! integration interval in micrometers
  rsddenss = 1.15             ! density of the sea salt aerosols (sscm)
  zszs1 = 2.03                ! sigma
  zszs2 = 3.49                ! radius
  zszs3 = sqrt(2.) * log(zszs1)!
  zrsini = 0.04               ! starting point in mu for sea salt
  !
  !====================================================================
  !
  !  Calculate conversion of hydrophobic aerosol to hydrophylic aerosol
  !  for black and organic carbon.
  !
  !====================================================================
  !
  zdecay = exp(zfac * 1.16e-5)
  do jk = 1,ilev
    do il = il1,il2
      zxnewb = xrow(il,jk,ibco) * zdecay
      zdxtdtb = (zxnewb - xrow(il,jk,ibco))
      zxnewo = xrow(il,jk,ioco) * zdecay
      zdxtdto = (zxnewo - xrow(il,jk,ioco))
      xrow(il,jk,ibco) = xrow(il,jk,ibco) + zdxtdtb
      xrow(il,jk,ibcy) = xrow(il,jk,ibcy) - zdxtdtb
      xrow(il,jk,ioco) = xrow(il,jk,ioco) + zdxtdto
      xrow(il,jk,iocy) = xrow(il,jk,iocy) - zdxtdto
    end do
  end do ! loop 200
  !
  !====================================================================
  !
  !   Calculate the mass in each size bin and the total mass
  !   integrated over the size distribution
  !
  !   sedimentation of particles (stokes-cunningham). 
  !   cgs units are used.
  !
  !====================================================================
  !
  ! coarse mode dust
  !
  zrd = zrdcini
  rsdmsdc = 0.
  dfac = zdeltac/sqrtzpi/zszdc3
  do isd = 1,inc
    z1 = exp( - (log(zrd/zszdc2)/zszdc3) ** 2)
    rsdmdn = z1 * dfac/zrd
    rsdmdc(isd) = 4. * pi/3. * rsddensdc * (zrd * 0.0001) ** 3 * rsdmdn * 0.001
    rsdmsdc = rsdmsdc + rsdmdc(isd)
    zrd = zrd + zdeltac
  end do ! loop 300
  !
  ! accumulation mode dust
  !
  if (phys_options%fine_dust_sed) then
    zrd = zrdaini
    rsdmsda = 0.
    dfac = zdeltaa/sqrtzpi/zszda3
    do isd = 1,inc
      z1 = exp( - (log(zrd/zszda2)/zszda3) ** 2)
      rsdmdn = z1 * dfac/zrd
      rsdmda(isd) = 4. * pi/3. * rsddensda * (zrd * 0.0001) ** 3 * rsdmdn * 0.001
      rsdmsda = rsdmsda + rsdmda(isd)
      zrd = zrd + zdeltaa
    end do ! loop 300
  end if
  !
  !  sea salt
  !    * first, calculate molality of nacl as function of rh 
  !    * get mass fraction of nacl in aerosol droplet from that.
  !    * assume linear mixture of densities in aerosol. 
  !    * this leads to the ratio of wet to dry aerosol radius.
  !
  do jk = 1,ilev
    do il = il1,il2
      awrk(il,jk) = acoef(0)
    end do
  end do ! loop 301
  !
  do ind = 1,6
    do jk = 1,ilev
      do il = il1,il2
        awrk(il,jk) = awrk(il,jk) + acoef(ind) * min(rh(il,jk),rhmax) ** ind
      end do
    end do
  end do ! loop 302
  !
  do jk = 1,ilev
    do il = il1,il2
      atmp = awrk(il,jk) * (ymasna + ymascl)
      afakt = atmp/(1. + atmp)
      adens = afakt * yrhod + (1. - afakt) * yrhow
      aratr = ((yrhod/adens)/afakt) ** (1./3.)
      awrk(il,jk) = yrdry * aratr
    end do
  end do ! loop 303
  !
  !====================================================================
  !
  !  calculate viscosity and mean free path.
  !
  !====================================================================
  !
  afac = 2. * grav * 100./9.
  do jk = 1,ilev - 1
    !
    do il = il1,il2
      p = shj(il,jk) * pressg(il)
      ztc = th(il,jk) - 273.15
      zeta = (1.718 + 0.0049 * ztc - 0.000012 * ztc * ztc) * 0.0001
      zlambda(il) = zlambda0 * zpref/p * th(il,jk)/ztref
      zrhoair = p/rgas/th(il,jk)/1000.
      zkdc(il) = afac * (rsddensdc - zrhoair)/zeta  ! coarse dust 
      zks(il) = afac * (rsddenss - zrhoair)/zeta    ! coarse sea salt
      !
      xdc(il) = zrdcini
      xs(il) = zrsini
      vseddc(il) = 0.
      vseds(il) = 0.
      rsdmss(il) = 0.
      !
      if (phys_options%fine_dust_sed) then
        zkda(il) = afac * (rsddensda - zrhoair)/zeta ! fine dust
        xda(il) = zrdaini
        vsedda(il) = 0.
      end if
      !
    end do ! loop 310
    !
    ! coarse mode dust
    !
    zrs = zrdcini
    do iv = 1,inc
      cfactdc = rsdmdc(iv) * 0.01
      !
      efactdc(:) = 0.0
      do il = il1,il2
        fact        = 1.e-4/zlambda(il)
        zkndc (il)  = xdc(il) * fact
        zckndc(il)  = zc * zkndc(il)
        efactdc(il) = exp(zckndc(il))
      end do ! loop 312
      !
      do il = il1,il2
        xxd = xdc(il) * xdc(il) * 1.e-8 * (1. + 1./zkndc(il) * (za + zb * efactdc(il)))
        vsd = zkdc(il) * xxd * cfactdc
        vseddc(il) = vseddc(il) + vsd
        xdc(il) = xdc(il) + zdeltac
      end do ! loop 315
      zrs = zrs + zdeltac
    end do ! loop 320
    !
    ! accumulation mode dust
    !
    if (phys_options%fine_dust_sed) then
      zrs = zrdaini
      do iv = 1,inc
        cfactda = rsdmda(iv) * 0.01
        !
        efactda(:) = 0.0
        do il = il1,il2
          fact       = 1.e-4/zlambda(il)
          zknda (il)  = xda(il) * fact
          zcknda(il)  = zc * zknda(il)
          efactda(il) = exp(zcknda(il))
        end do ! loop 312
        !
        do il = il1,il2
          xxd = xda(il) * xda(il) * 1.e-8 * (1. + 1./zknda(il) * (za + zb * efactda(il)))
          vsd = zkda(il) * xxd * cfactda
          vsedda(il) = vsedda(il) + vsd
          xda(il) = xda(il) + zdeltaa
        end do ! loop 315
        zrs = zrs + zdeltaa
      end do ! loop 320
    end if
    !
    ! coarse mode sea salt
    !
    zrs = zrsini
    sfac = zdeltas/sqrtzpi/zszs3
    do iv = 1,inc
      efacts(:) = 0.0
      do il = il1,il2
        fact       = 1.e-4/zlambda(il)
        zkns (il)  = xs(il) * fact
        zckns(il)  = zc * zkns(il)
        efacts(il) = exp(zckns(il))
      end do ! loop 312
      !
      do il = il1,il2
        z2 = exp( - (log(zrs/awrk(il,jk + 1))/zszs3) ** 2)
        rsdmsn = z2 * sfac/zrs
        rsdms = 4. * pi/3. * rsddenss * (zrs * 0.0001) ** 3 &
                * rsdmsn * 0.001
        rsdmss(il) = rsdmss(il) + rsdms
        cfacts = rsdms * 0.01
        !
        xxs = xs(il) * xs(il) * 1.e-8 * (1. + 1./zkns(il) * (za + zb * efacts(il)))
        vss = zks(il) * xxs * cfacts
        vseds(il) = vseds(il) + vss
        xs(il) = xs(il) + zdeltas
      end do ! loop 315
      zrs = zrs + zdeltas
    end do ! loop 320
    !
    !====================================================================
    !
    !   Calculate representative sedimentation velocities
    !   for mineral dust and sea salt (in si-units).
    !   Note that fact1,fact2 and their use in determining xaddrow
    !   changes are commented out, since the operation is a shift
    !   in mass and thus the column-integral remains unaffected.
    !   The lines are left in for reference.
    !
    !====================================================================
    !
    do il = il1,il2
      zdp1 = dshj(il,jk)
      zdp2 = dshj(il,jk + 1)
      !       fact1=dshj(il,jk)*pressg(il)/grav
      !       fact2=dshj(il,jk+1)*pressg(il)/grav
      !
      if (jk == 1) then
        zdz = rgas * th(il,jk)/grav * (log(shj(il,1)/shtj1(il)))
      else
        zdz = rgas * th(il,jk)/grav * (log(shj(il,jk + 1)/shj(il,jk)))
      end if
      !
      ! coarse mode dust
      !
      vsrdc = vseddc(il)/rsdmsdc
      zmass = xrow(il,jk,iduc)
      if (zmass <= zmin) then
        zsed = 0.
      else
        zsed = zmass * vsrdc/zdz
        zsed = min(zsed,zmass/ztmst)
        xrow(il,jk,iduc) = xrow(il,jk,iduc) - zsed * ztmst
        xrow(il,jk + 1,iduc) = xrow(il,jk + 1,iduc) + zsed * ztmst * zdp1/zdp2
      end if
      !
      ! fine mode dust
      !
      if (phys_options%fine_dust_sed) then
        vsrda = vsedda(il)/rsdmsda
        zmass = xrow(il,jk,idua)
        if (zmass <= zmin) then
          zsed = 0.
        else
          zsed = zmass * vsrda/zdz
          zsed = min(zsed,zmass/ztmst)
          xrow(il,jk,idua) = xrow(il,jk,idua) - zsed * ztmst
          xrow(il,jk + 1,idua) = xrow(il,jk + 1,idua) + zsed * ztmst * zdp1/zdp2
        end if 
      end if     
      !
      ! coarse mode sea salt
      !
      vsrs = vseds(il)/rsdmss(il)
      zmass = xrow(il,jk,issc)
      if (zmass <= zmin) then
        zsed = 0.
      else
        zsed = zmass * vsrs/zdz
        zsed = min(zsed,zmass/ztmst)
        xrow(il,jk,issc) = xrow(il,jk,issc) - zsed * ztmst
        xrow(il,jk + 1,issc) = xrow(il,jk + 1,issc) + zsed * ztmst * zdp1/zdp2
      end if
    end do ! loop 330
  end do ! loop 350
  !
  return
end subroutine xtsink3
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
!! Changes made before git 2018 and git version control can be found \ref xtsink3_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file 
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!! 
!!<table> 
!!<caption id="xtsink3_change_log">Changelog for xtsink3</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>			<th>User</th>				<th><b>Comments</b></th>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>May. 24/2017</td>		<td>M. Lazare</td>			<td>For conversion to xc40 supercomputer:									<br>
!!									    <ul><li>Replace ibm intrinsics by generic for portability.						</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Dec. 18/2007</td>		<td>M. Lazare</td>			<td>New version for gcm15g:											<br> 
!!										    Pass in "adelt" from physics as ztmst and use directly, rather than passing in delt and forming ztmst=2.	</br>
!!										    *delt inside.												</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Nov. 23/2006</td>		<td>M. Lazare</td>			<td>Previous version xtsink2 for gcm15f:									<br>
!!										    Add 32-bit calls to ibm vector libraries for the exp intrinsic (controlled by the value of "machine" 	<br>
!!										    ("machtyp" common block had to be added).									</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jun. 19/2006</td>		<td>M. Lazare</td>			<td>New version for gcm15f:											<br>
!!									    <ul><li>Use variable instead of constant in intrinsics such as "max", so that can compile in 32-bit mode 		</br>
!!										    with real(8).												</li>
!!										<li>Work arrays now local.									 </li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jan. 25/2004</td>		<td>M. Lazare</td>			<td>Previous version xtsink (up to gcm15e).									</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Aug. 1991</td>		<td>J. Feichter</td>		<td>Uni/hamburg													</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jan. 1995</td>		<td>U. Schlese</td>			<td>dkrz-hamburg												</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>
