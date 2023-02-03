!> \file
!>\brief Longwave radiative transfer calculation with no subgrid-scale horizontal variability.
!!
!! @author Jiangnan Li
!
subroutine lwtran_mcica2(fut, fdt, &
                         slwf, tauc, omc, gc, fl, taual, &
                         taug, bf, bst, urbf, dbf, em0t, &
                         cld, nct, lev1, cut, itile, &
                         il1, il2, ilg, lay, lev, ntile)
  !
  !     * jun 02,2015 - m.lazare/ new version for gcm19:
  !     *               j.cole:   - add tiled radiation calculations
  !     *                           (ie "fut","fdt"), under control of
  !     *                           "itilrad".
  !     * feb 11,2009 - j.cole.  previous version lwtran_mcica2 for gcm15h
  !     *                        through gcm18:
  !     * feb 20/2007 - j. cole. previous version lwtran_mcica for gcm15g:
  !     *                        - update to match lwtran2, automatic arrays.
  !     *                        - used petri's hard work and modified to
  !     *                          suit my version. no longer has subcolumns,
  !     *                          works on only one subcolumn per gcm
  !     *                          column.
  !     * may 31/2004 - p.raisanen:
  !
  !     this code version has been updated for mcica radiation calculations
  !
  !       - clear-sky fluxes are calculated using mean profiles for the gcm
  !         column, but cloudy-sky fluxes are calculated separately
  !         for nsub subcolumns and then averaged. it is assumed that
  !         there are equally many subcolumns for each gcm column il1...il2.
  !
  !       - treatment of cloud overlap and horizontal variability eliminated.
  !         cloud fraction for subcolumns (cldsub) is still included as
  !         input, but the code assumes it is either 0 or 1.
  !
  !
  !     * feb 04,2004 - j.li, m.lazare.
  !----------------------------------------------------------------------
  !     calculation of longwave radiative transfer using absorption
  !     approximation, but including corrections for scattering
  !     (unperturbed + backward scattering effect +  forward scattering
  !      effect + internal scattering effect  (li and fu, jas 2000)
  !----------------------------------------------------------------------
  !     fu:      upward infrared flux
  !     fd:      downward infrared flux
  !    fut:      tiled upward   infrared flux
  !    fdt:      tiled downward infrared flux
  !     slwf:    input solar flux at model top level for each band
  !     taucsub: cloud subcolumn optical depth for the infrared
  !     omcsub:  cloud subcolumn single scattering albedo times optical
  !              depth
  !     gcsub:   cloud subcolumn asymmetry factor times omci
  !     flsub:   square of cloud subcolumn asymmetry factor
  !     taual:   aerosol optical depth for the infrared
  !     taug:    gaseous optical depth for the infrared
  !     bf:      blackbody intensity integrated over each band at each
  !              level in units w / m^2 / sr. therefor a pi factor needed
  !              for flux
  !     bst:     the blackbody intensity for each tiled surface.
  !     urbf:    u times the difference of log(bf) for two neighbor
  !              levels used for exponential source function
  !     dbf:     difference of bf for two neighbor levels used for
  !              linear source function
  !     em0t:    surface emission for each tiled surface
  !     cldsub:  subcolumn cloud fraction (assumed to be 0 or 1)
  !     scatbk:  backward scattering
  !     scatfw:  forward scattering
  !     scatsm:  internal scattering
  !     taum:    taum(1) a factor related to tau in zeta factor for
  !              linear source term; taum(2) the cumulated taum(1) for
  !              subgrid variability calculation
  !     xu:      the emission part in the upward flux transmission
  !              (li, 2002 jas p3302)
  !     xd:      the emission part in the downward flux transmission
  !     dtr:     direct transmission
  !     nctsub:  the highest cloud top level for subcolumns
  !     maxc:    minimum value of nct for all columns and subcolumns
  !     nsub:    number of subcolumns per gcm column
  !     nsubmx:  maximum number of subcolumns per gcm column
  !----------------------------------------------------------------------
  implicit none
  real, intent(in) :: cut
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: lay  !< Number of vertical layers \f$[unitless]\f$
  integer, intent(in) :: lev  !< Number of vertical levels plus 1 \f$[unitless]\f$
  integer, intent(in) :: lev1  !< Vertical level at which pressure becomes greater than 1 hPa \f$[unitless]\f$
  integer, intent(in) :: ntile  !< Number of surface tiles in an atmospheric column \f$[unitless]\f$
  !
  real, intent(inout), dimension(ilg,ntile,2,lev) :: fut !< Tiled upward infrared flux \f$[W/m^2]\f$
  real, intent(inout), dimension(ilg,ntile,2,lev) :: fdt !< Tiled downward infrared flux \f$[W/m^2]\f$
  real, intent(in), dimension(ilg) :: slwf !< Input solar flux at model top level \f$[W/m^2]\f$
  real, intent(in), dimension(ilg,lay) :: tauc !< Cloud optical depth \f$[1]\f$
  real, intent(in), dimension(ilg,lay) :: omc !< Cloud single sacttering albedo \f$[1]\f$
  real, intent(in), dimension(ilg,lay) :: gc !< Cloud symmetry factor \f$[1]\f$
  real, intent(in), dimension(ilg,lay) :: fl !< Cloud optical depth scaling factor \f$[1]\f$
  real, intent(in), dimension(ilg,lay) :: taual !< Aerosol optical depth \f$[1]\f$
  real, intent(in), dimension(ilg,lay) :: taug !< Gaseous optical depth \f$[1]\f$
  real, intent(in), dimension(ilg,lev) :: bf !< Blackbody intensity integrated over each
  real, intent(in), dimension(ilg,lay) :: urbf !< Diffuse factor times the difference of
  real, intent(in), dimension(ilg,lay) :: dbf !< Difference of bf for two neighbor levels
  real, intent(in), dimension(ilg,lay) :: cld !< Cloud fraction \f$[1]\f$
  real, intent(in), dimension(ilg,ntile) :: bst !< Tiled blackbody intensity integrated over
  real, intent(in), dimension(ilg,ntile) :: em0t !< Tiled surface emisivity \f$[1]\f$
  integer, intent(in), dimension(ilg,ntile) :: itile !< Surface tile number \f$[1]\f$

  real :: cow
  real :: dtr2
  real :: embk
  real :: epsd
  real :: epsu
  integer :: i
  integer :: k
  integer :: km1
  integer :: kp1
  integer :: l1
  integer :: l2
  integer :: m
  integer :: maxc
  real :: rtaul1
  real :: sf
  real :: ssalb
  real :: tau2
  real :: taudtr
  real :: taul1
  real :: taul2
  real :: ubeta
  real :: w
  real :: wgrcow
  real :: x
  real :: zeta
  real, dimension(ilg,2,lay) :: scatsm
  real, dimension(ilg,2,lay) :: taum
  real, dimension(ilg,2,lay) :: xd
  real, dimension(ilg,2,lay) :: xu
  real, dimension(ilg,2,lay) :: dtr
  integer, intent(in), dimension(ilg) :: nct !< Highest cloud level \f$[1]\f$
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
  !     * internal work arrays.
  !
  real, dimension(ilg,lay) :: emisw
  real, dimension(ilg,lay) :: scatbk
  real, dimension(ilg,lay) :: scatfw
  real, dimension(ilg,ntile) :: embst
  real, dimension(ilg,ntile) :: abse0t
  real, dimension(ilg,2,lev) :: fd
  real, dimension(ilg,2,lev) :: fu
  !
  real, parameter :: ru = 1.6487213
  !=======================================================================
  !
  !-------------------
  ! initializations
  !-------------------
  !
  l1 =  lev1
  l2 =  lev1 + 1

  do k = l1, lev
    do i = il1,il2
      fu(i,2,k) = 0.
      fd(i,2,k) = 0.
    end do ! loop 20
  end do ! loop 10
  do k = lev1,lev
    do m = 1, ntile
      do i = il1, il2
        fdt(i,m,1,k) = 0.0
        fut(i,m,1,k) = 0.0
        fdt(i,m,2,k) = 0.0
        fut(i,m,2,k) = 0.0
      end do ! i
    end do ! m
  end do ! k

  do m = 1, ntile
    do i = il1, il2
      if (itile(i,m) > 0) then
        embst(i,m)  = em0t(i,m) * bst(i,m)
        abse0t(i,m) = 1.0 - em0t(i,m)
      end if
    end do ! i
  end do ! m
  !
  !----------------------------------------------------------------------
  !     calculate the downward fluxes first without scattering
  !     combine the optical properties for the infrared,
  !     1, aerosol + gas; 2, cloud + aerosol + gas.
  !     fd (fu) is down (upward) flux.
  !     gaussian integration and diffusivity factor, ru (li jas 2000)
  !     above maxc, exponential source function is used
  !     below maxc, linear source function is used
  !----------------------------------------------------------------------
  !
  !----------------------------------------------------------------------
  ! computation of clear-sky downward fluxes using exponential source
  ! function
  !----------------------------------------------------------------------

  l1 =  lev1
  l2 =  lev1 + 1

  maxc = lev

  do i = il1, il2
    fd(i,1,lev1) =  slwf(i)
    maxc         =  min (nct(i), maxc)
  end do ! loop 100
  !
  do k = l2, lev
    km1 = k - 1
    do i = il1, il2
      taul1                   =  taual(i,km1) + taug(i,km1)
      rtaul1                  =  taul1 * ru
      dtr(i,1,km1)            =  exp ( - rtaul1)
      ubeta                   =  urbf(i,km1) / (taul1 + 1.e-20)
      epsd                    =  ubeta + 1.0
      epsu                    =  ubeta - 1.0
      !
      if (abs(epsd) > 0.001) then
        xd(i,1,km1)          = (bf(i,k) - bf(i,km1) * &
                               dtr(i,1,km1)) / epsd
      else
        xd(i,1,km1)          =  rtaul1 * bf(i,km1) * dtr(i,1,km1)
      end if
      !
      if (abs(epsu) > 0.001) then
        xu(i,1,km1)           = (bf(i,k) * dtr(i,1,km1) - &
                                bf(i,km1)) / epsu
      else
        xu(i,1,km1)           =  rtaul1 * bf(i,k) * dtr(i,1,km1)
      end if
      !
      fd(i,1,k)               =  fd(i,1,km1) * dtr(i,1,km1) + &
                                xd(i,1,km1)
    end do ! loop 120
  end do ! loop 110
  do k = lev1,lev
    do m = 1, ntile
      do i = il1, il2
        if (itile(i,m) > 0) then
          fdt(i,m,1,k) = fd(i,1,k)
        end if
      end do ! i
    end do ! m
  end do ! k

  !----------------------------------------------------------------------
  ! computation of clear-sky upward fluxes
  !----------------------------------------------------------------------

  do m = 1, ntile
    do i = il1,il2
      if (itile(i,m) > 0) then
        fut(i,m,1,lev) = embst(i,m) + abse0t(i,m) * fdt(i,m,1,lev)
      end if
    end do ! i
  end do ! m

  do k = lev - 1, l1, - 1
    kp1 = k + 1
    do m = 1, ntile
      do i = il1,il2
        if (itile(i,m) > 0) then
          fut(i,m,1,k)     = fut(i,m,1,kp1) * dtr(i,1,k) + &
                             xu(i,1,k)
        end if
      end do ! i
    end do ! m
  end do ! k

  !----------------------------------------------------------------------
  ! all-sky downward fluxes above the highest cloud top
  !----------------------------------------------------------------------

  do i = il1,il2
    fd(i,2,l1)               = slwf(i)
  end do ! loop 400

  do k = l2, lev
    do i = il1,il2
      if (k <= nct(i)) then
        fd(i,2,k)            = fd(i,1,k)
      end if
    end do ! loop 420
  end do ! loop 410

  !----------------------------------------------------------------------
  !     add the layers downward from the highest cloud layer to the
  !     surface. determine the xu for the upward path.
  !     using exponential source function also for all sky flux in cloud
  !     free layers.
  !----------------------------------------------------------------------
  !
  do k = maxc + 1, lev
    km1 = k - 1
    do i = il1, il2
      if (k > nct(i)) then
        if (cld(i,km1) < cut) then
          fd(i,2,k)           =  fd(i,2,km1) * dtr(i,1,km1) + &
                                xd(i,1,km1)
        else
          taul2               =  tauc(i,km1) + taug(i,km1)
          ssalb               =  omc(i,km1) / taul2
          sf                  =  ssalb * fl(i,km1)
          w                   = (ssalb - sf) / (1.0 - sf)
          cow                 =  1.0 - w
          taum(i,1,km1)       = (cow * taul2 * (1.0 - sf) + &
                                taual(i,km1)) * ru
          zeta                =  dbf(i,km1) / taum(i,1,km1)
          tau2                =  taum(i,1,km1) + taum(i,1,km1)
          !
          dtr(i,2,km1)        =  exp( - taum(i,1,km1))
          dtr2                =  exp( - tau2)
          emisw(i,km1)        =  zeta * (1.0 - dtr(i,2,km1))
          embk                =  dtr2 - 1.0
          !
          xd(i,2,km1)         =  bf(i,k) - bf(i,km1) * &
                                dtr(i,2,km1) - emisw(i,km1)
          xu(i,2,km1)         =  bf(i,km1) - bf(i,k) * &
                                dtr(i,2,km1) + emisw(i,km1)
          !
          wgrcow              =  w * gc(i,km1) / cow
          taudtr              =  taum(i,1,km1) * dtr(i,2,km1)
          scatfw(i,km1)       =  wgrcow * taudtr
          scatbk(i,km1)       =  0.5 * wgrcow * (dtr2 - 1.0)
          !
          x                   =  wgrcow * (2.0 * emisw(i,km1) + &
                                (0.5 * embk - taudtr) * zeta)
          scatsm(i,1,km1)     =  - scatbk(i,km1) * bf(i,k) - &
                                scatfw(i,km1) * bf(i,km1) - x
          scatsm(i,2,km1)     =  - scatbk(i,km1) * bf(i,km1) - &
                                scatfw(i,km1) * bf(i,k) + x
          fd(i,2,k)           =  fd(i,2,km1) * dtr(i,2,km1) + &
                                xd(i,2,km1)
        end if
      end if
    end do ! loop 440
  end do ! loop 430
  do k = l1,lev
    do m = 1, ntile
      do i = il1, il2
        if (itile(i,m) > 0) then
          fdt(i,m,2,k) = fd(i,2,k)
        end if
      end do ! i
    end do ! m
  end do ! k

  !----------------------------------------------------------------------
  ! computation of all-sky upward fluxes
  !----------------------------------------------------------------------
  ! initialization for surface
  !----------------------------------------------------------------------
  k = lev - 1
  do m = 1, ntile
    do i = il1, il2
      if (itile(i,m) > 0) then
        fut(i,m,2,lev) = embst(i,m) + abse0t(i,m) * fdt(i,m,2,lev)
      end if
    end do ! i
  end do ! m

  !----------------------------------------------------------------------
  !     add the layers upward from the first layer to maxc
  !     scattering effect for upward path is included
  !----------------------------------------------------------------------
  !
  do k = lev - 1, maxc, - 1
    kp1 = k + 1
    do m = 1, ntile
      do i = il1, il2
        if (itile(i,m) > 0) then
          if (k >= nct(i)) then
            if (cld(i,k) < cut) then
              fut(i,m,2,k) =  fut(i,m,2,kp1) * dtr(i,1,k) + &
                             xu(i,1,k)
            else
              fut(i,m,2,k) =  fut(i,m,2,kp1) * &
                             (dtr(i,2,k) + scatfw(i,k)) + &
                             fdt(i,m,2,k) * scatbk(i,k) + &
                             scatsm(i,2,k) + xu(i,2,k)
            end if
          end if
        end if
      end do ! i
    end do ! m
  end do ! k
  !
  !----------------------------------------------------------------------
  !     add the layers upward above the highest cloud to the toa, no
  !     scattering
  !----------------------------------------------------------------------
  !
  do k = lev - 1, l1, - 1
    kp1 = k + 1
    do m = 1, ntile
      do i = il1, il2
        if (itile(i,m) > 0) then
          if (kp1 <= nct(i)) then
            fut(i,m,2,k) = fut(i,m,2,kp1) * dtr(i,1,k) + &
                           xu(i,1,k)
          end if
        end if
      end do ! i
    end do ! m
  end do ! k
  !
  !----------------------------------------------------------------------
  !     scattering effect for downward path in from maxc to the surface
  !----------------------------------------------------------------------
  !
  do k = maxc + 1, lev
    km1 = k - 1
    do m = 1, ntile
      do i = il1, il2
        if (itile(i,m) > 0) then
          if (km1 >= nct(i)) then
            if (cld(i,km1) < cut) then
              fdt(i,m,2,k) = fdt(i,m,2,km1) * dtr(i,1,km1) + &
                             xd(i,1,km1)
            else
              fdt(i,m,2,k) = fdt(i,m,2,km1) * &
                             (dtr(i,2,km1) + scatfw(i,km1)) + &
                             fut(i,m,2,k) * scatbk(i,km1) + &
                             scatsm(i,1,km1) + xd(i,2,km1)
            end if
          end if
        end if
      end do ! i
    end do ! m
  end do ! k
  !

  return
end subroutine lwtran_mcica2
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
!! Changes made before git 2018 and git version control can be found \ref lwtran_mcica2_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file 
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!! 
!!<table> 
!!<caption id="lwtran_mcica2_change_log">Changelog for lwtran_mcica2</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>			<th>User</th>				<th><b>Comments</b></th>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jun. 02,2015</td>		<td>M. Lazare <br> J. Cole</td>		<td>New version for gcm19:										<br>
!!									    <ul><li>Add tiled radiation calculations (ie "fut","fdt"), under control of "itilrad".			</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Feb. 11,2009</td>		<td>J. Cole</td>			<td>Previous version lwtran_mcica2 for gcm15h through gcm18:						</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Feb. 20/2007</td>		<td>J.  Cole</td>			<td>Previous version lwtran_mcica for gcm15g:								<br>
!!									    <ul><li>Update to match lwtran2, automatic arrays.								</li>
!!										<li>Used Petri's hard work and modified to suit my version.						<br>
!!										    No longer has subcolumns, works on only one subcolumn per gcm column.				</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>May 31/2004</td>		<td>P. Raisanen</td>			<td>This code version has been updated for mcica radiation calculations.					<br>
!!									    <ul><li>Clear-sky fluxes are calculated using mean profiles for the gcm column, but cloudy-sky fluxes are 		<br>
!!										    calculated separately for nsub subcolumns and then averaged.						<br>
!!										    It is assumed that there are equally many subcolumns for each gcm column il1...il2.				</li>
!!										<li>Treatment of cloud overlap and horizontal variability eliminated.						<br>
!!										    Cloud fraction for subcolumns (cldsub) is still included as input, but the code assumes it is either 0 or 1.</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Feb. 04,2004</td>		<td>J. Li <br> M. Lazare</td>		<td>Calculation of longwave radiative transfer using absorption approximation, but including corrections for 	     <br>
!!										    scattering (unperturbed + backward scattering effect +  forward scattering effect + internal scattering effect   <br>
!!										    (li and fu, jas 2000)											</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>
