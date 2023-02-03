!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine hinesgw3 (ug,vg,th,tsg,pressg,sgj,shj,shxkj,dsgj, &
                     radj,utendgw,vtendgw,heat,diffco,urms, &
                     rgas,rgocp,ilev,il1,il2,ilg,nazmth)
  !
  !     ********************************************************************
  !     * this routine calculates the horizontal wind tendencies,
  !     * diffusion coefficient and heating rate using the doppler spread
  !     * gwd parameterization of hines (jastp,97).
  !     ********************************************************************

  !     * jun 27, 2006 - m.lazare.   new version for gcm15f based on hinesgw2:
  !     *                           - replace constants by variables in
  !     *                             intrinsic calls such as "MAX" to
  !     *                             enable compiling in 32-bits with real(8).
  !     *                           - work arrays are now local to the
  !     *                             routine, ie not passed in with
  !     *                             "WRK" pointers.
  !     * author - c.mclandress nov. 29/99 (based on gwdords2; all hines input
  !     *                                   parameters are specified here)
  !     *                                  this is the previous version hinewgw2.
  !     * modifications:
  !     *   c.mcl (aug. 25/99) - options to use latitudinally-dependent
  !     *                        horizontal wavenumber used by manzini &
  !     *                        mcfarlane (jgr,98); gaussian-shaped
  !     *                        rms wind with max at equator
  !     *                        new routines with correct heating as well as
  !     *                        nonzero m_min for different slopes are used)

  implicit none
  real :: bvfreq_min
  real :: dttdsf
  real :: hscal
  integer :: i
  integer :: ierror
  integer :: jilev
  integer :: jilg
  integer :: l
  integer :: n
  integer, intent(in) :: nazmth
  real :: ratio

  !     * input variables and arrays:

  integer, intent(in) :: ilev   !< Number of vertical levels \f$[unitless]\f$
  integer, intent(in) :: il1   !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2   !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilg   !< Total number of atmospheric columns \f$[unitless]\f$
  real, intent(in) :: rgas   !< Ideal gas constant for dry air \f$[J kg^{-1} K^{-1}]\f$
  real, intent(in) :: rgocp   !< Ideal gas constant divided by heat capacity for dry air \f$[unitless]\f$
  real :: grav !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: ug !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: vg !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: th !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: tsg !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: sgj   !< Eta-level for mid-point of the momentum layer \f$[unitless]\f$
  real, intent(in), dimension(ilg,ilev) :: shj   !< Eta-level for mid-point of thermodynamic layer \f$[unitless]\f$
  real, intent(in), dimension(ilg,ilev) :: shxkj !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg,ilev) :: dsgj   !< Thickness of momentum layers in eta coordinates \f$[unitless]\f$
  real, intent(in), dimension(ilg) :: pressg   !< Surface pressure \f$[Pa]\f$
  !
  !     * arrays passed through call to physics are native real.
  !
  real, intent(in), dimension(ilg) :: radj   !< Latitude \f$[radians]\f$

  !     * input/output arrays:

  real, intent(inout), dimension(ilg,ilev) :: utendgw !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: vtendgw !< Variable description\f$[units]\f$

  !     * output arrays:
  !     * heat   = gw heating rate (degk/s)
  !     * diffco = gw diffusion coefficient (m^2/s)
  !     * urms   = total rms gw horizontal wind (m/s)

  real, intent(out), dimension(ilg,ilev) :: heat !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg,ilev) :: diffco !< Variable description\f$[units]\f$
  real, intent(out), dimension(ilg,ilev) :: urms !< Variable description\f$[units]\f$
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


  !     * work arrays (defined here using dimensions specified in
  !     * the parameter statements: make sure that jilg and jilev
  !     * are same as ilg and ilev)

  !      integer  :: jilg, jilev, nazmth
  !      parameter  ( jilg = $i$, jilev = $l$, nazmth = 8)
  !      parameter(nazmth = 8)
  ! ccc      logical :: lodrag(ilg),
  ! ccc     1        lodragil(ilg,ilev), lodo_alpha(ilg,nazmth)
  integer, dimension(ilg) :: lodrag
  integer, dimension(ilg,ilev) :: lodragil
  integer, dimension(ilg,nazmth) :: lodo_alpha
  real, dimension(ilg,ilev,nazmth) :: m_alpha
  real, dimension(ilg,ilev,nazmth) :: sigma_alpha
  real, dimension(ilg,ilev,nazmth) :: sigsqh_alpha
  real, dimension(ilg,ilev) :: bvfreq
  real, dimension(ilg,ilev) :: density
  real, dimension(ilg,ilev) :: utdsp
  real, dimension(ilg,ilev) :: vtdsp
  real, dimension(ilg,ilev) :: flux_u
  real, dimension(ilg,ilev) :: flux_v
  real, dimension(ilg,ilev) :: visc_mol
  real, dimension(ilg,ilev) :: alt
  real, dimension(ilg,nazmth) :: ak_alpha
  real, dimension(ilg,nazmth) :: k_alpha
  real, dimension(ilg,nazmth) :: mmin_alpha
  real, dimension(ilg,nazmth) :: i_alpha
  real, dimension(ilg,nazmth) :: v_alpha
  real, dimension(ilg,nazmth) :: specfac
  real, dimension(ilg) :: rmswind
  real, dimension(ilg) :: ub
  real, dimension(ilg) :: vb
  real, dimension(ilg) :: densb
  real, dimension(ilg) :: bvfb

  real, dimension(ilg) :: wrk1
  real, dimension(ilg) :: wrk2
  real, dimension(nazmth) :: wrk3

  !     * flags to control printout:
  !     * ifl     = flag indicating first call to this routine ("SAVE" it)
  !     * nmessg  = unit number for printed messages.
  !     * iprnt0  = 1 to print out basic parameters (slope, f1, etc)
  !     * iprnt1  = 1 to print out hines arrays (drag, flux, ...)
  !     * iprnt2  = 1 to print out hines arrays (m_alpha, v_alpha, ...)

  integer  :: ifl
  integer  :: nmessg
  integer  :: iprnt0
  integer  :: iprnt1
  integer  :: iprnt2
  data  ifl / 0 /, nmessg / 6 /
  data  iprnt0 / 1 /, iprnt1 / 0 /, iprnt2 / 0 /
  save  ifl

  !     * input constants for hines scheme:
  !     * levbot     = index of launch level (e.g. levbot=ilev).
  !     * levtop     = index of top level of gwd calculation (e.g. levtop=1)
  !     * rmscon     = root mean square gravity wave wind (m/s) at launch height.
  !     * naz        = number of horizontal azimuths used (4, 8, 12 or 16)
  !     *              (naz <= nazmth)
  !     * slope      = slope of incident vertical wavenumber spectrum
  !     *              (code set up presently for slope 1., 1.5 or 2.).
  !     * f1         = "fudge factor" used in calculation of trial value of
  !     *              azimuthal cutoff wavenumber m_alpha (1.2 <= f1 <= 1.9).
  !     * f2         = "fudge factor" used in calculation of maximum
  !     *              permissible instabiliy-induced cutoff wavenumber
  !     *              m_sub_m_turb (0.1 <= f2 <= 1.4).
  !     * f3         = "fudge factor" used in calculation of maximum
  !     *              permissible molecular viscosity-induced cutoff wavenumber
  !     *              m_sub_m_mol (0.1 <= f2 <= 1.4).
  !     * f5         = "fudge factor" used in calculation of heating rate
  !     *              (1 <= f5 <= 3).
  !     * f6         = "fudge factor" used in calculation of turbulent
  !     *              diffusivity coefficient.
  !     * kstar      = typical gravity wave horizontal wavenumber (1/m)
  !     *              used in calculation of m_sub_m_turb (real #).
  !     * m_min      = minimum allowable cutoff vertical wavenumber, eg 1/(3km)
  !     *              m_min can only be nonzero for slope=1 (real #).
  !     * icutoff    = 1 to exponentially damp off gwd, heating and diffusion
  !     *              arrays above alt_cutoff; otherwise arrays not modified.
  !     * alt_cutoff = altitude in meters above which exponential decay applied.
  !     * smco       = smoother used to smooth cutoff vertical wavenumbers
  !     *              and total rms winds before calculating drag or heating.
  !     *              (==> a 1:smco:1 stencil used; smco >= 1.).
  !     * nsmax      = number of times smoother applied ( >= 1),
  !     *            = 0 means no smoothing performed.
  !     * iheatcal   = 1 to calculate heating rates and diffusion coefficient.
  !     *            = 0 means only drag and flux calculated.

  integer  :: levbot
  integer  :: levtop
  integer  :: naz
  integer  :: iheatcal
  integer  :: icutoff
  integer  :: nsmax
  real     :: rmscon
  real     :: kstar
  real     :: m_min
  real     :: slope
  real     :: k_min
  real     :: k_max
  real     :: f1
  real     :: f2
  real     :: f3
  real     :: f5
  real     :: f6
  real     :: alt_cutoff
  real     :: smco
  real     :: rms_equator
  real     :: rms_width
  logical  :: variable_k
  logical  :: variable_rms
  !
  data bvfreq_min /0.001/
  !-----------------------------------------------------------------------
  !
  !     * specify constants needed for hines gwd calculations.
  !
  grav = 9.80616
  jilg = ilg
  jilev = ilev
  levbot = ilev
  levtop = 1
  rmscon = 1.5
  rms_equator = 1.5
  rms_width = 15. * (3.141593/180.)
  naz    = 8
  slope  = 1.
  f1     = 1.5
  f2     = 0.3
  f3     = 1.0
  f5     = 1.0
  f6     = 0.25
  m_min  = 1./3.e3
  k_min  = 1.e-5
  k_max  = 1.e-4
  kstar  = 5.e-6
  icutoff    = 0
  alt_cutoff = 105.e3
  smco       = 2.0
  nsmax      = 2
  iheatcal   = 0
  ! ---------- uncomment following line for diffusion coeff calculation
  !      iheatcal   = 1
  ! -----------------------------------------------
  variable_rms = .false.
  variable_k   = .false.

  !     * print out hines parameters at first call if requested

  if (iprnt0 == 1 .and. ifl == 0) then
    write (nmessg,6000)
6000 format (/' Input parameters for subroutine HINESGW2:')
    write (nmessg, * )  '  RMSCON = ', rmscon
    if (variable_rms) then
      write (nmessg, * )  '  RMS_EQUATOR = ', rms_equator
      write (nmessg, * )  '  RMS_WIDTH   = ', rms_width
    end if
    write (nmessg, * )  '  SLOPE = ', slope
    write (nmessg, * )  '  NAZ = ', naz
    write (nmessg, * )  '  F1,F2,F3  = ', f1, f2, f3
    write (nmessg, * )  '  F5,F6     = ', f5, f6
    if (variable_k) then
      write (nmessg, * )  '  K_MIN     = ', k_min
      write (nmessg, * )  '  K_MAX     = ', k_max
    end if
    write (nmessg, * )  '  KSTAR     = ', kstar
    write (nmessg, * )  '  M_MIN     = ', m_min
    if (icutoff == 1) then
      write (nmessg, * ) '  Drag exponentially damped above ', &
                          alt_cutoff/1.e3
    end if
    if (iheatcal == 1) then
      write (nmessg, * ) '  Hines diffusion coefficient used'
    end if
    if (nsmax < 1) then
      write (nmessg, * ) '  No smoothing of cutoff wavenumbers, etc'
    else
      write (nmessg, * ) '  Cutoff wavenumbers and sig_t smoothed:'
      write (nmessg, * ) '    SMCO  = ', smco
      write (nmessg, * ) '    NSMAX = ', nsmax
    end if
    ifl = 1
  end if
  !
  !     * check that things are setup correctly
  !
  ierror = 0
  if (naz > nazmth)                                  ierror = 10
  if (smco < 1.)                                     ierror = 40
  if (jilg /= ilg)                                      ierror = 50
  if (jilev /= ilev)                                    ierror = 60
  if (ierror /= 0) then
    !     * if error detected then abort.

    write (nmessg,6010)
    write (nmessg,6020) ierror
6010 format (/' EXECUTION ABORTED IN HINESGW2')
6020 format ('     ERROR FLAG = ',i4)
    stop
  end if

  !     * use latitudinally-dependent or constant rms wind at launch level.

  if (variable_rms) then
    do i = il1,il2
      rmswind(i) = rmscon + &
                   (rms_equator - rmscon) * exp( - (radj(i)/rms_width) ** 2)
    end do ! loop 100
  else
    do i = il1,il2
      rmswind(i) = rmscon
    end do ! loop 105
  end if

  !     * use latitudinally-dependent or constant horizontal wavenumber.
  !     * (radj is latitude in radians)

  if (variable_k) then
    do n = 1,naz
      do i = il1,il2
        k_alpha(i,n) = k_min / ( cos(radj(i)) + k_min/k_max)
      end do
    end do ! loop 120
  else
    do n = 1,naz
      do i = il1,il2
        k_alpha(i,n) = kstar
      end do
    end do ! loop 125
  end if

  !      write(6,*)
  !      write(6,*) 'RADJ'
  !      write(6,*) (radj(i),i=il1,il2)
  !      write(6,*) 'RMS'
  !      write(6,*) (rmswind(i),i=il1,il2)
  !      write(6,*) 'K_ALPHA'
  !      write(6,*) (k_alpha(i,1),i=il1,il2)
  !      write(6,*)

  !     * set molecular viscosity to a negligible value.
  !     * (if the model top is greater than 100 km then the actual
  !     * viscosity coefficient could be specified here.)

  do l = 1,ilev
    do i = il1,il2
      visc_mol(i,l) = 1.5e-5
    end do
  end do ! loop 140

  !     * calculate bv frequency at all points, smooth, and set lower limit.

  do l = 2,ilev
    do i = il1,il2
      dttdsf = (th(i,l)/shxkj(i,l) - th(i,l - 1)/ &
               shxkj(i,l - 1))/(shj(i,l) - shj(i,l - 1))
      dttdsf = min(dttdsf, - 5./sgj(i,l))
      bvfreq(i,l) = sqrt( - dttdsf * sgj(i,l) * (sgj(i,l) ** rgocp)/rgas) &
                    * grav/tsg(i,l)
    end do
  end do ! loop 160
  do l = 1,ilev
    do i = il1,il2
      if (l == 1) then
        bvfreq(i,l) = bvfreq(i,l + 1)
      end if
      if (l > 1) then
        ratio = 5. * log(sgj(i,l)/sgj(i,l - 1))
        bvfreq(i,l) = (bvfreq(i,l - 1) + ratio * bvfreq(i,l)) &
                      /(1. + ratio)
      end if
      bvfreq(i,l) = max(bvfreq(i,l), bvfreq_min)
    end do
  end do ! loop 170

  !     * calculate geometric altitude and density.

  do i = il1,il2
    hscal = rgas * tsg(i,ilev) / grav
    density(i,ilev) = sgj(i,ilev) * pressg(i) / (grav * hscal)
    alt(i,ilev) = 0.
  end do ! loop 180
  do l = ilev - 1,1, - 1
    do i = il1,il2
      hscal = rgas * tsg(i,l) / grav
      alt(i,l) = alt(i,l + 1) + hscal * dsgj(i,l) / sgj(i,l)
      density(i,l) = sgj(i,l) * pressg(i) / (grav * hscal)
      ! ccc        if (density(i,l)<0.) then
      ! ccc           write(6,*) "#### DENSITY(I,L) is lt 0."
      ! ccc           write(6,*) "#### i,l,DENSITY(I,L)",i,l,density(i,l)
      ! ccc           write(6,*) "####","SGJ(I,L),PRESSG(I),HSCAL"
      ! ccc           write(6,*) "####",sgj(i,l),pressg(i),hscal
      ! ccc           write(6,*) "####","TSG(I,L),RGAS,grav"
      ! ccc           write(6,*) "####",tsg(i,l),rgas,grav
      ! ccc        end if


    end do
  end do ! loop 190

  !     * calculate gwd (note that diffusion coefficient and
  !     * heating rate only calculated if iheatcal = 1).

  !      WRITE(6,*)'HINESGW2',IL1,IL2,ILEV,ILG,NAZMTH,NAZ

  call hines_dsp2 (utdsp,vtdsp,heat,diffco,flux_u,flux_v, &
                   ug,vg,bvfreq,density,visc_mol,alt, &
                   rmswind,k_alpha,v_alpha,m_alpha, &
                   sigma_alpha,sigsqh_alpha,ak_alpha, &
                   specfac,lodo_alpha,lodrag,lodragil, &
                   mmin_alpha,i_alpha,urms,densb,bvfb, &
                   ub,vb,iheatcal,icutoff,iprnt1,iprnt2, &
                   nsmax,smco,alt_cutoff,kstar,m_min,slope, &
                   f1,f2,f3,f5,f6,naz,il1,il2,levbot,levtop, &
                   ilg,ilev,nazmth,wrk1,wrk2,wrk3)

  !     * add gwd to previous wind tendencies.

  do l = 1,ilev
    do i = il1,il2
      utendgw(i,l) = utendgw(i,l) + utdsp(i,l)
      vtendgw(i,l) = vtendgw(i,l) + vtdsp(i,l)
    end do
  end do ! loop 200

  ! ---------------------------------------------------------------------
  !     * finished.

  return
  !-----------------------------------------------------------------------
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
!! Changes made before git 2018 and git version control can be found \ref hinesgw3_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file 
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!! 
!!<table> 
!!<caption id="hinesgw3_change_log">Changelog for hinesgw3</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>			<th>User</th>				<th><b>Comments</b></th>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jun. 27,2006</td>		<td>M. Lazare</td>			<td>New version for gcm15f based on hinesgw2:									<br>
!!									    <ul><li>Replace constants by variables in intrinsic calls such as "max" to enable compiling in 32-bits with real(8).</li>
!!										<li>Work arrays are now local to the routine, ie not passed in with "wrk" pointers.		</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Nov. 29,1999</td>		<td>C. Mclandress</td>			<td>(Based on gwdords2; all hines input parameters are specified here) this is the previous version hinewgw2. 	</br>
!!										     c.mcl													<br>
!!									    <ul><li>Options to use latitudinally-dependent horizontal wavenumber used by manzini & mcfarlane (jgr,98); 		<br>
!!										    gaussian-shaped rms wind with max at equator new routines with correct heating as well as 			<br>
!!										    nonzero m_min for different slopes are used)						</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>
