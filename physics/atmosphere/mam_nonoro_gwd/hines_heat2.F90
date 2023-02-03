!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine hines_heat2 (heat,diffco,alt,m_alpha,specfac, &
                        dragil,bvfreq,density,densb, &
                        sigma_t,sigma_alpha,visc_mol, &
                        kstar,slope,f1,f2,f3,f5,f6,naz, &
                        il1,il2,levbot,levtop,nlons,nlevs,nazmth)
  !
  !  this routine calculates the gravity wave induced heating and eddy
  !  diffusion coefficient on a longitude by altitude grid for the hines
  !  doppler spread parameterization scheme. the output is placed on the
  !  intermediate levels such that the highest (and lowest) levels for
  !  diffusion and heating are 1/2 grid step above (and below) the highest
  !  (and lowest) momentum levels. this routine can be used for a nonzero
  !  (constant) minimum cutoff wavenumber since its vertical derivative is zero.
  !
  !  aug. 6/95 - c. mclandress
  !
  !  modifications:
  !  --------------
  !
  !  jun 16/06 - m. lazare     (replace constants by variables in
  !                             intrinsic calls such as "max" to
  !                             enable compiling in 32-bits with real(8).
  !                             this change is cosmetic)
  !  aug.25/99 - c. mclandress (incorrect heating formulation given in hines
  !                             jastp,1997 corrected)
  !  feb. 2/96 - c. mclandress (diffusion and heating calculated at half levels
  !                             logical :: flags added; vertical derivative of
  !                             cutoff wavenumber calculated in this routine
  !                             molecular viscosity not used in calculation
  !                             of eddy diffusion coefficient)
  !  jul. 1/96 - c. mclandress (r1**r2 for r1<0 avoided in diffusion calc.)
  !
  !  output arguements:
  !  ------------------
  !     * heat   = gravity wave heating (k/sec) (must be initialized to zero).
  !     * diffco = diffusion coefficient (m^2/sec).
  !
  !  input arguements:
  !  -----------------
  !     * alt         = altitude (m) of levels.
  !     * m_alpha     = cutoff vertical wavenumber (1/m) specified on
  !     *               the momentum levels.
  !     * specfac     = ak_alpha * k_alpha.
  !     * dragil      = longitudes and levels where drag to be calculated.
  !     * bvfreq      = background brunt vassala frequency (rad/sec).
  !     * density     = background density (kg/m^3).
  !     * densb       = background density at bottom level (kg/m^3).
  !     * sigma_t     = total rms horizontal wind (m/s).
  !     * sigma_alpha = horizontal wind variances in each azimuth (m/s).
  !     * visc_mol    = molecular viscosity (m^2/s).
  !     * kstar       = typical gravity wave horizontal wavenumber (1/m).
  !     * slope       = slope of incident vertical wavenumber spectrum.
  !     * F1-F6       = Hines's fudge factors.
  !     * naz         = number of horizontal azimuths used.
  !     * il1         = first longitudinal index to use (il1 >= 1).
  !     * il2         = last longitudinal index to use (il1 <= il2 <= nlons).
  !     * levbot      = index of bottom drag level.
  !     * levtop      = index of top drag level.
  !     * nlons       = number of longitudes.
  !     * nlevs       = number of vertical levels.
  !     * nazmth      = azimuthal array dimension (nazmth >= naz).
  !
  implicit none
  integer, intent(in)  :: naz !< Variable description\f$[units]\f$
  integer, intent(in)  :: il1   !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in)  :: il2   !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in)  :: levbot   !< Variable description\f$[units]\f$
  integer, intent(in)  :: levtop   !< Variable description\f$[units]\f$
  integer, intent(in)  :: nlons !< Variable description\f$[units]\f$
  integer, intent(in)  :: nlevs !< Variable description\f$[units]\f$
  integer, intent(in)  :: nazmth !< Variable description\f$[units]\f$
  ! ccc      logical  :: dragil(nlons,nlevs)
  integer, intent(in), dimension(nlons,nlevs) :: dragil !< Variable description\f$[units]\f$
  real, intent(in)    :: kstar !< Variable description\f$[units]\f$
  real, intent(in)    :: slope !< Variable description\f$[units]\f$
  real, intent(in)    :: f1 !< Variable description\f$[units]\f$
  real, intent(in)    :: f2 !< Variable description\f$[units]\f$
  real, intent(in)    :: f3 !< Variable description\f$[units]\f$
  real, intent(in)    :: f5 !< Variable description\f$[units]\f$
  real, intent(in)    :: f6 !< Variable description\f$[units]\f$
  real    :: zero !< Variable description\f$[units]\f$
  real, intent(inout), dimension(nlons,nlevs) :: heat !< Variable description\f$[units]\f$
  real, intent(inout), dimension(nlons,nlevs) :: diffco !< Variable description\f$[units]\f$
  real, intent(in), dimension(nlons,nlevs) :: alt !< Variable description\f$[units]\f$
  real, intent(in), dimension(nlons,nlevs,nazmth) :: m_alpha !< Variable description\f$[units]\f$
  real, intent(in), dimension(nlons,nazmth) :: specfac !< Variable description\f$[units]\f$
  real, intent(in), dimension(nlons,nlevs) :: bvfreq !< Variable description\f$[units]\f$
  real, intent(in), dimension(nlons,nlevs) :: density !< Variable description\f$[units]\f$
  real, intent(in), dimension(nlons) :: densb !< Variable description\f$[units]\f$
  real, intent(in), dimension(nlons,nlevs) :: sigma_t !< Variable description\f$[units]\f$
  real, intent(in), dimension(nlons,nlevs) :: visc_mol !< Variable description\f$[units]\f$
  real, intent(in), dimension(nlons,nlevs,nazmth) :: sigma_alpha !< Variable description\f$[units]\f$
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
  ! internal variables.
  ! -------------------
  !
  integer  :: i
  integer  :: l
  integer  :: n
  integer  :: l1
  integer  :: lh
  integer  :: lp1
  integer  :: lev1
  integer  :: lev2
  integer  :: lev1p
  integer  :: lev2m
  real    :: m_sub_m_turb
  real    :: m_sub_m_mol
  real    :: m_sub_m
  real    :: heatng
  real    :: visc
  real    :: visc_min
  real    :: cpgas
  real    :: sm1
  real    :: dmdz
  real    :: malp
  real    :: sig
  real    :: siga
  real    :: bvf
  real    :: dens
  !
  data  cpgas / 1004. /         ! specific heat at constant pressure
  data  visc_min / 1.e-10 /     ! minimum permissible viscosity
  data zero /0./
  !-----------------------------------------------------------------------
  !
  !  for mam level indices which increase from top down then levels of
  !  diffusion coefficient and heating defined so that half level l=2 is
  !  half way between fulle levels l=1 (the model top)  and l=2, etc.
  !  for other models in which the indices increase from bottom up then
  !  first intermediate half level designated l=1.
  !
  l1 = 0
  lev1 = levbot
  lev2 = levtop - 1
  if (levbot > levtop) then
    l1 = 1
    lev1 = levtop
    lev2 = levbot - 1
  end if
  !
  sm1 = slope - 1.
  !
  !  term proportional to energy deposition rate (store in heat array)
  !
  do n = 1,naz
    do l = lev1,lev2
      lh  = l + l1
      lp1 = l + 1
      do i = il1,il2
        if (dragil(i,l) == 1) then
          bvf  = ( bvfreq(i,l)  + bvfreq(i,lp1)  ) / 2.
          sig  = ( sigma_t(i,l) + sigma_t(i,lp1) ) / 2.
          siga = ( sigma_alpha(i,l,n) + sigma_alpha(i,lp1,n) ) / 2.
          visc = ( visc_mol(i,l) + visc_mol(i,lp1) ) / 2.
          visc = max ( visc, visc_min)
          malp = ( m_alpha(i,lp1,n) + m_alpha(i,l,n) ) / 2.
          dmdz = ( m_alpha(i,lp1,n) - m_alpha(i,l,n) ) &
                 / (alt(i,lp1) - alt(i,l) )
          m_sub_m_turb = bvf / ( f2 * sig)
          m_sub_m_mol  = ( bvf * kstar / visc) ** 0.33333333 / f3
          m_sub_m    = min ( m_sub_m_turb, m_sub_m_mol)
          heat(i,lh) = heat(i,lh) + specfac(i,n) * malp ** sm1 * dmdz &
                       * (f1 * siga + bvf / m_sub_m)
        end if
      end do ! loop 25
    end do
  end do ! loop 30
  !
  !  heating rate and turbulent diffusion coefficient.
  !
  do l = lev1,lev2
    lh  = l + l1
    lp1 = l + 1
    do i = il1,il2
      if (dragil(i,l) == 1) then
        dens = ( density(i,l) + density(i,lp1) ) / 2.
        bvf  = ( bvfreq(i,l)  + bvfreq(i,lp1)  ) / 2.
        sig  = ( sigma_t(i,l) + sigma_t(i,lp1) ) / 2.
        visc = ( visc_mol(i,l) + visc_mol(i,lp1) ) / 2.
        visc = max ( visc, visc_min)
        m_sub_m_turb = bvf / ( f2 * sig)
        m_sub_m_mol  = ( bvf * kstar / visc) ** 0.33333333 / f3
        m_sub_m = min ( m_sub_m_turb, m_sub_m_mol)
        heatng  = abs ( min ( heat(i,lh), zero) ) &
                  * f5 * densb(i) / dens
        heat(i,lh) = heatng / cpgas
        diffco(i,lh) = f6 * heatng ** 0.33333333 &
                       / m_sub_m_turb ** 1.33333333
      end if
    end do ! loop 35
  end do ! loop 40
  !
  !  calculate diffusion and heating at top level for the case
  !  where indices of vertical levels increase from top down.
  !
  if (levbot > levtop) then
    lev1p = levtop + 1
    do i = il1,il2
      if (dragil(i,lev1p) == 1) then
        diffco(i,levtop) = diffco(i,lev1p)
        heat(i,levtop)   = heat(i,lev1p)
      end if
    end do ! loop 45
    return
  end if
  !
  !  calculate diffusion and heating at top level for the case
  !  where indices of vertical levels increase from bottom up.
  !
  if (levbot < levtop) then
    lev2m = levtop - 1
    do i = il1,il2
      if (dragil(i,lev2m) == 1) then
        diffco(i,levtop) = diffco(i,lev2m)
        heat(i,levtop)   = heat(i,lev2m)
      end if
    end do ! loop 50
  end if
  !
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
!! Changes made before git 2018 and git version control can be found \ref hines_heat2_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file 
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!! 
!!<table> 
!!<caption id="hines_heat2_change_log">Changelog for hines_heat2</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>			<th>User</th>				<th><b>Comments</b></th>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jun. 16/06</td>		<td>M. Lazare</td>			<td>(Replace constants by variables in intrinsic calls such as "max" to enable compiling in 32-bits with real(8). <br>
!!										    This change is cosmetic)										</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Aug. 25/99</td>		<td>C. Mclandress</td>			<td>(Incorrect heating formulation given in hines jastp,1997 corrected)					</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Feb. 2/96</td>		<td>C. Mclandress</td>			<td>(Diffusion and heating calculated at half levels logical ::	flags added; 				<br>
!!										    vertical derivative of cutoff wavenumber calculated in this routine molecular 			<br>
!!										    viscosity not used in calculation of eddy diffusion coefficient)					</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jul. 1/96</td>		<td>C. Mclandress</td>			<td>(r1**r2 for r1<0 avoided in diffusion calc.)							</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Aug. 6/95</td>		<td>C. Mclandress</td>			<td>Empty Comment											</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>
