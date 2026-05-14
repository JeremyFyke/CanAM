!> \file
!>\brief Orographic gravity wave drag parameterization based on Scinocca & McFarlane (2000).
!! The purpose of this subroutine is to parameterize physical processes
!! associated with subgrid orography and to provide their feedback on the
!! model in the form of wind tendencies. The parameterization scheme
!! is detailed in \cite Scinocca_McFarlane2000. Only a general
!! description will be provided here. Additionally, this routine accepts
!! as input the tendencies from a non-orographic GWD parameterization to
!! update the winds and it optionally applies two types of overhead absorber.
!!\n
!! NOTE: The vertical coordinate in CanAM5 is pressure based. All vertical
!! derivatives are expressed in terms of a local pressure coordinate
!! using the hydrostatic relationship, and approximated by centred finite
!!
!! @author John Scinocca, Norm McFarlane
!
subroutine gwdfl17 (urow, vrow, tsg, tsgb, env, gam, psim_east, &
                   alpha, delta, sigx, phie,                    &
                   kount, idamp, sgj, sgbj, dsgj, pressg,       &
                   utendgw, vtendgw, utenddw, vtenddw, utendllb, vtendllb, &
                   ftox, ftoy, tdox, tdoy, &
                   rgas, rgocp, ztmst, ilev, klev, il1, il2, ilg, &
                   dampfac, envelop, ifizgwd, ugrow, vgrow, &
                   usrow, vsrow, ufrow, vfrow, unotnd, vnotnd, &
                   switch_mam )
  !
  ! new version of gravity wave drag parameterization.  this scheme requires
  ! 6 quantities which characterize the sub-grid topography in each
  ! gaussian grid cell.  given a representation of the sub-grid topographic
  ! variations in a gg cell h(x,y) we can define:
  !
  !
  ! env   -  rms deviations  (units m)
  !
  !             env = ( < h(x,y)2 > )^(1/2)
  !
  !             where the angle brackets denote an average over the gg cell
  !             <f(x,y)> = (1/lx)*(1/ly)int{int{ f(x,y) dx}dy}
  !
  ! psim_east  -  direction of principle axis (minor axis) realative to due east
  !                    -pi/2 <= psim_east <= pi/2
  !
  !             psim_east = (1/2) arctan(m/l),
  !
  !             where  m = < h_x h_y >, and, l = (1/2)[ <(h_x)2> - <(h_y)2>]
  !
  ! gam   -  anisotropy (or eccentricity of representative ellipse)
  !                      0 <= gam <= 1.
  !
  !             GAM = ( < (H_Y')2 > / < (H_X')2 > )^(1/2)
  !
  !             WHERE (X',Y') ARE NEW COORDINATES ROTATED SO THAT
  !             X' POINTS IN ALONG PRINCIPLE DIRECTION (MINOR AXIS)
  !
  ! alpha -  fraction of env2 which is 2d
  !                   0 <= alpha <= 1
  !
  !             ALPHA = INT{ INT{ H(X',Y') DY'}2 DX'}    INT{ H(X')2 DX'}
  !                     -----------------------------  =  -----------------
  !                     INT{ INT{ H(X',Y')2 DY'} DX'}          ENV2
  !
  !          FOR ALPHA NON-ZERO, H(X') REPRESENTS THE PROFILE OF THE 2D RIDGE
  !
  ! delta -  direction along principle axis of increasing slope of 2d topography
  !                   -1 <= delta <= 1.
  !
  !             DELTA = INT{ H_X'(X') DX'}
  !                     ------------------
  !                     INT{|H_X'(X')|DX'}
  !
  !             delta =  0 => gg 2d ridge is localized in cell
  !                   <= 0 => gg 2d ridge predominantly
  !                              downslope along principle axis
  !                   >= 0 => gg 2d ridge predominantly
  !                              upslope along principle axis
  !
  ! sigx  - rms value of slope along principle axis
  !
  !             SIGX = < (H_X')2 >^(1/2)
  !
  !
  ! the new scheme has the following three principle components:
  !
  !
  ! 1) vertical flux of momentum associated with freely propagating gravity
  !    waves carried by two waves with amplitudes and directions that are
  !    determined from linear theory of flow over a representative elliptical
  !    barrier (phillips, 1984).  the elliptical barrier which represents the
  !    sub-grid topography in each gaussian grid cell is specified by:
  !    env, gam, psim_east, and sigx
  !
  !    the momentum flux carried by each wave is determined by performing
  !    the azimuthal integral of the pressure-drag density over the half-space
  !    to each side of the wind direction.  the horizontal momentum flux
  !    per unit area in each wave at the surface is given by vectors of the form:
  !
  !    (taup_x,taup_y) = - rho*n*u*gphil*b*(2*env)**2*(vdp,vtp)/l**2
  !
  !    (taum_x,taum_x) = - rho*n*u*gphil*b*(2*env)**2*(vdm,vtm)/l**2
  !
  !     where:
  !            rho - density
  !              n - bv freq
  !              u - magnitude of wind
  !          gphil - (eq 6.6 phillips, 1984) is a constant which depends
  !                   on mountain sharpness.
  !                  it has a value in the range 1<= gphil <=2.
  !              b - major axis length of representative ellipse
  !          2*env - effective height of topography
  !      (vdp,vtp)
  !      (vdm,vtm) - vectors representing the azimuthal integral
  !                  of pressure force.  these require the numerical
  !                  integration of incomplete elliptic integrals.
  !                  rather than calculate these vectors when required,
  !                  we fill in a look_up table for (vdp,vtp) as a
  !                  function of gamma and angle between the wind and the
  !                  minor axis of the representative ellipse at the
  !                  beginning of each run.  the value of (vdm,vtm)
  !                  is also obtained from the look_up table and is
  !                  derived from symmetry.
  !           l**2 - area of gaussian grid box
  !
  !    the above formulas for (taup_x,taup_y) and (taum_x,taum_x) must be
  !    multiplied by l**2/4ab - the number of ellipses in the gg cell.
  !    this is as in lott and miller (1997).  this also reduces the stress
  !    for the case of b>>l (ie 2d ridge).  this requires the evaluation of
  !    1/4a for the normalization of (taup_x,taup_y) and (taum_x,taum_x).
  !    we take a ~ env/sigx
  !
  !    given (taup_x,taup_y) and (taum_x,taum_x), we derive two monochromatic
  !    waves in the same directions that carry the same momentum flux.
  !    given these, we can propagate them upwards in the same manner described
  !    by the old scheme.  for the case when the two waves point in the
  !    same direction (2d ridge) it is desired that the scheme give the same
  !    result as if 1 wave carried all the momentum flux.  as a consequence,
  !    we do not allow the two waves to interact as they propagate upwards
  !    and we make their initial amplitudes the same and equal to the
  !    launch amplitude u*fr/n.
  !
  !    the form of the two monochromatic waves are:
  !
  !    (taup_x,taup_y) = -(mup/2)*rho*n*up*(hp)**2*(xp,yp)
  !
  !    (taum_x,taum_x) = -(mum/2)*rho*n*um*(hm)**2*(xm,ym)
  !
  !    where:
  !
  !    (xp,yp),(xm,ym) - unit vectors in (vdp,vtp) and (vdm,vtm) directions resp.
  !        up = inner product of launch wind (u,v) and (xp,yp)
  !        um = inner product of launch wind (u,v) and (xm,ym)
  !
  !    and mup,mum,hp,hm determined from the above two conditions plus
  !
  !        n*hp/up = fr,       n*hm/um=fr
  !
  !    resulting in:
  !
  !    mup/2 = (gphil/4a)*|(vdp,vtp)|/cos(thp)**3
  !    mum/2 = (gphil/4a)*|(vdm,vtm)|/cos(thm)**3
  !       hp = h*cos(thp)
  !       hm = h*cos(thm)
  !
  !    where:
  !
  !    thp - angle between wind and p-wave
  !    thm - angle between wind and m-wave
  !      h - launch height of topog
  !
  !
  ! 2) low-level blocking drag associated with sub-grid topographic barrier.
  !    this parameterization requires env, gam, psim_east, alpha, delta and sigx.
  !    the surface stress of the low-level blocking is evaluated as form drag:
  !
  !               - 0.5*rho*cdblk*hbeff*u*|u| *(b/l2)*(l2/4ab)
  !
  !    where rho   - density
  !          cdblk - drag coefficient o(1)
  !          hbeff - height of blocking (at most hbeff = 2*env - fcrit*uav/nav)
  !          u     - magnitude of wind
  !          a,b   - major,minor axis of ellipse
  !          l2   - area of gaussian grid cell
  !          l2/4ab - number of ellipses in gg box
  !                    note: a ~ env/sigx  so that normalization factor
  !                    (b/l2)*(l2/4ab) = 1/4a ~ 0.25*sigx/env
  !
  !    this drag will is applied in three steps:
  !    1) the component if the flow along the principle axis (ie normal
  !       to the potential ridge) is first blocked by that portion of
  !       the sub-grid topography which is 2d in nature using the blocking
  !       coefficient cdblk2d.  the 2d blocked region is specified by
  !       hb2d = alpha*(2*env - fcrit*uav/nav)
  !
  !    2) the component of the flow along the principle axis
  !       is next blocked over the depth hb2d to hb2d+hb3d
  !       where hb3d = (1-alpha)*(2*env - fcrit*uav/nav) with blocking
  !       coefficient cdblk3d
  !
  !    3) the component of the flow normal to the principle axis is
  !       then blocked up to a height hb3d with blocking coefficient cdblk3d
  !
  ! 3) enhanced wave-drag associated with low-level wave breaking.
  !    between values of fcrit <= fr <= 3*fcrit constant drag is
  !    applied below 3/4 of a hydrostatic vertical wavelength.
  !    there are two conditions that must be satisfied in order
  !    for this parameterization to turn on.
  !
  !    a) fcrit <= fr <= 3*fcrit
  !    b) wind must not be directed upslope for case when alpha and delta
  !       are large (>0.75)
  !
  !    surface stress associated with downslope flow given by:
  !
  !       tau_d = ( 1 + en(alpha,f))* tau_free  - tauc
  !
  !       where:
  !       tau_free - is linear-theory surface stress for flow over ellipse
  !       tauc     - is critical linear-theory surface stress for f=fcrit
  !       en       - is enhancement factor of drag giving a maximum value
  !                  of 1 for 3d (alpha=0) topography and a maximum value
  !                  of 3 for 2d (alpha=1) topography.
  !
  !       en is a function of f such that tau_d is zero at f=fcrit and
  !       f=3fcrit and having its maximum value at 1.5fcrit
  !
  !
  ! three switches are used:  iwflg, ibflg, idflg
  !
  !   * iwflg - flag which determines the mode of operation
  !             iwflg < 0  => momentum flux determined by just env field
  !                           assuming isotropy of sub-grid topography.
  !                           this is old way of doing gwd (not tested)
  !             iwflg >= 0 => momentum flux determined by flow over
  !                           ellipse which is representative of sub-grid
  !                           topography.  ellipse specified by gam,env
  !                           psim_east
  !             =-1 => 1 wave counterflow direction
  !             = 0 => 1 wave counterflow direction
  !             = 1 => 1 wave, direction determined by orientation of
  !                      representative ellipse and direction of wind
  !             = 2 => 2 waves, directions determined by orientation of
  !                      representative ellipse and direction of wind.
  !                      the vectorial sum of the momentum flux from
  !                      the two waves is equivalent to the iwflg=1 case
  !
  !   * ibflg - flag which turns on low-level blocking
  !
  !             ibflg = 1 -> on
  !                   = 0 -> off
  !
  !   * idflg - flag which turns on low-level breaking
  !
  !             idflg = 1 -> on
  !                   = 0 -> off
  !
  ! other changes:
  !
  ! - deposition of momentum is returned to method described in mcfarlane 1987
  ! - reynolds stress is 3-point averaged in the vertical to smooth out
  !   discontinuity where drag switches on in the vertical.  this also
  !   allows us not to use the implicit scheme in the deposition.
  ! - the efficiency factor taufac is only used when the option iwflg=-1 is
  !   used.  otherwise, the new factor out front of the drag is:
  !             (l**2/4ab) * (b*gphil/l**2) = gphil/4a ~ gphil*0.25*sigx/env
  !
  !       where gphil (eq 6.6 phillips, 1984) is a constant which depends
  !             on mountain sharpness it has a value in the range 1<= gphil <=2.
  ! - topographic waves are no longer launched from a single specified
  !   reference level (lref=ilev-1).  instead, the velocity and
  !   buoyancy frequency are averaged in the vertical up to 2*env
  !   to give uav,vav, and nav. these values are then used to determine
  !   the nondimensional height of the sub-grid topography:
  !                     2*env*nav/sqrt(uav**2+vav**2).
  !   if the nondimensional topography is sub critical (< fcrit) then waves are
  !   launched at ilev-1 and the reynolds stress can begin to change value on ilev-2.
  !   if the nondimensional height of the topography is greater than the fcrit
  !   then we launch with amplitude fcrit*sqrt(uav**2+vav**2)/nav from the
  !   next model level below the height 2*env-fcrit*sqrt(uav**2+vav**2)/nav.
  !   the reynolds stress is allowed to then begin changing value on the next
  !   highest model level (although the 3-point vertical smoother lowers the
  !   turn-on of the drag by one level).
  ! ----------------------------------------------------------------------------
  !     * look-up tables dp and tp

  !       dp,tp - along-flow and normal-flow components of first gravity wave
  !             launched.  the values depend on the aspect ratio of the
  !             representative ellipse (gam) and the angle between the
  !             minor axis of the ellipse and the direction of the flow
  !             (uav,vav).
  !     * the second wave may be obtained from the same look-up tables dp,tp
  !       with dp(psi,gam) -> dp(-psi,gam) and
  !          tp(psi,gam) -> -tp(-psi,gam)
  !       npsi,ngam - number of points used in dp,tp
  !       dpsi,dgam - increments in each direction
  !       psist,gamst - start values of psi and gam

  use gwdtabl,     only : dp, tp, npsi, ngam, dpsi, dgam, psist, gamst
  use phys_consts, only : grav, pi
  !
  use phys_parm_defs, only : ap_gwd_fcrit,     & ! critical inverse Froude number (gwdfl17) \f$[unitless]\f$
                             ap_gwd_gphil,     & ! topographic sharpness parameter (gwdfl17) \f$[]\f$
                             ap_gwd_cdblk2d,   & ! bulk drag coefficients for the 2D components of the sub-grid orography (gwdfl17) \f$[]\f$
                             ap_gwd_cdblk3d,   & ! bulk drag coefficients for the 3D components of the sub-grid orography (gwdfl17) \f$[]\f$
                             ap_gwd_qvcrit,    & ! critical wind speed that the excess velocity drag does not allow to surpass 
                             ap_gwd_mam_qvcrit   ! critical wind speed that the excess velocity drag does not allow to surpass in MAM mode/spin-up
  implicit none
  integer, intent(in) :: idamp !< 1/0 on/off switch for strong excess velocity drag applied in CMAM runs at top
                                  !!  of the model for first two weeks of a simulation to prevent crashes \f$[dimensionless]\f$
  integer, intent(in) :: ifizgwd !< 1/0 on/off switch to control whether calculting component tendencies \f$[dimensionless]\f$
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ilev  !< Number of vertical levels \f$[unitless]\f$
  integer, intent(in) :: klev  !< Number of vertical levels (in Physics interface) \f$[unitless]\f$
  integer, intent(in) :: ilg  !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in) :: kount  !< Current model timestep \f$[unitless]\f$
  logical, intent(in) :: switch_mam  !< True when running in high-top mode
  real, intent(in) :: rgas  !< Ideal gas constant for dry air \f$[J kg^{-1} K^{-1}]\f$
  real, intent(in) :: rgocp  !< Ideal gas constant divided by heat capacity for dry air \f$[unitless]\f$
  real, intent(in) :: ztmst !< Advection timestep \f$[s]\f$
  !     * i/o arrays passed from main.

  real, intent(inout), dimension(ilg,ilev) :: urow !< Zonal velocity on momentum mid-levels \f$[m/s]\f$
  real, intent(inout), dimension(ilg,ilev) :: vrow !< Meridional velocity on momentum mid-levels\f$[m/s]\f$
  real, intent(inout), dimension(ilg,ilev) :: tsg  !< Temperature on thermodynamic mid-levels\f$[K]\f$
  real, intent(inout), dimension(ilg,ilev) :: tsgb !< Temperature on thermodynamic base levels\f$K]\f$
  real, intent(in), dimension(ilg,ilev) :: sgj  !< Eta-level for mid-point of the momentum layer \f$[unitless]\f$
  real, intent(in), dimension(ilg,ilev) :: sgbj !< Eta-level for base of momentum layers \f$[unitless]\f$
  real, intent(in), dimension(ilg,ilev) :: dsgj !< Thickness of momentum layers in eta coordinates \f$[unitless]\f$
  real, intent(in), dimension(ilg) :: pressg    !< Surface pressure \f$[Pa]\f$


  real, intent(inout), dimension(ilg,klev) :: ftox !< Net eastward gravity wave momentum fluxes\f$[Nm]\f$
  real, intent(inout), dimension(ilg,klev) :: ftoy !< Net northward gravity wave momentum fluxes\f$[Nm]\f$
  real, intent(inout), dimension(ilg,klev) :: tdox !< Net eastward gravity wave tendencies\f$[m/s^2]\f$
  real, intent(inout), dimension(ilg,klev) :: tdoy !< Net northward gravity wave tendencies\f$[m/s^2]\f$

  !     * arrays which specify sub-grid scale topography

  !     env  - sub-grid standard deviation field
  !     gam  - aspect ratio of representative ellipse 0<= gam <=1
  !     psim_east - angle that minor axis is rotated from x axis
  !            (ie due east) -pi/2<= psim_east <= pi/2
  !     alpha - fraction of env**2 that is associated with 2d ridge
  !             which is normal to psim_east direction 0<= alpha <=1
  !     delta - normalized net slope of 2d ridge  -1 <= delta <= 1
  !     sigx - rms slope along principle axis

  real, intent(in), dimension(ilg) :: env       !< Standard deviation of subgrid topography \f$[m]\f$
  real, intent(in), dimension(ilg) :: gam       !< Aspect ratio of representative ellipse 0<= GAM <=1 \f$[diemsionless]\f$
  real, intent(in), dimension(ilg) :: alpha     !< Fraction of ENV associated with 2D ridge-like structure normal to
                                                !! PSIM \f$[diemsionless]\f$
  real, intent(in), dimension(ilg) :: delta     !< Direction along principle axis of increasing slope of 2d
                                                !! topography -1<=DELTA<=1 \f$[diemsionless]\f$
  real, intent(in), dimension(ilg) :: sigx      !< RMS slope along principle axis of representative ellipse \f$[m/m]\f$
  real, intent(in), dimension(ilg) :: psim_east !< Angle that minor axis of ellipse makes with due East \f$[radians]\f$
  real, intent(in), dimension(ilg) :: phie      !< Angle that local model "i" coordinate makes with due East
                                                !! direction \f$[radians]\f$

  real, intent(inout), dimension(ilg,ilev) :: utendgw !< Zonal-wind tendency arising from the breaking of freely
                                                      !! propagating GWs \f$[m/s^2]\f$
  real, intent(inout), dimension(ilg,ilev) :: vtendgw !< Meridional-wind tendency arising from the breaking of
                                                      !! freely propagating GWs \f$[m/s^2]\f$
  real, intent(inout), dimension(ilg,ilev) :: utenddw !< Zonal-wind tendency arising from enhanced wave drag due to
                                                      !! low-level wave breaking \f$[m/s^2]\f$
  real, intent(inout), dimension(ilg,ilev) :: vtenddw !< Meridional-wind tendency arising from enhanced wave drag due
                                                      !! to low-level wave breaking \f$[m/s^2]\f$
  real, intent(inout), dimension(ilg,ilev) :: utendllb !< Zonal-wind tendency arising from low-level blocking \f$[m/s^2]\f$
  real, intent(inout), dimension(ilg,ilev) :: vtendllb !< Meridional-wind tendency arising from low-level blocking \f$[m/s^2]\f$

  !     * work arrays to calculate component tendencies (only used if
  !     * ifizgwd=1).

  real, intent(inout), dimension(ilg,ilev) :: ugrow !< zonal-wind adjusted by all orographic drag processes \f$[m/s]\f$
  real, intent(inout), dimension(ilg,ilev) :: vgrow !< meridional-wind adjusted by all orographic drag processes \f$[m/s]\f$
  real, intent(inout), dimension(ilg,ilev) :: usrow !< zonal-wind adjusted by all orographic and non-orographic
                                                    !! drag processes \f$[m/s]\f$
  real, intent(inout), dimension(ilg,ilev) :: vsrow !< meridional-wind adjusted by all orographic and non-orographic
                                                    !! drag processes \f$[m/s]\f$
  real, intent(inout), dimension(ilg,ilev) :: ufrow !< zonal-wind adjusted by all orographic, non-orographic, and roof
                                                    !! drag processes \f$[m/s]\f$
  real, intent(inout), dimension(ilg,ilev) :: vfrow !< meridional-wind adjusted by all orographic, non-orographic,
                                                    !! and roof drag processes \f$[m/s]\f$
  !     * logical :: switches to control roof drag and envelop gw drag.

  logical, intent(in) :: dampfac
  logical, intent(in) :: envelop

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
  !     keep these as work arrays.  if we want to output them later
  !     they can be added to the call with pack and row arrays for output
  real, dimension(ilg,ilev) :: tndp_x
  real, dimension(ilg,ilev) :: tndp_y
  real, dimension(ilg,ilev) :: tndm_x
  real, dimension(ilg,ilev) :: tndm_y
  real, dimension(ilg,ilev) :: taup_x
  real, dimension(ilg,ilev) :: taup_y
  real, dimension(ilg,ilev) :: taum_x
  real, dimension(ilg,ilev) :: taum_y


  real :: bfac
  real :: brklev
  real :: csm
  real :: csp
  real :: denom
  real :: dfac
  real :: dflx
  real :: dfl
  real :: dft
  real :: dpg
  real :: drg
  real :: drgb
  real :: drgbot
  real :: drgd
  real :: drgtop
  real :: drgx
  real :: drgy
  real :: dtds
  real :: dz
  real :: dzp
  real :: enh
  real :: fcrit
  real :: fcsq
  real :: fct1
  real :: fct2
  real :: fct3
  real :: flonsl
  real :: fr
  real :: frat
  real :: fs
  real :: grsq
  real :: hb2d
  real :: hb3d
  real :: hbeff
  real :: hbtot
  real :: hsq
  real :: hsqmax
  integer :: i
  integer :: igam
  integer :: il
  integer :: ilevm
  integer :: imcons
  integer :: ipsi
  integer :: j
  integer :: k
  integer :: l
  integer :: lb
  integer :: lengw
  integer :: lt
  integer :: lw
  real :: omega2
  real :: psisve
  real :: qvcrit
  real :: ratio
  real :: rfct
  real :: rft
  real :: rmm
  real :: rmp
  real :: rog
  real :: sgnm
  real :: spng_depth
  real :: spng_coef
  real :: spsi
  real :: tendfac
  real :: tfnc
  real :: tnd
  real :: tnd_max
  real :: umag
  real :: umm
  real :: unitmx
  real :: unitmy
  real :: unitpx
  real :: unitpy
  real :: upp
  real :: vdm
  real :: vdmu
  real :: vdp
  real :: vdpu
  real :: velmod
  real :: velrat
  real :: vtm
  real :: vtmu
  real :: vtp
  real :: vtpu
  real :: z
  real :: zsum
  real :: zav
  real :: zbreak
  real :: zdiff
  real :: zeta
  real :: zex
  real :: zscht
  real :: zspong
  real :: ztop

  integer, parameter :: iwflg = 2, ibflg = 1, idflg = 1

  real, dimension(ilg,ilev) :: um
  real, dimension(ilg,ilev) :: vm

  !     * vertical elevation arrays

  real, dimension(ilg,ilev) :: pb
  real, dimension(ilg,ilev) :: zb
  real, dimension(ilg,ilev) :: zm
  real, dimension(ilg,ilev) :: p
  real, dimension(ilg) :: gops

  !     * arrays used for general two-wave spectrum

  real, dimension(ilg) :: uvdp
  real, dimension(ilg) :: uvdm
  real, dimension(ilg) :: uvtp
  real, dimension(ilg) :: uvtm
  real, dimension(ilg) :: kp
  real, dimension(ilg) :: km
  real, dimension(ilg) :: hpsq
  real, dimension(ilg) :: hmsq
  real :: phi
  real :: psi
  real :: pih
  real :: pwlo
  real :: pwhi
  real :: gwlo
  real :: gwhi
  real, dimension(ilg,ilev) :: taup
  real, dimension(ilg,ilev) :: taum
  real, dimension(ilg) :: wrk1

  !     * upsi - component of (uav,vav) wind along principle axis
  !     * tauw - stress due to low-level wavebreaking
  !     * taub - stress due to low-level blocking
  !     * this stress is made to go to zero at 3/4 of a hydrostatic
  !     *  vertical wavelength, which occurs at level izw in the model

  real, dimension(ilg) :: upsi
  real, dimension(ilg) :: vpsi
  real, dimension(ilg,ilev) :: tauw
  real, dimension(ilg,ilev) :: taub

  !     * arrays to determine nondimensional mountain height
  !     * equal to nouav*hwav
  !     * sd2 - 2 times standard deviation env
  !     * izt - index of next momentum base level above 2.*env
  !     * izb - index of next momentum base level above (sd2-hwav)
  !     * nav   - vertical average of   n   from (0.,zt)
  !     * uav   - vertical average of   u   from (0.,zt)
  !     * vav   - vertical average of   v   from (0.,zt)
  !     * rav   - vertical average of  rho  from (0.,zt)
  !     * nouav - ratio of (nav//sqrt(uav**2+vav**2))
  !     * hwav  - that portion of sd2 that launches waves
  !     * hblk  - that portion of sd2 (sd2-hwav) that lies below launching
  !     *         level.  useful for blocking.

  real, dimension(ilg) :: nouav
  real, dimension(ilg) :: nav
  real, dimension(ilg) :: uav
  real, dimension(ilg) :: vav
  real, dimension(ilg) :: rav
  real, dimension(ilg) :: sd2
  real, dimension(ilg) :: hwav
  real, dimension(ilg) :: hblk

  integer, dimension(ilg) :: izt
  integer, dimension(ilg) :: izb

  !     * flag drag(il)=1. for gwd scheme active at longitude il and
  !      *     drag(il)=-1.  for gwd scheme not active at longitude il

  real, dimension(ilg) :: drag

  !     * work arrays (also passed from main).

  real, dimension(ilg,ilev) :: bvfreq
  real, dimension(ilg) :: ub
  real, dimension(ilg) :: vb
  real, dimension(ilg) :: ampbsq
  real, dimension(ilg) :: hitesq
  real, dimension(ilg) :: denfacp
  real, dimension(ilg) :: umav

  real, dimension(ilg) :: psim   !< Angle that minor axis of ellipse makes with local model "i" coordinate
                                 !! direction \f$[radians]\f$
  real, dimension(ilg) :: psim_sum
  !
  !     * extra work arrays used for optimization
  !       izw,udu,udv,tv1,tv2,tv3,tv4,tv5,tv6,tf1

  integer, dimension(ilg) :: izw
  real, dimension(ilg) :: tv1
  real, dimension(ilg) :: tv2
  real, dimension(ilg) :: tv3
  real, dimension(ilg) :: tv4
  real, dimension(ilg) :: tv5
  real, dimension(ilg) :: tv6
  real, dimension(ilg,ilev) :: tf1
  real, dimension(ilg) :: udu
  real, dimension(ilg) :: udv
  !
  real, dimension(ilg,ilev) :: umean
  real, dimension(ilg,ilev) :: vmean
  real, dimension(ilg,ilev) :: dzav
  real, dimension(ilev) :: usum
  real, dimension(ilev) :: vsum
  real, dimension(ilev) :: dsum
  real, dimension(ilg,ilev) :: utspng
  real, dimension(ilg,ilev) :: vtspng
  real, intent(inout), dimension(ilg,ilev) :: unotnd !< Zonal-wind adjusted by non-orographic drag processes\f$[m/s]\f$
  real, intent(inout), dimension(ilg,ilev) :: vnotnd !< Meridional-wind adjusted by non-orographic drag processes\f$[m/s]\f$
  !
  !     work arrays for winds on base levels
  real, dimension(ilg,ilev) :: u
  real, dimension(ilg,ilev) :: v
  real, dimension(ilg,ilev) :: bvm

  real, dimension(ilg) :: cpsim
  real, dimension(ilg) :: spsim


  !     * constants values defined in data statement are :

  !     * vmin     = miminum wind in the direction of reference level
  !     *            wind before we consider breaking to have occurred.
  !     * dmpscal  = damping time for gw drag in seconds.
  !     * taufac   = 1/(length scale).
  !     * hmin     = miminum envelope height required to produce gw rag.
  !     * v0       = value of wind that approximates zero.
  !     * gphil    = mountain sharpness number
  !     * cdblk    = drag coefficient for low-level blocking

  real, parameter :: vmin = 2.0
  real, parameter :: v0 = 1.e-10
  real, parameter :: taufac = 1.0e-5
  real, parameter :: hmin = 3.0
  real, parameter :: zero = 0.0
  real, parameter :: un = 1.0
  real, parameter :: dmpscal = 6.5e+6  !(un-used)
  real, parameter :: enhance = 3.0

  real, parameter :: bvfmin = 1.e-10

  real :: gphil
  real :: cdblk2d
  real :: cdblk3d

  !-----------------------------------------------------------------------

  ! Import the adjustable parameters from the namelist into the routine
  ! Carsten: In the future the "ap_" variables can be embedded into the code
  !          * This will be done when the subroutine is updated to modern 
  !          * coding standards -> removal of common blocks etc. 
  gphil = ap_gwd_gphil
  cdblk2d = ap_gwd_cdblk2d
  cdblk3d = ap_gwd_cdblk3d
  fcrit = ap_gwd_fcrit

  ! mc for ogw -> for conservation make imcons=1 otherwise imcons=0
  imcons = 1
  omega2 = 2. * 7.2722e-5

  pih = pi * 0.5

  !     orientation of ellipse relative to due east, psim_east, and angle of
  !     due east relative to the local zonal direction, phie, used to set the
  !     the orientation angle of the ellipse relative to the local zonal direction
  psim_sum(il1:il2) = psim_east(il1:il2) + phie(il1:il2)
  do il = il1,il2
    if (psim_sum(il) > pih) then
      psim(il) = psim_sum(il) - pi
    else if (psim_sum(il) < - pih) then
      psim(il) = psim_sum(il) + pi
    else
      psim(il) = psim_sum(il)
    end if
  end do

  !     * qvcrit set to low value in spinup period for mam runs (idamp=1).
  !
  if (idamp == 1) then
    qvcrit = ap_gwd_mam_qvcrit
  else
    qvcrit = ap_gwd_qvcrit
  end if
  !
  !
  ! * GPHIL and FCRIT when the model is run in MAM mode:
  !
  ! * Charles McLandress' testing of the 71-level dynamical MAM based on
  ! * CanAM4.3 led to optimal values of gphil=0.33 and fcrit=0.7.
  ! * Michael Sigmond's tests with CanAM3 led to the values gphil=1.0 and
  ! * fcrit=0.22, but he found these produced an overly strong, cold vortex in
  ! * CanAM5.
  ! * It was therefore decided to use Charles' values as a starting point for
  ! * for the all MAM runmodes, with more tuning to come.
  ! * rbw001, April 2023
  !
  ilevm = ilev - 1
  dpg = dpsi * dgam
  grsq = grav ** 2
  !
  fcsq = fcrit ** 2
  brklev = 3 * pih

  !     get u,v on momentum base levels

  do l = 1,ilev - 1
    do i = il1,il2
      fct1 = log(sgj (i,l)/sgbj(i,l))
      fct2 = log(sgbj(i,l)/sgj(i,l + 1))
      fct3 = 1./log(sgj (i,l)/sgj(i,l + 1))
      u(i,l) = (urow(i,l + 1) * fct1 + urow(i,l) * fct2) * fct3
      v(i,l) = (vrow(i,l + 1) * fct1 + vrow(i,l) * fct2) * fct3
    end do ! loop 50
  end do ! loop 55
  do i = il1,il2
    u(i,ilev) = u(i,ilev - 1)
    v(i,ilev) = v(i,ilev - 1)
  end do ! loop 60
  !
  !     * test for application of gwd scheme
  !     * drag references the points where gw calculations will be done,
  !     * that is (a- remove test for over land ie gc=-1), b- if we
  !     * ask for it and c- if envelope height >= hmin)
  !     * drag=1. for points that satisfy the above, else drag=-1.
  !
  lengw = 0

  if (envelop) then
    do i = il1,il2
      if (env(i) >= hmin) then
        lengw   = lengw + 1
        drag(i) = 1.
      else
        drag(i) = - 1.
      end if
      sd2(i) = 2. * env(i)
      hblk(i) = 0.
      tv1(i) = - 1.
      izt(i) = ilev - 1
      izb(i) = ilev - 2
    end do ! loop 110
  end if
  !
  !     * initialize necessary arrays.
  !
  utendgw = zero
  vtendgw = zero
  utenddw = zero
  vtenddw = zero
  utendllb = zero
  vtendllb = zero
  um = urow
  vm = vrow

  if (lengw /= 0) then
  !
  !     * get vertical elevations z in meters
  !
    do il = il1,il2
      pb(il,1) = sgbj(il,1) * pressg(il)
      p(il,1)  = sgj(il,1)  * pressg(il)
      gops(il) = grav/pressg(il)
    end do ! loop 130

    do l = 2,ilev
      do il = il1,il2
        pb(il,l)   = sgbj(il,l)   * pressg(il)
        p(il,l)    = sgj(il,l)    * pressg(il)
      end do
    end do ! loop 140

    rog = rgas/grav
    do il = il1,il2
      zb(il,ilev) = 0.
    end do ! loop 150

    do l = ilevm,1, - 1
      do il = il1,il2
        zb(il,l) = zb(il,l + 1) + rog * tsg(il,l + 1) * log(pb(il,l + 1)/pb(il,l))
      end do
    end do ! loop 160

    !     get mid-level heights
    do il = il1,il2
      zm(il,ilev) = rog * tsgb(il,ilev) * log(pressg(il)/p(il,ilev))
    end do ! loop 162

    do l = ilevm,1, - 1
      do il = il1,il2
        zm(il,l) = zm(il,l + 1) + rog * tsgb(il,l) * log(p(il,l + 1)/p(il,l))
      end do
    end do ! loop 165
    !
    !     * get level index of base (izt) just below sd2
    !       izt will be at least ilev-1 in order that we average u,v,bvfreq etc.
    !       over at least the first two levels
    !
    do l = ilev - 2,2, - 1
      do il = il1,il2
        if (drag(il) > 0. .and. zm(il,l + 1) < sd2(il)) then
          izt(il) = l
        end if
      end do
    end do ! loop 170
    !
    !     * calculate  b v frequency
    !
    do l = 2,ilev
      do i = il1,il2
        if (drag(i) > 0.) then
          dtds = - sgj(i,l)/tsg(i,l) * (tsgb(i,l) - tsgb(i,l - 1))/dsgj(i,l) &
                 + rgocp
          bvfreq(i,l) = max(grsq * (dtds/(rgas * tsg(i,l))),bvfmin)
          bvm(i,l) = sqrt(bvfreq(i,l))
        end if
      end do
    end do ! loop 180
    do i = il1,il2
      if (drag(i) > 0.) then
        bvm(i,1) = bvm(i,2)
      end if
    end do ! loop 190

    !     get bvfreq on momentum base levels

    do l = 1,ilev - 1
      do i = il1,il2
        if (drag(i) > 0.) then
          fct1 = log(sgj (i,l)/sgbj(i,l))
          fct2 = log(sgbj(i,l)/sgj(i,l + 1))
          fct3 = 1./log(sgj (i,l)/sgj(i,l + 1))
          bvfreq(i,l) = (bvm(i,l + 1) * fct1 + bvm(i,l) * fct2) * fct3
        end if
      end do ! loop 192
    end do ! loop 193
    do i = il1,il2
      if (drag(i) > 0.) then
        bvfreq(i,ilev) = bvfreq(i,ilev - 1)
      end if
    end do ! loop 195

    do l = 2,ilev
      do i = il1,il2
        if (drag(i) > 0.) then
          ratio = 5. * log(sgbj(i,l)/sgbj(i,l - 1))
          bvfreq(i,l) = (bvfreq(i,l - 1) + ratio * bvfreq(i,l)) &
                        /(1. + ratio)
        end if
      end do
    end do ! loop 200

    do l = 2,ilev
      do i = il1,il2
        if (drag(i) > 0.) then
          ratio = 5. * log(sgj(i,l)/sgj(i,l - 1))
          bvm(i,l) = (bvm(i,l - 1) + ratio * bvm(i,l)) &
                     /(1. + ratio)
        end if
      end do
    end do ! loop 202
    !
    !     * evaluate averages up to height sd2
    !
    do il = il1,il2
      if (drag(il) > 0.) then
        dz = zm(il,ilev)
        tv1(il) = dz
        uav(il) = dz * u(il,ilev)
        vav(il) = dz * v(il,ilev)
        nav(il) = dz * bvfreq(il,ilev)
        rav(il) = dz * pb(il,ilev)/(rgas * tsgb(il,ilev))
      end if
    end do ! loop 205

    do l = ilev - 1,2, - 1
      do il = il1,il2
        if (drag(il) > 0. .and. l >= izt(il)) then
          dz = zm(il,l) - zm(il,l + 1)
          tv1(il) = tv1(il) + dz
          uav(il) = uav(il) + dz * u(il,l)
          vav(il) = vav(il) + dz * v(il,l)
          nav(il) = nav(il) + dz * bvfreq(il,l)
          rav(il) = rav(il) + dz * pb(il,l)/(rgas * tsgb(il,l))
        end if
      end do
    end do ! loop 210

    do il = il1,il2
      if (drag(il) > 0.) then
        zav = tv1(il)
        uav(il) = uav(il)/zav
        vav(il) = vav(il)/zav
        nav(il) = nav(il)/zav
        rav(il) = rav(il)/zav
        nouav(il) = nav(il)/sqrt(uav(il) ** 2 + vav(il) ** 2)
      end if
    end do ! loop 215
    !
    !     * perform last check on magnitude of wind to set value of drag.
    !
    do il = il1,il2
      if (drag(il) > 0.) then
        umav(il) = sqrt(uav(il) ** 2 + vav(il) ** 2)
        if (umav(il) < vmin) then
          lengw = lengw - 1
          drag(il) = - 1.
        else
          hwav(il) = min(sd2(il),fcrit/nouav(il))
          hblk(il) = sd2(il) - hwav(il)
        end if
      end if
    end do ! loop 220

  end if ! lengw conditional
    !
    ! * Determine the next model level above the height of a potential
    ! * blocked layer. Note that for cases in which the launch inverse-Froude
    ! * number sd2*nouav is less that fcrit (ie no blocking) izb=ilev-2.
    ! * That is, the vertical flux of horizontal momentum is constant in at
    ! * least the first two levels.
  if (lengw /= 0) then
    do l = ilev - 2,2, - 1
      do il = il1,il2
        if (drag(il) > 0. .and. &
            zm(il,l + 1) < hblk(il)) then
          izb(il) = l - 1
        end if
      end do
    end do ! loop 230
    !
    !     * get unit vector in direction of (uav,vav)
    !     * use look-up tables (dp,tp), which may be used to derive the
    !       components of pressure force of each wave on topography
    !       (NEGATIVE OF REYNOLD'S STRESS) IN THE DIRECTION OF THE WIND (DP)
    !       and normal to the wind (tp).
    !       dp and tp are a function of eccentricity, gam, and orientation of
    !       topography with respect to the direction of the wind.
    !       dp and tp are interpolated to determine the components (vdp,vtp) of
    !       the first wave and the components (vdm,vtm) of the second wave.
    !
    do il = il1,il2
      if (drag(il) > 0.) then
        tfnc = sigx(il) * gphil * 0.25/env(il)
        umag = umav(il)
        ub(il) = uav(il)/umag
        vb(il) = vav(il)/umag
        phi = atan2(vb(il),ub(il))
        cpsim(il) = cos(psim(il))
        spsim(il) = sin(psim(il))
        !
        !     * angle of wind from x-axis phi, and
        !       angle of the principle axis of the topography from x-axis psim
        !       determine the relative angle of separation psi=psim-phi
        !
        psi = psim(il) - phi
        psisve = psi

        !
        !     * psi must be in the range (-pi/2, pi/2)
        !
        if (psi > pih)  psi = psi - pi
        if (psi < - pih) psi = psi + pi
        !
        !     * now find indices, ipsi and igam,of dp and tp look-up
        !       tables that are just below the values of psi and gam
        !
        ipsi = (psi - psist)/dpsi + 1
        if (ipsi == npsi) ipsi = npsi - 1
        pwlo = psi - ((ipsi - 1) * dpsi + psist)
        pwhi = dpsi - pwlo
        igam = (gam(il) - gamst)/dgam + 1
        if (igam == ngam) igam = ngam - 1
        gwlo = gam(il) - ((igam - 1) * dgam + gamst)
        gwhi = dgam - gwlo

        !
        !     * interpolate to obtain vdpu and vtpu
        !

        vdpu = ( gwhi * (pwhi * dp(igam  ,ipsi) + pwlo * dp(igam  ,ipsi + 1)) &
               + gwlo * (pwhi * dp(igam + 1,ipsi) + pwlo * dp(igam + 1,ipsi + 1)) ) &
               /dpg
        vtpu = ( gwhi * (pwhi * tp(igam,ipsi) + pwlo * tp(igam,ipsi + 1)) &
               + gwlo * (pwhi * tp(igam + 1,ipsi) + pwlo * tp(igam + 1,ipsi + 1)) ) &
               /dpg
        !
        !     * use symmetry to obtain values for second wave vdmu and vtmu
        !       from same look-up table
        !
        psi = - psi
        ipsi = (psi - psist)/dpsi + 1
        if (ipsi == npsi) ipsi = npsi - 1
        pwlo = psi - ((ipsi - 1) * dpsi + psist)
        pwhi = dpsi - pwlo
        vdmu = ( gwhi * (pwhi * dp(igam,ipsi) + pwlo * dp(igam,ipsi + 1)) &
               + gwlo * (pwhi * dp(igam + 1,ipsi) + pwlo * dp(igam + 1,ipsi + 1)) ) &
               /dpg
        vtmu = - ( gwhi * (pwhi * tp(igam,ipsi) + pwlo * tp(igam,ipsi + 1)) &
               + gwlo * (pwhi * tp(igam + 1,ipsi) + pwlo * tp(igam + 1,ipsi + 1)) ) &
               /dpg
        !
        !     * note: (vdpu,vtpu), (vdmu,vtmu) are vectors decomposed into a direction
        !            parallel to the wind, vdp,vdm      and a direction
        !            normal   to the wind, vtp,vtm     (using right-hand rule)
        !     * (vdpu,vtpu) and (vdmu,vtmu) must be rotated through the angle phi,
        !       which the wind makes with the model x-axis
        !       this results in (vdp,vtp) and (vdm,vtm) which are wrt the model
        !       (x,y) (ie zonal and meridional directions)
        !
        vdp = (vdpu * ub(il) - vtpu * vb(il))
        vtp = (vdpu * vb(il) + vtpu * ub(il))
        vdm = (vdmu * ub(il) - vtmu * vb(il))
        vtm = (vdmu * vb(il) + vtmu * ub(il))
        !
        !     * now must represent pressure drag of each wave from representative
        !       ellipse, at angles thetp and thetm say, by single wave formulas:
        !
        !       kp*rav*nav*uav*cos(thetp)*hp**2
        !       km*rav*nav*uav*cos(thetm)*hm**2
        !
        !       that is, we must determine kp and hp, and, km and hm
        !       in order that the single-wave formulas provide the same drag
        !       as (vdp,vtp) and (vdm,vtm)
        !
        !     * note: that (uvdp,uvtp) and (uvdm,uvtm) are the components of unit
        !       vectors of the first and second wave in the model coordinates (x,y)
        !     * for the case of one wave, only the first wave will be used (ie
        !       (uvdp,uvtp) etc.).
        !
        if (iwflg == 2) then
          rmp = sqrt(vdp ** 2 + vtp ** 2)
          uvdp(il) = vdp/rmp
          uvtp(il) = vtp/rmp
          rmm = sqrt(vdm ** 2 + vtm ** 2)
          uvdm(il) = vdm/rmm
          uvtm(il) = vtm/rmm
          csp = vdpu/rmp
          csm = vdmu/rmm
          kp(il) = tfnc * rmp/csp ** 3
          km(il) = tfnc * rmm/csm ** 3
          hpsq(il) = (hwav(il) * csp) ** 2
          hmsq(il) = (hwav(il) * csm) ** 2
        else if (iwflg == 1) then
          vdp = vdp + vdm
          vtp = vtp + vtm
          rmp = sqrt(vdp ** 2 + vtp ** 2)
          uvdp(il) = vdp/rmp
          uvtp(il) = vtp/rmp
          csp = (vdpu + vdmu)/rmp
          kp(il) = tfnc * rmp/csp ** 3
          hpsq(il) = (hwav(il) * csp) ** 2
        else if (iwflg == 0) then
          vdp = vdp + vdm
          vtp = vtp + vtm
          rmp = sqrt(vdp ** 2 + vtp ** 2)
          uvdp(il) = ub(il)
          uvtp(il) = vb(il)
          kp(il) = tfnc * rmp
          hpsq(il) = (hwav(il)) ** 2
        else if (iwflg == - 1) then
          uvdp(il) = ub(il)
          uvtp(il) = vb(il)
          kp(il) = taufac
          hpsq(il) = (hwav(il)) ** 2
        end if
      end if
    end do ! loop 250
    !
    !     * from here on we treat only single wave momentum fluxes
    !     * determine profiles of (negative) momentum flux for each wave
    !       taup and taum
    !
    do il = il1,il2
      if (drag(il) > 0.) then
        umag = uav(il) * uvdp(il) + vav(il) * uvtp(il)
        bfac = rav(il) * nav(il) * umag
        ampbsq(il) = bfac
        hitesq(il) = hpsq(il)
        tv1(il) = kp(il) * gops(il) * bfac * hpsq(il)
      end if
    end do ! loop 255

    do l = ilev,1, - 1
      do il = il1,il2
        if (drag(il) > 0.) then
          if (l > izb(il)) then
            tf1(il,l) = tv1(il)
          else
            umag = max(u(il,l) * uvdp(il) + v(il,l) * uvtp(il),v0)
            bfac = umag * bvfreq(il,l) * pb(il,l)/(rgas * tsgb(il,l))
            hsqmax = fcsq * (umag/bvfreq(il,l)) ** 2
            ratio = ampbsq(il)/bfac
            hsq = min(ratio * hitesq(il),hsqmax)
            hitesq(il) = hsq
            ampbsq(il) = bfac
            tf1(il,l) = kp(il) * gops(il) * bfac * hsq
          end if
        end if
      end do
    end do ! loop 270

    do l = 1,ilev
      do il = il1,il2
        if (drag(il) > 0.) then
          taup(il,l) = tf1(il,l)
        end if
      end do
    end do ! loop 300

    !
    !     * if two-wave scheme then determine stress for second wave
    !
    if (iwflg == 2) then

      do il = il1,il2
        if (drag(il) > 0.) then
          umag = uav(il) * uvdm(il) + vav(il) * uvtm(il)
          bfac = rav(il) * nav(il) * umag
          ampbsq(il) = bfac
          hitesq(il) = hmsq(il)
          tv1(il) = km(il) * gops(il) * bfac * hmsq(il)
        end if
      end do ! loop 305

      do l = ilev,1, - 1
        do il = il1,il2
          if (drag(il) > 0.) then
            if (l > izb(il)) then
              tf1(il,l) = tv1(il)
            else
              umag = max(u(il,l) * uvdm(il) + v(il,l) * uvtm(il),v0)
              bfac = umag * bvfreq(il,l) * pb(il,l)/(rgas * tsgb(il,l))
              hsqmax = fcsq * (umag/bvfreq(il,l)) ** 2
              ratio = ampbsq(il)/bfac
              hsq = min(ratio * hitesq(il),hsqmax)
              hitesq(il) = hsq
              ampbsq(il) = bfac
              tf1(il,l) = km(il) * gops(il) * bfac * hsq
            end if
          end if
        end do
      end do ! loop 320

      do l = 1,ilev
        do il = il1,il2
          if (drag(il) > 0.) then
            taum(il,l) = tf1(il,l)
          end if
        end do
      end do ! loop 350

    end if
    !
    !     * calculate gw tendencies (top and bottom layers first).
    !     * bottom layer keeps initialized value of zero.
    !     * apply gw drag on (um,vm) work arrays to be passed to vrtdfs.
    !
    !     below is the default for imcons=0 (i.e no forcing in upper layer)
    do i = il1,il2
      if (drag(i) > 0.) then
        utendgw(i,1) = 0.
        vtendgw(i,1) = 0.
      end if
    end do ! loop 360


    tndp_x(:,1) = 0.0
    tndp_y(:,1) = 0.0
    tndm_x(:,1) = 0.0
    tndm_y(:,1) = 0.0

    do l = 2,ilev
      do i = il1,il2
        if (drag(i) > 0.) then
          dflx = taup(i,l) - taup(i,l - 1)
          denom = sgbj(i,l) - sgbj(i,l - 1)
          tendfac = dflx/denom
          utendgw(i,l) = - tendfac * uvdp(i)
          vtendgw(i,l) = - tendfac * uvtp(i)
          tndp_x(i,l) = utendgw(i,l)
          tndp_y(i,l) = vtendgw(i,l)
          if (iwflg == 2) then
            dflx = taum(i,l) - taum(i,l - 1)
            tendfac = dflx/denom
            utendgw(i,l) = utendgw(i,l) - tendfac * uvdm(i)
            vtendgw(i,l) = vtendgw(i,l) - tendfac * uvtm(i)
            tndm_x(i,l) = - tendfac * uvdm(i)
            tndm_y(i,l) = - tendfac * uvtm(i)
          end if
          um(i,l) = um(i,l) + ztmst * utendgw(i,l)
          vm(i,l) = vm(i,l) + ztmst * vtendgw(i,l)
        end if
      end do
    end do ! loop 370
    !     do upper layer for imcons=1
    !     in this case the flux is zero above the highest mid level
    !     and it is assummed that the horizontal wavenumber is constant
    !     the wkb component is zero on the upper level

        !     modified logic for imcons=1
        !     previously the total remaining momentum in the wave feild (taup(i,1),taum(i,1))
        !     was deposited in the top model layer to get the downward control effect
        !     however, that amount of momentum could be too much and result in driving the mean flow
        !     in the direction of each wave through the phase speed of the wave (cp=0 for oro)
        !
        !     in this modified version, a check is put in place to ensure that the amount of momentum
        !     being deposited does not exceed the maximum permissible for each wave. any excess momentum
        !     is deposited in successive layers below with the same checks.
        if(imcons == 1) then
           do i=il1,il2
              if(drag(i) > 0.) then
                 !     dfl - the amount of momentum we would like to deposit in the current level
                 !     dft - the amount of momentum we can deposit in the current level
                 dfl=taup(i,1)
                 do l=1,ilev
                    !     denom - model thickness
                    !     umag - magnitude of the wind in the direction of the wave carrying the momentum
                    denom=dsgj(i,l)
                    umag=max(um(i,l)*uvdp(i)+vm(i,l)*uvtp(i),zero)
                    dft=max(min(dfl,umag*denom/ztmst),zero)
                    !     if dft is zero all momentum has been deposited so exit the loop
                    if (dft == zero) then
                      exit
                    else
                      dfl=dfl-dft
                      um(i,l) = um(i,l) - ztmst*dft*uvdp(i)/denom
                      vm(i,l) = vm(i,l) - ztmst*dft*uvtp(i)/denom
                    endif
                 enddo
                 if(iwflg == 2) then
                    dfl=taum(i,1)
                    do l=1,ilev
                       denom=dsgj(i,l)
                       umag=max(um(i,l)*uvdm(i)+vm(i,l)*uvtm(i),zero)
                       dft=max(min(dfl,umag*denom/ztmst),zero)
                       if (dft == zero) then
                         exit
                       else
                         dfl=dfl-dft
                         um(i,l) = um(i,l) - ztmst*dft*uvdm(i)/denom
                         vm(i,l) = vm(i,l) - ztmst*dft*uvtm(i)/denom
                       endif
                    enddo
                 endif
              endif
           enddo
        endif
    !
    !     * if required, get wind along principle
    !       axis (upsi) used for both low-level blocking and
    !       low-level breaking
    !     * also get wind normal to pa and store in gops
    !       since this array is not required any more
    !
    if (ibflg + idflg > 0 .and. iwflg >= 0) then
      do il = il1,il2
        if (drag(il) > 0.) then
          upsi(il) = uav(il) * cpsim(il) + vav(il) * spsim(il)
          vpsi(il) = vav(il) * cpsim(il) - uav(il) * spsim(il)
        end if
      end do ! loop 380
      do l = ilev - 2,2, - 1
        do il = il1,il2
          if (drag(il) > 0. .and. zb(il,l) < sd2(il)) then
            izt(il) = l
          end if
        end do
      end do ! loop 382
    end if
    !
    !     * low-level wave-breaking parameterization
    !
    if (idflg /= 0 .or. iwflg >= 0) then
       !
       !     * check for drag enhancement due to wavebreaking near
       !       the surface
       !     * check for upslope flow on 2d topography
       !       and do not allow low-level breaking
       !
       do il = il1,il2
         if (drag(il) > 0.) then
           fr = nouav(il) * sd2(il)
           fs = fr/fcrit
           if (fs > 1. .and. fs < 3. .and. &
               (alpha(il) < 0.75 .or. &
               abs(delta(il)) < 0.75 .or. &
               upsi(il) * delta(il) < 0.)) then

             enh = (1. + 2. * alpha(il)) * enhance/3.
             if (fs <= 1.5) then
               zeta = 2. * enh * (fs - 1.0)
             else
               zeta = ((3. - fs)/1.5) ** 2 * (1. + enh - (1./1.5) ** 2) &
                      + (1./fs ** 2) - 1.
             end if
             frat = (1. + zeta) * fr ** 2 - fcrit ** 2
             if (iwflg == 2) then
               upp = (uav(il) * uvdp(il) + vav(il) * uvtp(il))
               umm = (uav(il) * uvdm(il) + vav(il) * uvtm(il))
               drgx = (upp ** 3 * kp(il) * uvdp(il) + &
                      umm ** 3 * km(il) * uvdm(il))
               drgy = (upp ** 3 * kp(il) * uvtp(il) + &
                      umm ** 3 * km(il) * uvtm(il))

               drg = sqrt(drgx ** 2 + drgy ** 2)
               udu(il) = drgx/drg
               udv(il) = drgy/drg
             else
               upp = (uav(il) * uvdp(il) + vav(il) * uvtp(il))
               drgx = (upp ** 3 * kp(il) * uvdp(il))
               drgy = (upp ** 3 * kp(il) * uvtp(il))
               drg = sqrt(drgx ** 2 + drgy ** 2)
               udu(il) = uvdp(il)
               udv(il) = uvtp(il)
             end if

             !
             !       get the magnitude of the wind in the direction
             !       of the pressure force
             !
             umag = uav(il) * udu(il) + vav(il) * udv(il)
             sgnm = sign(un,umag)
             drgd = drg * (rav(il)/nav(il)) * frat

             !
             !     * find 3/4 lambda_z wave-breaking level
             !     * first assume that u and n are const up to izt
             !     * since fr/fcrit -> [1.,3.] breaking level must
             !       be higher than izt.
             !
             !     * store phase up to izt level in tv2
             !       store sign of inner product of wind and pressure force
             !             direction in tv3
             !       store magnitude of pressure force in tv4
             !       store last level below breaking level in izw

             tv2(il) = (zb(il,izt(il)) - zb(il,ilev)) * nav(il)/umag
             tv3(il) = sgnm
             tv4(il) = drgd
             izw(il) = izt(il)

             !
             !     * tv1 is flag to indicate whether this parameterization is active
             !
             tv1(il) = fs
           else
             tv1(il) = 0.
           end if
         end if
       end do ! loop 390
       !
       !     * now perform wkb integration in vertical
       !     * store model level just below breaking level in tv2(il)
       !
       do l = ilev - 1,2, - 1
         do il = il1,il2
           if (drag(il) > 0. .and. &
               tv1(il) > 0.5) then
             if (l < izt(il) .and. izw(il) == l + 1) then
               umag = max(tv3(il) &
                      * (urow(il,l) * udu(il) + vrow(il,l) * udv(il)),v0)
               dzp = (zb(il,l) - zb(il,l + 1)) * bvm(il,l)/umag
               tv2(il) = tv2(il) + dzp
               if (tv2(il) < brklev) then
                 izw(il) = l
               else
                 zbreak = zb(il,izw(il))
                 zdiff = brklev - (tv2(il) - dzp)
                 zex = zdiff * umag/bvm(il,l)
                 zbreak = zbreak + zex
                 tv4(il) = tv4(il)/zbreak
                 !
                 !     * store additional fractional drag force in tv5
                 !
                 tv5(il) = tv4(il) * zex/ &
                           (zb(il,izw(il) - 1) - zb(il,izw(il)))
               end if
             end if
           end if
         end do
       end do ! loop 400

       do il = il1,il2
         if (drag(il) > 0. .and. &
             tv1(il) > 0.5) then

           l = izw(il)
           rfct = rgas * tsg(il,l)/p(il,l)
           umag = max(tv3(il) * (urow(il,l) * udu(il) + vrow(il,l) * udv(il)),v0)
           tnd_max = umag/(ztmst)
           tnd = - rfct * tv5(il)
           if (abs(tnd) > tnd_max) tnd = - tv3(il) * tnd_max
           utenddw(il,l) = tnd * udu(il)
           vtenddw(il,l) = tnd * udv(il)
           um(il,l) = um(il,l) + ztmst * utenddw(il,l)
           vm(il,l) = vm(il,l) + ztmst * vtenddw(il,l)
         end if
       end do ! loop 410

       do l = ilev,1, - 1
         do il = il1,il2
           if (drag(il) > 0. .and. &
               tv1(il) > 0.5) then

             if (l > izw(il)) then
               rfct = rgas * tsg(il,l)/p(il,l)
               umag = max(tv3(il) * (urow(il,l) * udu(il) + vrow(il,l) * udv(il)),v0)
               tnd_max = umag/(ztmst)
               tnd = - rfct * tv4(il)
               if (abs(tnd) > tnd_max) tnd = - tv3(il) * tnd_max
               utenddw(il,l) = tnd * udu(il)
               vtenddw(il,l) = tnd * udv(il)
               um(il,l) = um(il,l) + ztmst * utenddw(il,l)
               vm(il,l) = vm(il,l) + ztmst * vtenddw(il,l)
             end if
           end if
         end do
       end do ! loop 420

    end if
    !
    !     * low-level blocking parameterization
    !

    if (ibflg /= 0 .and. iwflg >= 0) then
       !
       !     * do low-level blocking
       !
       do il = il1,il2
         if (drag(il) > 0. .and. &
             hblk(il) > hmin) then

           hb2d = alpha(il) * hblk(il)
           hb3d = (1. - alpha(il)) * hblk(il)

           !
           !     * get effective 2d blocking height
           !
           hbeff = hb2d

           !
           !     * if 2d portion of variance has most of slope in wrong
           !       direction (ie upsi and delta opposite sign) then reduce
           !       2d blocking height appropriately
           !
           if (upsi(il) * delta(il) < 0) then
             hbeff = hbeff * (1. - abs(delta(il)))
           end if

           !
           !     * store magnitude of blocking force along p.a. in tv4 (note this
           !         must be multiplied by the bulk drag coeff cdblk2d or cdblk3d)
           !       store magnitude of blocking force normal to p.a. in tv6
           !         (note this is total magnitude unlike tv4)
           !       store direction vector of principle axis in udu and udv
           !       store sign of inner product of wind and principle axis
           !             direction in tv3
           !       store sign of inner product of wind and major axis
           !             direction in tv5
           !       store effective 2d blocking height in tv1
           !       store 3d blocking height in tv2
           !       store next model base level below 2d blocking height in izw
           !       store next model base level below elevated 3d blocking height
           !             in izt
           !       store next model base level below 3d blocking height in izb

           tfnc = sigx(il) * 0.25/env(il)
           tv4(il) = 0.5 * tfnc * rav(il) * upsi(il) * abs(upsi(il))
           tv6(il) = 0.5 * tfnc * cdblk3d * rav(il) * vpsi(il) * abs(vpsi(il))
           tv3(il) = sign(un,upsi(il))
           tv5(il) = sign(un,vpsi(il))
           tv1(il) = hbeff
           tv2(il) = hb3d
           izw(il) = ilev
           izt(il) = ilev
           izb(il) = ilev
         else
           tv1(il) = - 1.
         end if
       end do ! loop 460

       !
       !     * find height of 2d, elevated 3d, and 3d blocking level
       !
       do l = ilev - 1,2, - 1
         do il = il1,il2
           if (drag(il) > 0. .and. &
               tv1(il) > - 0.5) then

             hbeff = tv1(il)
             hb3d = tv2(il)
             hbtot = hbeff + hb3d
             if (zb(il,l) <= hbeff) then
               izw(il) = l
             end if
             if (zb(il,l) <= hbtot) then
               izt(il) = l
             end if
             if (zb(il,l) <= hb3d) then
               izb(il) = l
             end if
           end if
         end do
       end do ! loop 470
       !
       !     * first do end-point tendencies of blocking layers
       !
       do il = il1,il2
         if (drag(il) > 0. .and. &
             tv1(il) > - 0.5) then

           lw = izw(il)
           lt = izt(il)
           lb = izb(il)
           hbeff = tv1(il)
           hb3d = tv2(il)
           hbtot = hbeff + hb3d
           spsi = tv3(il)

           !
           !     * evaluate blocking tendency at top of 2d layer
           !

           drgb = cdblk2d * tv4(il)
           drgtop = drgb * (hbeff - zb(il,lw))/ &
                    (zb(il,lw - 1) - zb(il,lw))
           rfct = rgas * tsg(il,lw)/p(il,lw)

           umag = max(spsi &
                  * (urow(il,lw) * cpsim(il) + vrow(il,lw) * spsim(il)),v0)

           !
           !     * set the maximum alowable tendecy based on umag
           !       note umag, and therefore tnd_max, is positive.
           !
           tnd_max = umag/(ztmst)
           !
           !     * tnd is the tendency we would like to impose (with
           !       the correct sign)
           !
           tnd = - rfct * drgtop
           !
           !     * check to see if it exceeds the maximum.  if it
           !       does then set tnd to tnd_max with correct sign
           !
           if (abs(tnd) > tnd_max) tnd = - spsi * tnd_max
           utendllb(il,lw) = tnd * cpsim(il) + utendllb(il,lw)
           vtendllb(il,lw) = tnd * spsim(il) + vtendllb(il,lw)

           !
           !     * evaluate blocking tendency at top and bottom
           !       of elevated 3d layer
           !

           !
           !     * if not even one level extra then leave out 3d blocking
           !
           if (lw > lt) then

             !
             !     * apply 3d blocking tendecies in direction along pa
             !

             drgb = cdblk3d * tv4(il)
             drgbot = drgb * (zb(il,lw - 1) - hbeff)/ &
                      (zb(il,lw - 1) - zb(il,lw))
             drgtop = drgb * (hbtot - zb(il,lt))/ &
                      (zb(il,lt - 1) - zb(il,lt))

             rfct = rgas * tsg(il,lw)/p(il,lw)
             umag = max(spsi &
                    * (urow(il,lw) * cpsim(il) + vrow(il,lw) * spsim(il)),v0)
             tnd_max = umag/(ztmst)
             tnd = - rfct * drgbot
             if (abs(tnd) > tnd_max) tnd = - spsi * tnd_max
             utendllb(il,lw) = tnd * cpsim(il) + utendllb(il,lw)
             vtendllb(il,lw) = tnd * spsim(il) + vtendllb(il,lw)

             rfct = rgas * tsg(il,lt)/p(il,lt)
             umag = max(spsi &
                    * (urow(il,lt) * cpsim(il) + vrow(il,lt) * spsim(il)),v0)
             tnd_max = umag/(ztmst)
             tnd = - rfct * drgtop
             if (abs(tnd) > tnd_max) tnd = - spsi * tnd_max
             utendllb(il,lt) = tnd * cpsim(il) + utendllb(il,lt)
             vtendllb(il,lt) = tnd * spsim(il) + vtendllb(il,lt)

           end if

           !
           !     * apply 3d blocking tendecies in direction normal to pa
           !

           spsi = tv5(il)
           drgb = tv6(il)
           drgtop = drgb * (hbeff - zb(il,lb))/ &
                    (zb(il,lb - 1) - zb(il,lb))

           rfct = rgas * tsg(il,lb)/p(il,lb)

           !
           !     * rotate unit vectors to point normal to principle axis
           !
           umag = max(spsi &
                  * ( - urow(il,lb) * spsim(il) + vrow(il,lb) * cpsim(il)),v0)
           tnd_max = umag/(ztmst)
           tnd = - rfct * drgtop
           if (abs(tnd) > tnd_max) tnd = - spsi * tnd_max
           utendllb(il,lb) = - tnd * spsim(il) + utendllb(il,lb)
           vtendllb(il,lb) = tnd * cpsim(il) + vtendllb(il,lb)

         end if

       end do ! loop 480

       !
       !
       do l = ilev,1, - 1
         do il = il1,il2
           if (drag(il) > 0. .and. &
               tv1(il) > - 0.5) then

             lw = izw(il)
             lt = izt(il)
             lb = izb(il)

             !
             !     * 2d blocking layer tendencies
             !
             if (l > lw) then
               rfct = rgas * tsg(il,l)/p(il,l)
               spsi = tv3(il)
               umag = max(spsi &
                      * (urow(il,l) * cpsim(il) + vrow(il,l) * spsim(il)),v0)
               drgb = cdblk2d * tv4(il)
               tnd_max = umag/(ztmst)
               tnd = - rfct * drgb
               if (abs(tnd) > tnd_max) tnd = - spsi * tnd_max
               utendllb(il,l) = tnd * cpsim(il) + utendllb(il,l)
               vtendllb(il,l) = tnd * spsim(il) + vtendllb(il,l)
             end if

             !
             !     * elevated 3d blocking layer tendencies
             !
             if (l < lw .and. l > lt) then
               rfct = rgas * tsg(il,l)/p(il,l)
               spsi = tv3(il)
               umag = max(spsi &
                      * (urow(il,l) * cpsim(il) + vrow(il,l) * spsim(il)),v0)
               drgb = cdblk3d * tv4(il)
               tnd_max = umag/(ztmst)
               tnd = - rfct * drgb
               if (abs(tnd) > tnd_max) tnd = - spsi * tnd_max
               utendllb(il,l) = tnd * cpsim(il) + utendllb(il,l)
               vtendllb(il,l) = tnd * spsim(il) + vtendllb(il,l)
             end if

             !
             !     * 3d blocking layer tendencies
             !
             if (l > lb) then
               rfct = rgas * tsg(il,l)/p(il,l)
               spsi = tv5(il)
               drgb = tv6(il)
               umag = max(spsi &
                      * ( - urow(il,l) * spsim(il) + vrow(il,l) * cpsim(il)),v0)
               tnd_max = umag/(ztmst)
               tnd = - rfct * drgb
               if (abs(tnd) > tnd_max) tnd = - spsi * tnd_max
               utendllb(il,l) = - tnd * spsim(il) + utendllb(il,l)
               vtendllb(il,l) = tnd * cpsim(il) + vtendllb(il,l)
             end if

             !
             !     * update um and vm
             !
             um(il,l) = um(il,l) + ztmst * utendllb(il,l)
             vm(il,l) = vm(il,l) + ztmst * vtendllb(il,l)


           end if

         end do
       end do ! loop 490

    end if

  end if ! lengw conditional

  do l = 1,ilev
    do i = il1,il2
      utendgw(i,l) = utendgw(i,l) + utenddw(i,l) + utendllb(i,l)
      vtendgw(i,l) = vtendgw(i,l) + vtenddw(i,l) + vtendllb(i,l)
    end do
  end do ! loop 510

  tdox = 0.0
  tdoy = 0.0
  ftox = 0.0
  ftoy = 0.0
  taup_x = 0.0
  taup_y = 0.0
  taum_x = 0.0
  taum_y = 0.0
  do l = 1,ilev
    do il = il1,il2
      if (drag(il) > 0.) then
        rft = p(il,l)/(rgas * tsg(il,l))
        unitpx = uvdp(il)
        unitpy = uvtp(il)
        unitmx = uvdm(il)
        unitmy = uvtm(il)
        taup_x(il,l) = - (taup(il,l)) * unitpx/gops(il)
        taup_y(il,l) = - (taup(il,l)) * unitpy/gops(il)
        taum_x(il,l) = - (taum(il,l)) * unitmx/gops(il)
        taum_y(il,l) = - (taum(il,l)) * unitmy/gops(il)
        ftox(il,l) = taum_x(il,l) + taup_x(il,l)
        ftoy(il,l) = taum_y(il,l) + taup_y(il,l)

        tdox(il,l) = tndp_x(il,l) + tndm_x(il,l)
        tdoy(il,l) = tndp_y(il,l) + tndm_y(il,l)
      end if
    end do
  end do

  if (ifizgwd /= 0) then

    !
    !       * store orographic gwd adjusted wind to later determine
    !       * its tendency.
    !

    do l = 1,ilev
      do i = il1,il2
        ugrow(i,l) = um(i,l)
        vgrow(i,l) = vm(i,l)
      end do
    end do ! loop 520
  end if

  !     * usrow,uvrow contain non-oro gwd tendency.
  !     * apply non-oro tendency here.

  do l = 1,ilev
    do i = il1,il2
      um(i,l) = um(i,l) + ztmst * unotnd(i,l)
      vm(i,l) = vm(i,l) + ztmst * vnotnd(i,l)
      utendgw(i,l) = utendgw(i,l) + unotnd(i,l)
      vtendgw(i,l) = vtendgw(i,l) + vnotnd(i,l)
    end do
  end do ! loop 525
  !
  if (ifizgwd /= 0) then
    !
    !       * store non-orographic gwd adjusted wind to later determine
    !       * its tendency.
    !

    do l = 1,ilev
      do i = il1,il2
        usrow(i,l) = um(i,l)
        vsrow(i,l) = vm(i,l)
      end do
    end do ! loop 530
  end if

  !
  !     * apply roof drag.
  !
  if (dampfac) then
    if (.not.switch_mam .or. (switch_mam .and. idamp == 1)) then
      do l = 1,ilev
        do i = il1,il2
          velmod       = sqrt (um(i,l) ** 2 + vm(i,l) ** 2)
          velrat       = max(velmod/qvcrit - 1.,zero)
          dfac         = velrat/(ztmst)
          denom        = un + ztmst * dfac
          um(i,l)    = um(i,l)/denom
          vm(i,l)    = vm(i,l)/denom
          utendgw(i,l) = utendgw(i,l) - dfac * um(i,l)
          vtendgw(i,l) = vtendgw(i,l) - dfac * vm(i,l)
        end do
      end do ! loop 310

    else
!
!     * depth of non-zonal sponge (km)
!
      spng_depth = 18.
!
!     * maximum value of non-zonal sponge coefficient (1/sec)
!
      spng_coef = 3.6e-5
!
!     * log-pressure height (km) at top level
!
      flonsl = float(il2-il1+1)
      zsum = zero
      do i=il1,il2
        z = -7.*log(sgj(i,1))
        zsum = z + zsum
      enddo ! loop 604
      ztop = zsum / flonsl
!
!     * log-pressure height of bottom of sponge (km)
!
      zspong = ztop - spng_depth

      !       * initialize zonal mean wind to zero.

      do l = 1,ilev
        do i = il1,il2
          umean(i,l) = zero
          vmean(i,l) = zero
          dzav(i,l)  = zero
        end do
      end do ! loop 602

      !       * calculate zonal mean winds if using nonzonal sponge.
      !       * the use of chained latitudes means that the zonal average
      !       * must be calculated for each latitude.
      !
      flonsl = float(il2-il1+1)
      do l = 1,ilev
        usum(l) = zero
        vsum(l) = zero
        dsum(l) = zero
        do i = il1,il2
          usum(l) = usum(l) + um(i,l)
          vsum(l) = vsum(l) + vm(i,l)
          zscht   = max( - 7. * log(sgj(i,l)) - zspong,zero)
          dsum(l) = zscht + dsum(l)
        end do ! loop 605
        !
        do i = il1,il2
          umean(i,l) = usum(l) / flonsl
          vmean(i,l) = vsum(l) / flonsl
          dzav(i,l)  = dsum(l) / flonsl
        end do ! loop 610
      end do ! loop 620

      !       * use parabolic-shaped profile.

      do l = 1,ilev
        do i = il1,il2
          dfac   = spng_coef*(dzav(i,l)/dzav(i,1))**2
          denom  = 1.0 + ztmst * dfac
          um(i,l)    = ( um(i,l) + ztmst * dfac * umean(i,l) ) &
                       / denom
          vm(i,l)    = ( vm(i,l) + ztmst * dfac * vmean(i,l) ) &
                       / denom

          !           sponge and evd drag applied on non-zonal wind only.

          utspng(i,l)  =  - dfac * ( um(i,l) - umean(i,l) )
          vtspng(i,l)  =  - dfac * ( vm(i,l) - vmean(i,l) )
          utendgw(i,l) = utendgw(i,l) + utspng(i,l)
          vtendgw(i,l) = vtendgw(i,l) + vtspng(i,l)

        end do
      end do ! loop 630

    end if

  end if

  !
  if (ifizgwd /= 0) then
    !
    !       * store non-orographic gwd adjusted wind to later determine
    !       * its tendency.
    !
    do l = 1,ilev
      do i = il1,il2
        ufrow(i,l) = um(i,l)
        vfrow(i,l) = vm(i,l)
      end do
    end do
  end if

  !-----------------------------------------------------------------------------
  return
end subroutine gwdfl17
!> \file
!! \htmlonly
!!\(
!!   \def\D{{\boldsymbol D}}
!!   \def\drag{{\boldsymbol drag}}
!!   \def\F{{\boldsymbol F}}
!!   \def\Fp{{\boldsymbol F}_p}
!!   \def\I{{\boldsymbol I}}
!!   \def\U{{\boldsymbol U}}
!!   \def\ta{{\boldsymbol \tau}}
!!   \def\xup{{\boldsymbol {\hat x}'}}
!!   \def\yunit{{\boldsymbol {\hat y}}}
!!\)
!!\endhtmlonly
!! \section sec_2 Theoretical basis
!!\n
!! There are three principle components of drag, \f$\ta_{total}\f$, derived in this
!! orographic gravity-wave drag (GWD) parameterization:
!!\n
!! \f{equation}{
!! \ta_{total} = \ta_{free} + \ta_d + \ta_b,
!! \f}
!!\n
!! where, \f$\ta_{free}\f$ is the drag due to the wave breaking of freely
!! propagating orographic gravity waves; \f$\ta_d\f$ is an enhancement of wave-drag
!! associated with low-level wave breaking (ie within the first vertical
!! wavelength above the surface); and \f$\ta_b\f$ is the drag due to
!! low-level orographic blocking. The approach follows the pioneering work of
!! \cite Lott_Miller1997 in which the subgrid orography in each GCM
!! grid cell is described by a representative elliptical barrier. This
!! allows the fully 3D linear internal gravity-wave solutions of
!! \cite Phillips1984 to be used to determine the surface drag and
!! describe the behaviour of the gravity waves.
!!\n
!! \subsection ssec_1 Representation of Subgrid Orography
!!\n
!! Given a high-resolution datset of the Earth's topography, say \f$H\f$,
!! the topographic height resolved in each model grid cell is essentially
!! \f$<H>\f$, where the angle brackets denote an area average over each
!! model grid cell. In this case, it is straight forward to define the
!! subgrid topography, \f$h'\f$ as \f$h' = H - <H>\f$. (See Section 2 of
!! \cite Scinocca_McFarlane2000 for a detailed discussion of the
!! subtitles surrounding the definition of the subgrid topography
!! actually used in the spectral version of the model.) The
!! high-resolution dataset used for this and all previous versions of this
!! subroutine is the 5 minute ETOPO5 dataset (ETOPO5
!! https://www.ngdc.noaa.gov/mgg/global/etopo5.HTML)
!!\n
!! Following \cite Lott_Miller1997, the subgrid topography \f$h\f$ is
!! idealized by employing a representative elliptical barrier of the
!! form:
!!\n
!! \f{equation}{
!! h_e(x',y') = { h_o \over [1+(x'/a)^2+(y'/b)^2 ]^{\nu} },
!! \f}
!!\n
!! where \f${(x',y')}\f$ is a local rotated coordinate frame with \f$x'\f$
!! directed along the minor axis \f$a\f$ of the ellipse. The exponent \f$\nu\f$
!! represents the curvature with which the ellipse reaches it peak along
!! the minor axis.
!!\n
!! Six parameters are derived from the sub-grid topography to characterize
!! its properties in each GCM grid box. The first four these, \f$\sigma,
!! \gamma, \psi\f$ and \f$\sigma_x\f$ are determined following the methodology
!! outlined in \cite Lott_Miller1997. The last two, \f$\alpha\f$ and
!! \f$\delta\f$ are particular to this parameterization. Physically, \f$h_o=2
!! \sigma\f$, where \f$\sigma\f$ is the RMS value of \f$h'\f$ over the GCM grid
!! cell; \f$\gamma = (a/b)\f$, the eccentricity of the ellipse; \f$\psi\f$ is the
!! angle of orientation of the minor axis with respect to due east;
!! \f$\sigma_x\f$ is the RMS slope along the \f$\psi\f$ direction; \f$\alpha\f$
!! represents the fraction of the topography that is ridge-like along the
!! major axis; and \f$\delta\f$ indicates whether the ridge-like structure is
!! predominantly up-gradient, down gradient, or centred in the GCM grid cell.
!!\n
!! \subsection ssec_2 Inverse Froude Numbers and Orographic Flow Regimes
!!\n
!! The surface drag (ie force on the solid earth due to the flow over
!! \f$h'\f$) is an important quantity as it is equal and oppositely
!! directed to the integrated momentum ultimately transferred to the flow
!! (ie Newton's Third Law). The parameterization in a nutshell is, first
!! determine the surface drag and then determine the vertical distribution of
!! how that amount of momentum gets transferred to the large-scale flow.
!!\n
!! The nondimensional parameter which primarily governs the surface drag
!! is the inverse Froude number:
!!\n
!! \f{equation}{
!! F_o = {N_o h_o \over U_o},
!! \f}
!!\n
!! where \f$N_o\f$ is the buoyancy frequency, \f$h_o\f$ is the maximum height of
!! the topography, \f$U_o\f$ is the horizontal wind, and both \f$N_o\f$ and \f$U_o\f$
!! are assumed to be constant. (In the parameterization, \f$U_o\f$ and \f$N_o\f$
!! are determined by averaging the flow from the surface up to \f$h_o\f$.)
!! Physically, \f$F_o\f$ is the nondimensional height of the topography. As
!! discussed in \cite Scinocca_McFarlane2000, observations and direct
!! numerical modelling have identified three surface drag regimes as
!! \f$F_o\f$ progressively increases. These are related to: linear wave
!! dynamics; nonlinear wave dynamics (downslope flows); and near
!! surface flow dynamics (blocking).
!!\n
!! In the first regime, at small \f$F_o\f$, the problem is linear and the
!! parameterization models just the freely propagating mountain-wave
!! field. Due to the ambient density decrease with height, the mountain
!! wave must grow in amplitude with height to conservatively transport
!! horizontal momentum (i.e. constant vertical flux of horizontal
!! momentum - \f$\ta_{free}\f$). At some elevation well away from the
!! surface, the amplitude eventually exceeds a critical value, the wave
!! becomes unstable, and then begins to break and deposit its momentum
!! into the mean flow (ie a vertical reduction, or divergence, of
!! momentum flux). The critical amplitude value can be expressed as a
!! local inverse Froude number \f$F_{crit} = N A / U\f$, where \f$N\f$ and \f$U\f$
!! are the local basic state buoyancy and horizontal wind (relative to
!! wave phases) and \f$A\f$ is the amplitude (or free-stream deflection) of
!! the wave. \f$F_{crit}\f$ is a tunable parameter.
!!\n
!! In the second regime, at moderate values of \f$F_o\f$ which are in excess
!! of the critical value (ie \f$ F_o > F_{crit}\f$), two additional
!! physical processes occur: downslope windstorm amplification, and
!! low-level topographic blocking. When \f$F_o\f$ exceeds \f$F_{crit}\f$, this
!! implies that the mountain wave is unstable within its first vertical
!! wavelength above the surface. Numerical studies have shown that this
!! leads to downslope windstorm conditions that can increase the surface
!! drag by several times the linear value given by
!! \cite Phillips1984. In this instance, the amount of enhanced
!! surface drag in excess of the linear-wave value associated with
!! \f$F_{crit}\f$ (ie \f$\ta_d\f$) is deposited evenly between the surface and 3/4 of a
!! hydrostatic vertical wavelength \f$\lambda_{zo} = 2 \pi U_o/N_o\f$. For low-level
!! blocking, following fully nonlinear simulations, the nondimensional
!! blocking height upstream of the topography is \f$h_{block} = F_o -
!! F_{crit}\f$. A form drag formulation is used in the region below
!! \f$h_{block}\f$ (ie \f$\ta_b\f$).
!!\n
!! \section sec_3 Drag Components
!! \subsection ssec_3 Freely Propagating GWD
!!\n
!! Two sinusoidal waves are used to transport horizontal momentum
!! vertically in this scheme. The orientation and amount of momentum
!! contained in each wave is equal and oppositely directed to the linear
!! wave theory surface drag \cite Phillips1984 integrated over the
!! half-space on either side of the low-level wind \f$\U_o\f$ encountering
!! the orography. In this way the scheme accounts for anisotropy in the
!! orographic wave field and its interaction with the flow aloft.
!! Details of how the surface wave drag is derived and then represented by
!! the two sinusoidal waves can be found in
!! \cite Scinocca_McFarlane2000 and illustrated in their Fig. 6). The total
!! surface wave drag derived for each half space may be written:
!!\n
!! \f{equation}{
!! \F^+_p(\gamma,\psi) = \Gamma \, \D^+(\gamma,\psi)
!! = \Gamma [\,D^+(\gamma,\psi),T^+(\gamma,\psi)\,]
!! \f}
!!\n
!! and
!!\n
!! \f{equation}{
!! \F^-_p(\gamma,\psi) = \Gamma \, \D^-(\gamma,\psi)
!! = \Gamma [\,D^-(\gamma,\psi),T^-(\gamma,\psi)\,] ,
!! \f}
!!\n
!! where
!!\n
!! \f{equation}{
!! \Gamma =
!! \begin{cases}
!! \Gamma^{linear}\,= G(\nu) (\rho_o/2) U_o^2 F_o {\sigma}_x,
!! & 0 \leq F_o \leq F_{crit} \cr
!! \Gamma^{c} \qquad = G(\nu) (\rho_o/2) U_o^2 F_{crit} {\sigma}_x,
!! & F_o > F_{crit}. \cr
!! \end{cases}
!! \f}
!!\n
!! Superscripts +/- correspond to right/left half-space integrations.
!! The scaling factor \f$G(\nu)\f$ is a tunable parameter with limiting
!! values of \f$1/2 \leq G(\nu) \leq 2\f$, which accounts for the influence
!! of the vertical cross section of the elliptical barrier (eq 6.6 of
!! \cite Phillips1984). Following direct numerical simulations of
!! flow over 3D elliptical barriers, when the nondimensional height of the
!! topography, \f$F_o\f$, is in excess of the critical value, \f$F_{crit}\f$, a
!! residual wave with amplitude \f$F_{crit}\f$ escapes the near surface flow
!! and propagates aloft.
!!\n
!! The drag vector components \f$[\,D^+,T^+,]\f$ and \f$[\,D^-,T^-,]\f$ involve a
!! complex integration over incomplete elliptic integrals, which must be
!! performed numerically at each timestep in each AGCM grid box. For
!! purposes of efficiency, these quantities are discretized and
!! precalculated for \f$\gamma\f$ and \f$\psi\f$ in the ranges \f$0 \leq \gamma
!! \leq 1\f$ and \f$-\pi/2 \leq \psi \leq \pi/2\f$ and placed in a lookup table
!! for use at runtime. The lookup table is brought into the GWDFLxx
!! fortran routine through the common group GWDTABL.
!!\n
!! The momentum flux in each parameterized wave is taken to be \f$\ta^+ = -
!! \F^+_p\f$ and \f$\ta^- = - \F^-_p\f$. Expressions for the two linear waves
!! may be written as:
!!\n
!! \f{equation}{
!! |\ta^+| = {1 \over 2} \mu^+ \rho_o N_o U_o \cos \theta^+ (h^+_o)^2 = | \F^+_p |
!! \f}
!!\n
!! and
!!\n
!! \f{equation}{
!! |\ta^-| = {1 \over 2} \mu^- \rho_o N_o U_o \cos \theta^- (h^-_o)^2 = | \F^-_p | ,
!! \f}
!!\n
!! where
!!\n
!! \f{equation}{
!! \theta^+ (\gamma, \psi) = \arctan ( T^+ / D^+); \qquad
!! \theta^- (\gamma, \psi) = \arctan ( T^- / D^-),
!! \f}
!!\n
!! \f$\ta_{free} = \ta^+ + \ta^-\f$, \f$\mu^+\f$ and \f$\mu^-\f$ are effective horizontal wavenumbers of the two waves, and \f$h^+_o\f$ and
!! \f$h^-_o\f$ are the free-stream deflections, or amplitudes, of the two
!! waves at launch. It remains then to determine the wavenumber and
!! amplitude of each wave given the above constraints. Two approaches are considered in
!! \cite Scinocca_McFarlane2000 - one in which the two waves interact
!! and one in which they do not. In this scheme the
!! waves are non-interacting. This results in:
!!\n
!! \f{equation}{
!! \begin{aligned}
!! h^+_o &= \cos \theta^+ \, \min( h_o, U_o F_{crit} / N_o), \cr
!! h^-_o &= \cos \theta^- \, \min( h_o, U_o F_{crit} / N_o), \cr
!! \mu^+ &= \cos^{-3} \theta^+ \, {G \sigma_x \over 2 \sigma} \, |\D^+|, \cr
!! \mu^- &= \cos^{-3} \theta^- \, {G \sigma_x \over 2 \sigma} \,
!! |\D^-|\cr
!! \end{aligned}
!! \f}
!!\n
!! Once each wave is launched, the vertical transport and dissipation of
!! the wave is modelled independently in an identical manner to that described in
!! \cite McFarlane1987.
!!\n
!! \subsection ssec_4 Drag due to low-level wave breaking
!!\n
!! Following a variety of direct numerical simulations of nonlinear
!! topographically forced flows (eg see \cite Scinocca_McFarlane2000), a
!! defensible empirical expression for the excess surface stress induced
!! by low-level wave breaking when \f$F_{crit} \leq F \leq 3 F_{crit}\f$
!! is:
!!\n
!! \f{equation}{
!! \tau_d =
!! \begin{cases}
!! 0 & \hbox{when} \,\, \alpha \geq 0.75, \,\, |\delta| \geq 0.75
!! \,\, \hbox{and} \,\,\delta (\U_o \cdot \xup) > 0 \cr
!! (1+\beta(F)) \tau^{linear} -\tau^{c} & \hbox{otherwise}, \cr
!! \end{cases}
!! \f}
!!\n
!! where \f$\tau^{linear} = - \Gamma^{linear} |\D|\f$ is the surface stress
!! calculated from linear theory, \f$\tau^{c} = - \Gamma^{c} |\D|\f$ is the
!! critical value of stress associated with the residual wave field,
!! \f$1+\beta(F)\f$ is the amplification factor of the surface stress
!! relative to the linear theory value \f$\tau^{linear}\f$, and \f$\xup\f$ is a
!! unit vector along the minor axis relative to due East. For grid cells
!! with \f$\alpha \geq 0.75\f$, \f$|\delta| \geq 0.75\f$ (i.e. the subgrid
!! topography is essentially 2D with slope of predominantly one sign), we
!! check to ensure that the flow is directed downslope (i.e. \f$\delta
!! (\U_o \cdot \xup) < 0\f$). If it is not, then we set \f$\tau_d = 0\f$ (i.e.
!! downslope-flow effects are not allowed to occur in grid cells where
!! the flow is essentially all up-slope).
!!\n
!! The maximum amplification factor, \f$1+\beta_{max}\f$ say, is made to
!! depend on the ridge-like nature of the subgrid topography by letting.
!!\n
!! \f{equation}{
!! \beta_{max}= (1 + 2 \alpha).
!! \f}
!!\n
!! In keeping with the results of numerical studies, this expression
!! implies maximum amplification factors that range from
!! \f$1+\beta_{max}=2\f$ for fully 3D topography to \f$1+\beta_{max}=4\f$ for
!! fully 2D topography. A simple continuous function for \f$\beta(F)\f$ is
!! constructed over the range \f$F_{crit} \leq F \leq 3 F_{crit}\f$:
!!\n
!! \f{equation}{
!! \beta(F) =
!! \begin{cases}
!! 2 \beta_{max} (\hat{F}-1), \qquad & 1\leq \hat{F} < 1.5 \cr
!! [1+\beta_{max} - (1 / 1.5)^2] [(3-\hat{F})/1.5]^2 + \hat{F}^{-2} - 1 ,
!! \qquad & 1.5 \leq \hat{F} \leq 3, \cr
!! \end{cases}
!! \f}
!!\n
!! where \f$\hat{F} = F / F_{crit}\f$.
!!\n
!! When the inverse Froude number falls in the range \f$F_{crit} \leq F
!! \leq 3 F_{crit}\f$ a WKB integration of the vertical phase of the wave
!! is performed to determine the elevation of wave breaking \f$z_b\f$ via:
!!\n
!! \f{equation}{
!! {N_o h_o \over U_o} + \int_{h_o}^{z_b} N(z)/U(z) dz = 3 \pi / 2.
!! \f}
!!\n
!!\n
!! Finally, the excess stress is reduced linearly from a value of \f$\ta_d\f$
!! at the surface to a value of zero at the breaking level \f$z_b\f$
!! resulting in a constant drag force of magnitude \f$|\ta_d / z_b|\f$ below
!! the level of wave breaking.
!!\n
!! \subsection ssec_5 Drag due to near-surface flow dynamics
!!\n
!! Form drag is used to model the low-level drag associated with upstream
!! blocking and lee-vortex dynamics when \f$F \geq F_{crit}\f$. This implies a
!! surface stress arising from \f$\Lambda\f$ identical elliptical obstacles
!! of the form:
!!\n
!! \f{equation}{
!! \ta_b = - {1 \over 2} {\Lambda \over L^2} \rho_o C h_b l_b \U_o |\U_o|
!! \f}
!!\n
!! or
!!\n
!! \f{equation}{
!! \ta_b = - {1 \over 2} {\sigma_x \over 4 \sigma} \rho_o C {U_o \over
!! N_o} (F - F_{crit}) \U_o |\U_o|,
!! \f}
!!\n
!! where \f$C\f$ is a bulk drag coefficient, \f$h_b = (U_o / N_o) (F -
!! F_{crit})\f$ is the height of the blocked layer, \f$l_b = b\f$
!! (the major axis of the ellipse) is the width
!! of the blocked layer, \f$L^2\f$ is the area of the GCM grid cell, and
!! \f$\Lambda = L^2 / 4ab = L^2 \sigma_x / 4b \sigma\f$.
!!\n
!! The magnitude, {\it and direction}, of \f$\ta_b\f$ are made to vary with
!! the low-level flow in the following way: The low-level wind \f$\U_o\f$ is
!! decomposed into components which are parallel (\f$\U^{\parallel}_o\f$) and
!! perpendicular (\f$\U^{\perp}_o\f$) to the minor axis of the representative
!! ellipse, and form drag is applied independently to each of these
!! components of the flow.
!!\n
!! For grid cells characterized by large values of \f$\alpha\f$, the
!! \f$\U^{{\parallel}}_o\f$ component of the flow encounters the 2D barrier \f$h^{2D}\f$
!! plus the 3D perturbation \f$h^{3D}\f$, while the \f$\U^{\perp}_o\f$ component
!! of the flow encounters only the \f$h^{3D}\f$ perturbation (e.g. see
!! illustration of \f$h^{2D}\f$ and \f$h^{3D}\f$ for \f$\alpha=0.93\f$ example in
!! Fig. 3 of \cite Scinocca_McFarlane2000. For large \f$\alpha\f$ then,
!! \f$\U^{{\parallel}}_o\f$ should be blocked up to a greater height than
!! \f$\U^{\perp}_o\f$. Also, 2D topographic barriers imply larger bulk drag
!! coefficients than do 3D obstacles. Therefore, we have taken the
!! stress at the surface associated with each component of the flow to
!! have the form:
!!\n
!! \f{equation}{
!! \begin{aligned}
!! \ta^{{\parallel}}_b &= - {1 \over 2} {\sigma_x \over 4 \sigma} \rho_o
!! \U^{{\parallel}}_o |\U^{{\parallel}}_o| ( C^{2D} h^{2D}_b +
!! C^{3D}h^{3D}_b )
!! , \qquad &F \geq F_{crit} \cr
!! \ta^{\perp}_b &= -{1 \over 2} {\sigma_x \over 4 \sigma} \rho_o C^{3D} h^{3D}_b
!! \U^{\perp}_o |\U^{\perp}_o|, =
!! &F \geq F_{crit} \cr
!! \end{aligned}
!! \f}
!!\n
!! where
!!\n
!! \f{equation}{
!! \begin{aligned}
!! h^{2D}_b &=
!! \begin{cases}
!! (U_o / N_o)(F-F_{crit})\, \alpha \, (1 - |\delta|) & \hbox{for} \,\,\delta \U_o \cdot \xup < 0 \cr
!! (U_o / N_o)(F-F_{crit})\, \alpha & \hbox{otherwise}
!! \end{cases}
!! \\
!! h^{3D}_b &=
!! {U_o \over N_o}(F-F_{crit}) (1 - \alpha), \cr
!! \end{aligned}
!! \f}
!!\n
!! When \f$\delta \U_o \cdot \xup < 0\f$ the flow normal to the 2D ridge is
!! more down-slope than up-slope. The factor \f$(1 - |\delta|)\f$ reduces
!! the blocking height in these cases with \f$h^{2D}_b \rightarrow 0\f$ when
!! \f$|\delta| \rightarrow 1\f$. The net result being that, no 2D blocking
!! occurs in cases when the slope of \f$h^{2D}\f$ is predominantly of one
!! sign and the flow is directed down that slope.
!! The vertical profile of each component of \f$\ta\f$ is assumed to be such
!! as to give uniform drag over the following elevations:
!!\n
!! \f{equation}{
!! \begin{aligned}
!! \qquad \drag^{\parallel} &=
!! \begin{cases}
!! {\displaystyle - {1 \over 2} {\sigma_x \over 4 \sigma} \rho_o C^{2D}
!! \U^{\parallel}_o |\U^{\parallel}_o|},&
!! \qquad \qquad 0 \leq z \leq h^{2D}_b; \cr
!! \\
!! {\displaystyle -{1 \over 2} {\sigma_x \over 4 \sigma} \rho_o C^{3D}
!! \U^{\parallel}_o |\U^{\parallel}_o|},& \qquad h^{2D}_b < z \leq h^{2D}_b + h^{3D}_b ,\cr \cr
!! \end{cases}
!! \\
!! \drag^{\perp} &= \quad
!! - {1 \over 2} {\sigma_x \over 4 \sigma} \rho_o C^{3D} \U^{\perp}_o |\U^{\perp}_o|,
!! \,\,\, \qquad \qquad 0 \leq z \leq h^{3D}_b .&\cr
!! \end{aligned}
!! \f}
!!\n
!!\n
!! From these expressions for form drag we can see that \f$\U^{{\parallel}}_o\f$ will be
!! retarded more strongly and over a deeper layer than \f$\U^{\perp}_o\f$ when
!! the subgrid topography is ridge-like. This implies that this
!! implementation of form drag has the ability to change the direction of
!! the flow so that it is more parallel to unresolved topographic ridges.
!! In the situation that the subgrid topography displays little or
!! no ridge-like structure, we have \f$h^{2D}_b \rightarrow 0\f$, \f$h^{3D}_b
!! \rightarrow h_b\f$, and we recover the usual result that the form drag
!! simply retards the the total flow \f$\U_o\f$ with no change in its
!! direction.
!!\n
!! \section sec_4 Additional Actions
!!\n
!! This routine takes as input the non-orographic GWD tendencies
!! calculated in an outside routine (gwdsatx). These are then added to
!! the orographic GWD tendencies in loops 525.
!!\n
!! This routine additionally applies a ``roof drag''. There are two types
!! of roof drag referred to as, ``excess velocity drag'' and the
!! ``non-zonal sponge''. For the typical CanAM/CanESM configuration (ie
!! lid height ~1hPa), excess velocity drag (EVD) is used, requiring
!! DAMPFAC=true and switch_mam=false. This is not a typical overhead
!! absorber designed to mimic an open upper boundary condition (ie to prevent
!! reflection of vertical propagation of waves from the model lid). The
!! EVD restricts the wind speed from exceeding a critical value, QVCRIT.
!! This is like a Rayleigh friction with an instantaneous relaxation timescale.
!!\n
!! Originally, the EVD was included in the model to prevent occasional
!! CFL crashes so that timesteps just in the edge of stability could be
!! used However, the current timestep used for the model is ~2 times
!! larger than it should be for CFL stability. The EVD allows this.
!! Previously the EVD was limited to the highest levels in the model as
!! this is where CFL instability occurs. This was extended to the whole
!! domain for CMIP6 to catch the odd CFL violation below the typical
!! onset height. Using such a long timestep results in stronger drag
!! from the EVD aloft and an implied downward control. This is
!! undesirable and can be avoided by turning off the EVD and using a
!! substantially smaller timestep or using the semi-Lagrangian advection
!! scheme associated with the GEM dynamical core.
!!\n
!! When the model is run in the high-top configuration with switch_mam=true
!! (ie MAM mode), a small enough, CFL stable, timestep is always used and the
!! overhead absorber switches to a non-zonal sponge (NS). The NP applies
!! Rayleigh friction in the zonal wind perturbations away from its zonal mean.
!! In this way it tries to mimic an open upper boundary condition and prevents
!! downward control, which requires a zonal-mean force to occur. In the present
!! version, the NZS is hard coded to act above 80km and requires switch_mam
!! and DAMPFAC to be true.
!!\n
!!\n
!!\n
!! \section sec_5 Summary of Scheme
!!\n
!!\n
!! The total surface stress arising from the three components of the new
!! scheme are:
!!\n
!! \f{equation}{
!! \ta_{total} = \ta_{free} + \ta_d + \ta_b,
!! \f}
!!\n
!! where
!!\n
!! \f{equation}{
!! \begin{aligned}
!! \ta_{free} =&
!! \begin{cases}
!! \displaystyle{\ta^{linear} \, = - \rho_o {U^3_o F^2 \over N_o}{\sigma_x \over 4 \sigma}
!! G (\D^+(\gamma,\psi) + \D^-(\gamma,\psi)) }, & \hfill F \leq F_{crit}; \cr
!! \displaystyle{\ta^{c} \qquad = - \rho_o {U^3_o F^2_c \over N_o} {\sigma_x \over 4 \sigma}
!! G (\D^+(\gamma,\psi) + \D^-(\gamma,\psi)) }, & \qquad F > F_{crit} \cr
!! \end{cases}
!! \\
!! \ta_{d} =& \quad
!! (1+\beta(F)) \ta^{linear} -\ta^{c}, \qquad
!! \qquad F_{crit} \leq F \leq 3 F_{crit}
!! \\
!! \ta_b =& \quad
!! -{1 \over 2} {\sigma_x \over 4 \sigma} \rho_o
!! \U^{{\parallel}}_o |\U^{{\parallel}}_o| ( C^{2D} h^{2D}_b +
!! C^{3D}h^{3D}_b ) \cr
!! & \quad - {1 \over 2} {\sigma_x \over 4 \sigma} \rho_o C^{3D} h^{3D}_b
!! \U^{\perp}_o |\U^{\perp}_o| .\qquad \qquad F \geq F_{crit} \cr
!! \end{aligned}
!! \f}
!!\n
!!\n
!!\n
!! \section sec_6 Free Parameters
!!\n
!! The four main free parameters in the new scheme are, \f$F_{crit}\f$, \f$G\f$,
!! \f$C^{2D}\f$ and \f$C^{3D}\f$.
!!\n
!! The critical inverse Froude number, \f$F_{crit}\f$, is one of the most
!! influential parameters: it sets the height of the upstream low-level
!! blocking \f$F-F_{crit}\f$; it sets the breaking amplitude of freely
!! propagating waves causing them to dissipate when they begin to exceed
!! this value; it influences the height of wave breaking (ie
!! smaller/larger values cause relatively higher/lower breaking); and it
!! scales the total amount of momentum carried by the waves. The range of
!! values may be taken to be \f$0.2 \le F_{crit} \le 1.0\f$.
!!\n
!! The parameter \f$G\f$ (i.e. \cite Phillips1984 eq 6.6) represents the
!! integrated radial dependence of the representative elliptical barrier.
!! Rather than attempting to extend the ellipse analogy for the subgrid
!! topography in each GCM grid cell to estimate the value of \f$G\f$, we have
!! assigned the constant value of \f$G\f$ to all grid cells. The value of \f$G\f$
!! simply scales the amount of momentum contained in the freely
!! propagating waves. The range of values may be taken to be \f$0.5 \leq G
!! \leq 2\f$ which spans the range from very broad to very sharply peaked
!! ellipses respectively.
!!\n
!! The final two parameters are the bulk drag coefficients \f$C^{2D}\f$ and
!! \f$C^{3D}\f$ for which we assume \f$C^{2D} > C^{3D}\f$ and that each is O(1).
!! The range of values may be taken to be \f$0 \le C^{2D} \le 2\f$ and \f$0 \le
!! C^{3D} \le 1\f$.
!!\n
!! Reasonable values for these parameters are \f$F_{crit} = (0.5)^{1/2}\f$
!! (following the previous orographic GWD scheme \cite McFarlane1987),
!! \f$G = 1\f$, \f$C^{2D} = 1.0\f$, and \f$C^{3D}=0.5\f$. The present scheme uses a
!! value of \f$F_{crit} = 0.22\f$ which is arguable low. However, during the
!! CMAM project it was found that the default value of \f$F_{crit} =
!! (0.5)^{1/2}\f$ excessively decelerated the winds in the lower
!! stratosphere particularly in the high-top CMAM configuration. Some of
!! this could be effected by a reduction in \f$G\f$. However, it was found
!! that stratospheric climatologies of zonal-mean zonal-wind and
!! Sudden Stratospheric Warmings statistics were were improved. There
!! is some support for lower than expected values for \f$F_{crit}\f$ due to
!! transient wave effects determined from lab and numerical
!! experiments(ie Sutherland et al, Scinocca and Sutherland 2010).
!!\n
!!\n
!! We use the values \f$C^{2D} = 1.0\f$ and \f$C^{3D}=0.5\f$.
!!\n
!! A reasonable default
!! value of \f$F_{crit} = (0.5)^{1/2}\f$ has been retained from the previous
!! scheme \cite McFarlane1987.
!!\n
!! The
!!\n
!!\n
!!\n
!! of \f$F_{crit} = (0.5)^{1/2}\f$ has been retained from
!! the previous scheme \cite McFarlane1987. The parameter \f$G\f$
!! (i.e. \cite Phillips1984 eq 6.6) represents the the integrated radial
!! dependence of the representative elliptical barrier. It takes on
!! values of \f$0.5 \leq G \leq 2\f$ which spans the range from very broad to
!! very sharply peaked ellipses respectively. Rather than attempting to
!! extend the ellipse analogy for the subgrid topography in each GCM grid cell to
!! estimate the value of \f$G\f$, we have assigned the constant value of
!! \f$G\f$ to all grid cells. The final parameters are the bulk drag
!! coefficients \f$C^{2D}\f$ and \f$C^{3D}\f$ for which we assume \f$C^{2D} >
!! C^{3D}\f$ and that each is O(1). We use the values \f$C^{2D}
!! = 1.0\f$ and \f$C^{3D}=0.5\f$.
!!
!! Changes made before git 2018 and git version control can be found \ref gwdfl17_change_log "here" while changes after
!! this time can be found in git (logs and histories)
!!
!> \file
!> \page change_logs_pre_git Changelogs before 2018 (pre-git version control)
!!
!!<table>
!!<caption id="gwdfl17_change_log">Changelog for gwdfl17</caption>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><th>Date</th>			<th>User</th>				<th><b>Comments</b></th>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Oct. 2018</td>		<td>M.Lazare.</td>			<td>Work arrays {ufrow,vfrow} added to properly calculate evd/sponge tendencies.</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Sept. 2018</td>		<td>J. Cole</td>			<td>Apply excess velocity drag at all levels instead of above some level.</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Apr. 2018</td>		<td>M.Lazare.</td>			<td>Remove unused definition of "dz" in code john added.</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Feb. 2016</td>		<td>J. Scinocca</td>			<td>Backport all changes from official code into code that has been used for cmam work over the past 10 years	<ul>
!!										<li>Mostly diagnostic output</li><li>Cmam changes include evaluation of the momentum fluxes on momentun 	</br>
!!										    base levels													</li>
!!										<li>Additional output diagnostics:										<br>
!!										    ftox,ftoy - (ilg,ilev) vertical profile of net eastward and northward gw fluxes taup_x,taup_y,taum_x,	<br>
!!										    taum_y - (ilg,ilev) vertical profile of net eastward and northward gw fluxes for the "p" and "m" waves in 	<br>
!!										    the scheme tdox,tdoy - (ilg,ilev) vertical profile of net eastward and northward gw tendencies due to 	<br>
!!										    the freely propagating wave component tndp_x,tndp_y,tndm_x,tndm_y - (ilg,ilev) vertical profile of net 	<br>
!!										    eastward and northward gw fluxes due to the freely propagating wave component for the "p" and "m" waves 	<br>
!!										    in the scheme - orientation angle or representative ellipse now relative to due east rather than 		<br>
!!										    local zonal direction of native grid									</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Feb. 10/2015</td>		<td>M. Laxare</td>			<td>New version for gcm18:										<br>
!!									    <ul><li>Remove unused gcrow.</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Apr. 29/2012</td>		<td>J. Scinocca</td>			<td>Previous version gwdfl16 for gcm16/gcm17:								<br>
!!									    <ul><li>Unused code removed.</li><li>Tuning adjustments to gphil and fcrit.					</li>
!!										<li>Deposit outgoing gwd in top layer.									</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Oct. 02/2007</td>		<td>M. Lazare</td>			<td>Previous version gwdfl15 for gcm15h/i:								<br>
!!										    "Cosmetic" change to pass in and use advective timescale ("ztmst") rather than "delt", to work for 	<br>
!!										     both spectral model (2.*delt) or gem (delt). thus, "deux" can be removed.				</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jun. 30/2006</td>		<td>M. Lazare</td>			<td>Previous version gwdfl14 for gcm15f/g. Input wind fields are now {urow,vrow} instead of {u,v}, in 	<br>
!!										    conjunction with change to define {urow,vrow} in the physics driver such that possibly convert 	<br>
!!										    from native real :: to real(8). Also cleaner and more user-friendly. in addition, initialization to	<br>
!!										    zero of {utendgw,vtendgw} removed since now done explicitly in physics).				</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jun. 27/2006</td>		<td>M. Lazare</td>			<td>Unused cosj removed.										</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Jun. 19/2006</td>		<td>M. Lazare</td>			<td>Cosmetic:												<br>
!!										    Use variable instead of constant in intrinsics such as "max", so that can compile in 32-bit 	<br>
!!										    mode with real(8).											</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>May 22/2006</td>		<td>M. Lazare</td>			<td>New version for gcm15f, based on gwdfl13:								<br>
!!									    <ul><li>Work arrays are now local to the routine, ie not passed in with "wrk" pointers.			</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Mar. 31/2004</td>		<td>J. Scinocca</td>		<td><ul><li>Do roof drag for mam as well if in spinup period ("idamp" passed in and used, with qvcrit adjusted lower).</li>
!!										<li>Lower gphil to 0.5 for mam runs.									</li></ul></td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>Feb. 4/2000</td>		<td>J. Scinocca</td>			<td>Previous version gwdfl12.										</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!<tr><td>May 17/1999</td>		<td>M. Lazare <br> J. Scinocca</td>	<td>Previous version gwdfl11 for gcm12.									</td></tr>
!!<!---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------->
!!</table>
