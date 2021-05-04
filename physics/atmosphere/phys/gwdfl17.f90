!> \file
!> \brief Brief description of the routine purpose.
!!
!! @author Routine author name(s)
!
subroutine gwdfl17(urow,vrow,tsg,tsgb,env,gam,psim_east, &
                   alpha,delta,sigx,phie,kount,idamp, &
                   itune,sgj,sgbj,dsgj,pressg, &
                   utendgw,vtendgw,utenddw,vtenddw,utendllb,vtendllb, &
                   ftox,ftoy,tdox,tdoy, &
                   rgas,rgocp,ztmst,ilev,il1,il2,ilg,lonsl, &
                   lmam,dampfac,envelop,ifizgwd,ugrow,vgrow, &
                   usrow,vsrow,ufrow,vfrow,unotnd,vnotnd)
  !
  !     * oct 2018  - m.lazare. - work arrays {ufrow,vfrow} added to properly calculate
  !     *                         evd/sponge tendencies.
  !     * sept 2018 - j. cole   - apply excess velocity drag at all levels instead of
  !                               above some level.
  !     * apr 2018 - m.lazare.  - remove unused definition of "DZ" in code john added.
  !     * feb 2016 - j.scinocca - backport all changes from official code into
  !                               code that has been used for cmam work over the
  !                               past 10 years - mostly diagnostic output
  !                             - cmam changes include evaluation of the momentum
  !                               fluxes on momentun base levels
  !                             - additional output diagnostics:
  !     ftox,ftoy - (ilg,ilev) vertical profile of net eastward and northward gw fluxes
  !     taup_x,taup_y,taum_x,taum_y - (ilg,ilev) vertical profile of net eastward and
  !                               northward gw fluxes for the "P" and "M" waves in the scheme
  !     tdox,tdoy - (ilg,ilev) vertical profile of net eastward and northward gw tendencies
  !                            due to the freely propagating wave component
  !     tndp_x,tndp_y,tndm_x,tndm_y - (ilg,ilev) vertical profile of net eastward and
  !                            northward gw fluxes due to the freely propagating wave
  !                            component for the "P" and "M" waves in the scheme
  !                             - orientation angle or representative ellipse now
  !                               relative to due east rather than local zonal
  !                               direction of native grid
  !
  !     backported changes include:
  !           * feb 10/2015 - m.laxare.  new version for gcm18:
  !           *                          - remove unused gcrow.
  !           * apr 29/2012 - j.scinocca/previous version gwdfl16 for gcm16/gcm17:
  !           *                          - unused code removed.
  !           *                          - tuning adjustments to gphil and fcrit.
  !           *                          - deposit outgoing gwd in top layer.
  !           * oct 02/2007 - m.lazare.  previous version gwdfl15 for gcm15h/i:
  !           *                          "COSMETIC" change to pass in and
  !           *                          use advective timescale ("ZTMST")
  !           *                          rather than "DELT", to work for both
  !           *                          spectral model (2.*delt) or gem (delt).
  !           *                          thus, "DEUX" can be removed.
  !           * jun 30/2006 - m.lazare.  previous version gwdfl14 for gcm15f/g.
  !           *                          input wind fields are now {urow,vrow}
  !           *                          instead of {u,v}, in conjunction with
  !           *                          change to define {urow,vrow} in the
  !           *                          physics driver such that possibly
  !           *                          convert from native real :: to real(8).
  !           *                          also cleaner and more user-friendly.
  !           *                          in addition, initialization to zero
  !           *                          of {utendgw,vtendgw} removed since now
  !           *                          done explicitly in physics).
  !           * jun 27/2006 - m.lazare.  unused cosj removed.
  !           * jun 19/2006 - m.lazare.  cosmetic: use variable instead of
  !           *                          constant in intrinsics such as "MAX",
  !           *                          so that can compile in 32-bit mode
  !           *                          with real(8).
  !           * may 22/2006 - m.lazare.  new version for gcm15f, based on gwdfl13:
  !           *                          - work arrays are now local to the
  !           *                            routine, ie not passed in with
  !           *                            "WRK" pointers.


  !
  !     * mar 31/04 - j.scinocca.  - do roof drag for mam as well if in
  !     *                            spinup period ("IDAMP" passed in
  !     *                            and used, with qvcrit adjusted lower).
  !     *                          - lower gphil to 0.5 for mam runs.
  !     * feb  4/00 - j.scinocca.  previous version gwdfl12.
  !     * may 17/99 - m. lazare/   previous version gwdfl11 for gcm12.
  !     *             j. scinocca.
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
  !                   (l**2/4ab) * (b*gphil/l**2) = gphil/4a ~ gphil*0.25*sigx/env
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

  implicit none
  real :: bfac
  real :: brklev
  real :: bvfmin
  real :: cdblk2d
  real :: cdblk3d
  real :: csm
  real :: csp
  real :: denom
  real :: dfac
  real :: dflx
  real :: dfl
  real :: dft
  real :: dmpscal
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
  real :: enhance
  real :: fcrit
  real :: fcsq
  real :: fct1
  real :: fct2
  real :: fct3
  real :: flonsl
  real :: fr
  real :: frat
  real :: fs
  real :: gphil
  real :: grav
  real :: grsq
  real :: hb2d
  real :: hb3d
  real :: hbeff
  real :: hbtot
  real :: hmin
  real :: hsq
  real :: hsqmax
  integer :: i
  integer :: ibflg
  integer, intent(inout) :: idamp
  integer :: idflg
  integer, intent(inout) :: ifizgwd
  integer :: igam
  integer :: il
  integer, intent(inout) :: il1
  integer, intent(inout) :: il2
  integer, intent(inout) :: ilev
  integer :: ilevm
  integer, intent(inout) :: ilg
  integer :: imcons
  integer :: ipsi
  integer, intent(inout) :: itune
  integer :: iwflg
  integer :: j
  integer :: k
  integer, intent(inout) :: kount
  integer :: l
  integer :: lb
  integer :: lengw
  integer, intent(inout) :: lonsl
  integer :: lt
  integer :: lw
  integer :: ngam
  integer :: nlatj
  integer :: npsi
  real :: omega2
  real :: psisve
  real :: qvcrit
  real :: radea
  real :: ratio
  real :: rfct
  real :: rft
  real, intent(inout) :: rgas
  real, intent(inout) :: rgocp
  real :: rmm
  real :: rmp
  real :: rog
  real :: sgnm
  real :: spng_depth
  real :: spng_coef
  real :: spsi
  real :: taufac
  real :: tendfac
  real :: tfnc
  real :: tnd
  real :: tnd_max
  real :: umag
  real :: umm
  real :: un
  real :: unitmx
  real :: unitmy
  real :: unitpx
  real :: unitpy
  real :: upp
  real :: v0
  real :: vdm
  real :: vdmu
  real :: vdp
  real :: vdpu
  real :: velmod
  real :: velrat
  real :: vmin
  real :: vtm
  real :: vtmu
  real :: vtp
  real :: vtpu
  real :: z
  real :: zsum
  real :: zav
  real :: zbreak
  real :: zdiff
  real :: zero
  real :: zeta
  real :: zex
  real :: zscht
  real :: zspong
  real :: ztop
  real, intent(inout) :: ztmst

  parameter(iwflg = 2,ibflg = 1,idflg = 1)

  !     * i/o arrays passed from main.

  real, intent(inout), dimension(ilg,ilev) :: urow
  real, intent(inout), dimension(ilg,ilev) :: vrow
  real, intent(inout), dimension(ilg,ilev) :: tsg
  real, intent(inout), dimension(ilg,ilev) :: tsgb
  real, intent(inout), dimension(ilg,ilev) :: sgj
  real, intent(inout), dimension(ilg,ilev) :: sgbj
  real, intent(inout), dimension(ilg,ilev) :: dsgj
  real, intent(inout), dimension(ilg) :: pressg


  real, intent(inout), dimension(ilg,ilev) :: ftox
  real, intent(inout), dimension(ilg,ilev) :: ftoy
  real, intent(inout), dimension(ilg,ilev) :: tdox
  real, intent(inout), dimension(ilg,ilev) :: tdoy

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



  !     * arrays which specify sub-grid scale topography

  !     env  - sub-grid standard deviation field
  !     gam  - aspect ratio of representative ellipse 0<= gam <=1
  !     psim_east - angle that minor axis is rotated from x axis
  !            (ie due east) -pi/2<= psim_east <= pi/2
  !     alpha - fraction of env**2 that is associated with 2d ridge
  !             which is normal to psim_east direction 0<= alpha <=1
  !     delta - normalized net slope of 2d ridge  -1 <= delta <= 1
  !     sigx - rms slope along principle axis

  real, intent(in), dimension(ilg) :: env !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: gam !< Variable description\f$[units]\f$
  real, dimension(ilg) :: psim !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: alpha !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: delta !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: sigx !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: psim_east !< Variable description\f$[units]\f$
  real, intent(in), dimension(ilg) :: phie !< Variable description\f$[units]\f$

  real, intent(inout), dimension(ilg,ilev) :: utendgw !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: vtendgw !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: utenddw !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: vtenddw !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: utendllb !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: vtendllb !< Variable description\f$[units]\f$
  real, dimension(ilg,ilev) :: um !< Variable description\f$[units]\f$
  real, dimension(ilg,ilev) :: vm !< Variable description\f$[units]\f$

  !     * work arrays to calculate component tendencies (only used if
  !     * ifizgwd=1).

  real, intent(inout), dimension(ilg,ilev) :: ugrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: vgrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: usrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: vsrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: ufrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,ilev) :: vfrow !< Variable description\f$[units]\f$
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

  !     * work arrays passed in from main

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

  !     * logical :: switches to control roof drag and envelop gw drag.

  logical, intent(inout) :: dampfac
  logical, intent(inout) :: envelop

  !     * work arrays (also passed from main).

  real, dimension(ilg,ilev) :: bvfreq
  real, dimension(ilg) :: ub
  real, dimension(ilg) :: vb
  real, dimension(ilg) :: ampbsq
  real, dimension(ilg) :: hitesq
  real, dimension(ilg) :: denfacp
  real, dimension(ilg) :: umav

  real, dimension(ilg) :: psim_sum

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

  common /gwdtabl/pi,npsi,ngam,dpsi,dgam,psist,gamst, &
                 dp(100,100),tp(100,100)
  real*8 :: pi
  real*8 :: dpsi
  real*8 :: dgam
  real*8 :: psist
  real*8 :: gamst
  real*8 :: dp
  real*8 :: tp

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
  real, intent(inout), dimension(ilg,ilev) :: unotnd
  real, intent(inout), dimension(ilg,ilev) :: vnotnd
  !
  logical, intent(inout) :: lmam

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
  !     * radea    = radius of earth (m)
  !     * gphil    = mountain sharpness number
  !     * cdblk    = drag coefficient for low-level blocking

  data    vmin  /    2.0 /, v0       / 1.e-10 /, &
         taufac/ 1.0e-5 /, hmin     /   3.0 /, &
         zero  /    0.0 /, un       /    1.0 /, &
         grav  /9.80616 /, dmpscal  / 6.5e+6 /, radea /6.37e+6/, &
         gphil /1.0/, cdblk2d /1.0/, cdblk3d /0.5/, &
         enhance /3.0/
  !
  data    bvfmin /1.e-10/
  !-----------------------------------------------------------------------


  !     mc for ogw -> for conservation make imcons=1 otherwise imcons=0
  imcons = 1
  omega2 = 2. * 7.2722e-5

  pih = pi/2

  !     orientation of ellipse relative to due east, psim_east, and angle of
  !     due east relative to the local zonal direction, phie, used to set the
  !     the orientation angle of the ellipse relative to the local zonal direction
  psim_sum = psim_east + phie
  do il = il1,il2
    if (psim_sum(il) > pih) then
      psim(il) = psim_sum(il) - pi
    else if (psim_sum(il) < - pih) then
      psim(il) = psim_sum(il) + pi
    else
      psim(il) = psim_sum(il)
    end if
  end do



  !     * choose tuning constants based on resolution being run:
  !     * itune=1 => t47  ;   itune=2 => t63
  !     * qvcrit set to low value in spinup period for mam runs (idamp=1).
  !
  if (idamp == 1) then
    qvcrit = 50.
  else
    if (itune == 1) then
      qvcrit = 100.
    else
      qvcrit = 90.
    end if
  end if
  !


  !
  !     * override gcm13 setting of gphil for mam runs
  !
  if (lmam) gphil = 1.0
  !
  ilevm = ilev - 1
  dpg = dpsi * dgam
  grsq = grav ** 2
  !
  fcrit = 0.22
  !     fcrit=0.375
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


  if (lengw == 0)                                        go to 500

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


  if (lengw == 0)                                        go to 500

  !
  !     * determine next model level above height of potential
  !     * blocked layer. note that for cases in which the launch inverse
  !     * froude number sd2*nouav is less that fcrit (ie no blocking) izb=ilev-2.
  !     * that is, the vertical flux of horizontal momentum is constant in at
  !     * least the first two levels.
  !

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

745 format(i4,3e24.17)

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
  if (idflg == 0 .or. iwflg < 0) goto 450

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


450 continue



  !
  !     * low-level blocking parameterization
  !

  if (ibflg == 0 .or. iwflg < 0) goto 500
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


500 continue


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


1550 format(i4,5e24.17)
1551 format(i4,2e24.17)


124 format(i4,4e24.17)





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
    if (.not.lmam .or. (lmam .and. idamp == 1)) then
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

      !       * calculate number of chained latitudes

      nlatj = il2/lonsl
!
!     * log-pressure height (km) at top level
!
      flonsl = float(lonsl)
      do j=1,nlatj
        zsum = zero
        do k=1,lonsl
          i = (j-1)*lonsl+k
          z = -7.*log(sgj(i,1))
          zsum = z + zsum
        enddo ! loop 603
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
      flonsl = float(lonsl)
      do j = 1,nlatj
        do l = 1,ilev
          usum(l) = zero
          vsum(l) = zero
          dsum(l) = zero
          do k = 1,lonsl
            i = (j - 1) * lonsl + k
            usum(l) = usum(l) + um(i,l)
            vsum(l) = vsum(l) + vm(i,l)
            zscht   = max( - 7. * log(sgj(i,l)) - zspong,zero)
            dsum(l) = zscht + dsum(l)
          end do ! loop 605
          !
          do k = 1,lonsl
            i = (j - 1) * lonsl + k
            umean(i,l) = usum(l) / flonsl
            vmean(i,l) = vsum(l) / flonsl
            dzav(i,l)  = dsum(l) / flonsl
          end do ! loop 610
        end do ! loop 615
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
