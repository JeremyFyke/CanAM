!> \file sfcproc_lake.F90
!> \brief Interface for the surface process lake component.
!!
!! @author Routine author name(s)
!

  subroutine sfcproc_lake(pa, hfsrol, hflrol, qfsrol, cdmrot, cdhrot,                  &
                          z0_momentum_rot, z0_heat_rot, qgrot,                         &
                          qgrow, cdhrow, cdmrow, zdmrow, zdhrow, depbrox,              &
                          sfctrow, sfctdrow, sfcqrow, sfcurow, sfcvrow, sfchrow, znrol,&
                          smltrol, ulrow, vlrow, tarow, qarow, zrfmrow, zrfhrow,       &
                          presrow, padrrow, rhoarow, rhsirow, rpcprow, trpcrow,        &
                          spcprow, tspcrow, lfsdbrot, lfsfbrot, lfssbrot,              &
                          asvdrot, asidrot, radj, reff0, jlat, islfd, izref, ials,     &
                          zsnmin, zsnmax1, zsnmax2, il1, il2, delt, savebeg, saverad)
  !
  use phys_consts,      only : deni, gtfsw, tfrez
  use agcm_types_mod,   only : phys_arrays_type
  use agcm_types_mod,   only : phys_options
  use tileinfo_mod,     only : iulak, irlic, irlwt
  use psizes_19,        only : ilg, im, ilgm, ignd, ntld, nbs, nlklm, igl
  use hydcon,           only : clhmlt, emsw, hcpw, delskin


  !
  implicit none
  real, intent(in) :: delt  !< Timestep for atmospheric model \f$[seconds]\f$
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: ials
  integer, intent(in) :: islfd
  integer, intent(in) :: izref
  integer, intent(in) :: jlat
  real,    intent(in) :: zsnmax1  !<
  real,    intent(in) :: zsnmax2  !<
  real,    intent(in) :: zsnmin   !<
  real,    intent(in) :: reff0 !< "climatological" snow grain size for sea (ssa = 30 m^2/kg) \f$[unitless]\f$
  real,    intent(in) :: savebeg  !< Reciprocal of timestep interval to save fields for coupling \f$[unitless]\f$
  real,    intent(in) :: saverad  !< Reciprocal of timestep interval to save radiative transfer output \f$[unitless]\f$

  type(phys_arrays_type), intent(inout) :: pa
  !
  real, intent(inout), dimension(ilg) :: cdhrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cdmrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: hfsrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: hflrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: qfsrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: qgrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: sfctrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: sfctdrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: sfcurow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: sfcvrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: sfcqrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: sfchrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: znrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: smltrol !< Variable description\f$[units]\f$

  real, intent(inout), dimension(ilg,im) :: cdmrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,im) :: cdhrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,im) :: z0_momentum_rot  !< tiled surface roughness for momentum \f$[m]\f$
  real, intent(inout), dimension(ilg,im) :: z0_heat_rot  !< tiled surface roughness for momentum \f$[m]\f$
  real, intent(inout), dimension(ilg,im) :: qgrot !< Variable description\f$[units]\f$

  real, intent(in),    dimension(ilg,im) :: asvdrot !<
  real, intent(in),    dimension(ilg,im) :: asidrot !<
  real, intent(in),    dimension(ilg)    :: depbrox !< Variable description\f$[units]\f$

  real, intent(in),    dimension(ilg,im,nbs) :: lfsdbrot !<
  real, intent(in),    dimension(ilg,im,nbs) :: lfsfbrot !<
  real, intent(in),    dimension(ilg,im,nbs) :: lfssbrot !<
  !
  !     * atmospheric and grid-constant input variables.
  !
  real, intent(in),    dimension(ilg)  :: radj   !< Latitude \f$[radians]\f$
  real, intent(in),    dimension(ilg)  :: ulrow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: vlrow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: tarow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: qarow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: presrow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: zrfmrow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: zrfhrow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: padrrow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: rhoarow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: rpcprow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: trpcrow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: spcprow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: tspcrow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: rhsirow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: zdmrow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: zdhrow !< Variable description\f$[units]\f$
  !
  !==================================================================================
  !
  real :: factadd
  real :: farea
  real :: fareaden
  integer :: il
  integer :: ik
  integer :: ib
  integer :: isnoalb
  integer :: itg
  integer :: k
  integer :: mm
  integer :: nmk
  integer :: ntend
  integer :: ntstart
  !
  real, dimension(ilgm) :: angat !<
  real, dimension(ilgm) :: tngat !<
  real, dimension(ilgm) :: rhongat !<
  real, dimension(ilgm) :: fngat !<
  real, dimension(ilgm) :: snogat !<
  real, dimension(ilgm) :: gtgat !<
  real, dimension(ilgm) :: wsnogat !<
  real, dimension(ilgm) :: refgat !<
  real, dimension(ilgm) :: bcsngat !<
  real, dimension(ilgm) :: emisgat !<
  real, dimension(ilgm) :: pregat !< Variable description\f$[units]\f$

  real, dimension(ilgm,nbs) :: csalgat !< Variable description\f$[units]\f$
  real, dimension(ilgm,nbs) :: salbgat !< Variable description\f$[units]\f$

  real, dimension(ilgm) :: depbgat !<
  real, dimension(ilgm) :: tzsgat !<
  real, dimension(ilgm) :: tcsngat !<
  real, dimension(ilgm) :: gsnogat !<
  !
  !     * local gathered arrays.
  !
  real, dimension(ilgm) :: pcsngat !<
  real, dimension(ilgm) :: gcgat !<
  !
  !     * gather-scatter index arrays.
  !
  integer, dimension(ilgm) :: ikmos !<
  integer, dimension(ilgm) :: jkmos !<
  !
  real, dimension(ilgm) :: asvdgat !<
  real, dimension(ilgm) :: asidgat !<
  !
  !     * atmospheric and grid-constant input variables.
  !
  real, dimension(ilgm) :: zrfmgat !<
  real, dimension(ilgm) :: zrfhgat !<
  real, dimension(ilgm) :: zdmgat !<
  real, dimension(ilgm) :: zdhgat !<
  real, dimension(ilgm) :: cszgat !<
  real, dimension(ilgm) :: ulgat !<
  real, dimension(ilgm) :: vlgat !<
  real, dimension(ilgm) :: tagat !<
  real, dimension(ilgm) :: qagat !<
  real, dimension(ilgm) :: presgat !<
  real, dimension(ilgm) :: padrgat !<
  real, dimension(ilgm) :: rhoagat !<
  real, dimension(ilgm) :: rpcpgat !<
  real, dimension(ilgm) :: trpcgat !<
  real, dimension(ilgm) :: spcpgat !<
  real, dimension(ilgm) :: tspcgat !<
  real, dimension(ilgm) :: rhsigat !<
  real, dimension(ilgm) :: radjgat !<
  real, dimension(ilgm) :: rpregat !<
  real, dimension(ilgm,nbs) :: fsfbgat !<
  real, dimension(ilgm,nbs) :: fssbgat !<
  real, dimension(ilgm,nbs) :: fsdbgat !<
  !
  real, dimension(ilgm) :: cdhgat !<
  real, dimension(ilgm) :: cdmgat !<
  real, dimension(ilgm) :: z0_momentum_gat !<
  real, dimension(ilgm) :: z0_heat_gat !<
  real, dimension(ilgm) :: hfsgat !<
  real, dimension(ilgm) :: tfxgat !<
  real, dimension(ilgm) :: hflgat !<
  real, dimension(ilgm) :: qfsgat !<
  real, dimension(ilgm) :: qfxgat !<
  real, dimension(ilgm) :: petgat !<
  real, dimension(ilgm) :: qggat !<
  real, dimension(ilgm) :: alswgat !<
  real, dimension(ilgm) :: allwgat !<
  real, dimension(ilgm) :: sfctgat !<
  real, dimension(ilgm) :: sfctdgat !<
  real, dimension(ilgm) :: sfcugat !<
  real, dimension(ilgm) :: sfcvgat !<
  real, dimension(ilgm) :: sfcqgat !<
  real, dimension(ilgm) :: sfchgat !<
  real, dimension(ilgm) :: fsgngat !<
  real, dimension(ilgm) :: fsgggat !<
  real, dimension(ilgm) :: flgngat !<
  real, dimension(ilgm) :: flgggat !<
  real, dimension(ilgm) :: hfsngat !<
  real, dimension(ilgm) :: hfsggat !<
  real, dimension(ilgm) :: hflngat !<
  real, dimension(ilgm) :: hflggat !<
  real, dimension(ilgm) :: hmfngat !<
  real, dimension(ilgm) :: hfcngat !<
  real, dimension(ilgm) :: pingat !<
  real, dimension(ilgm) :: piggat !<
  real, dimension(ilgm) :: qfggat !<
  real, dimension(ilgm) :: qfngat !<
  real, dimension(ilgm) :: rofgat !<
  real, dimension(ilgm) :: rofngat !<
  real, dimension(ilgm) :: drgat !<
  real, dimension(ilgm) :: zngat !<
  real, dimension(ilgm) :: smltgat !<
  real, dimension(ilgm) :: fsggat !<
  real, dimension(ilgm) :: flggat !<
  real, dimension(ilgm) :: fsvgat !<
  real, dimension(ilgm) :: fsigat !<
  real, dimension(ilgm) :: fdlgat !<
  !
  real, dimension(ilgm,ignd)   :: hmfggat !<
  real, dimension(ilgm,ignd)   :: hfcggat !<
!
  real, dimension(ilgm) :: qlwavg ! also used outside of land component.
  !
  real :: gcmin !<
  real :: gcmax !<
  !
  !==================================================================
  !
  !     * lake fields:
  !
  real, dimension(ilgm) :: hlakgat !<
  real, dimension(ilgm) :: llakgat !<
  real, dimension(ilgm) :: blakgat !<
  real, dimension(ilgm) :: luimgat !<
  real, dimension(ilgm) :: luingat !<
  real, dimension(ilgm) :: ldmxgat !<
  real, dimension(ilgm) :: lzicgat !<
  real, dimension(nlklm) :: dzlkvar !< !variable depth of lake levels \f$[m]\f$

  !
  !   * cslm fields
  real, dimension(ilgm)    :: delugat !<
  real, dimension(ilgm)    :: dtmpgat !<
  real, dimension(ilgm)    :: expwgat !<
  real, dimension(ilgm)    :: gredgat !<
  real, dimension(ilgm)    :: rhomgat !<
  real, dimension(ilgm)    :: t0lkgat !<
  real, dimension(ilgm)    :: tslkgat !<
  real, dimension(ilgm)    :: tkelgat !<
  real, dimension(ilgm,nlklm) :: tlakgat !<
  integer, dimension(ilgm) :: nlklgat !<
  !
  ! Lake nudging arrays
  real, dimension(ilgm)    :: tref_gat !<
  real, dimension(ilgm)    :: ifracref_gat !<
  real, dimension(ilgm)    :: amsk_gat !<
  real, dimension(ilgm)    :: flx_skin_gat !<  heating/cooling flux applied to top of skin-layer \f$[W/m^2 = J/s]\f$

  !
  !     * internal work arrays for cslm routine "CLASSL":
  !
  real :: sniceh(ilgm) !<
  real :: roficeh(ilgm) !<
  real :: g0slgat(ilgm) !<
  real :: tsed(ilgm) !<

  ! set up static variable lake levels
  if(phys_options%laklvar.eq.1) then
     dzlkvar(1)=0.5 ! depth increment between base and level above
     do k=2,nlklm 
        dzlkvar(k)=0.5*2**(k-1)-0.5*2**(k-2)
     enddo
  else
     dzlkvar = 0.5 ! this will not be used so set all 200 levels to 0.5 to avoid large exponentials 
  endif
  !
  !***********************************************************************
  !     * lakes component.
  !***********************************************************************
  !-----------------------------------------------------------------------
  !        * set choice of itteration paramater based on chosen surface
  !        * layer flux scheme.
  !
  if (islfd < 2) then
    itg=1
  else
    call xit('SFCPROC_LAKE', -1)
  end if

  if (phys_options%isnoalb) then
     isnoalb = 1 ! use new snow albedo parameterization
  else
     isnoalb = 0 ! use snow albedo parameterization from class 3.6
  end if
  !
  !-----------------------------------------------------------------------
  if (iulak > 0) then
    do il = il1, il2
      if (pa%flkurow(il) == 0.) then
        pa%farerot(il,iulak) = 0.
!        gcrot     (il,iulak) = -999.
        pa%gtrot  (il,iulak) = 0.
        pa%snorot (il,iulak) = 0.
        pa%bcsnrot(il,iulak) = 0.
        pa%anrot  (il,iulak) = 0.
        pa%tnrot  (il,iulak) = 0.
        pa%rhonrot(il,iulak) = 0.
        pa%refrot (il,iulak) = 0.
        !
        pa%luinrow(il) = 0.
        pa%luimrow(il) = 0.
      else
        pa%farerot(il,iulak) = pa%flkurow(il)
      end if
    end do
    !
    !     * calculate indices for unresolved lakes (one tile !) gather/scatter
    !     * in mosaic framework.
    !
    ntstart = iulak
    ntend   = iulak
    call gatprep(ikmos, jkmos, pa%farerot, nmk, ntstart, ntend, im, ilg, ilgm, il1, il2)
    !
    !-----------------------------------------------------------------------
    !       * initialize gathered work arrays for lakes, which
    !       * are in common with both land and ocean.
    !
    cdhgat=0.  ; cdmgat=0.  ; hfsgat=0.  ; tfxgat=0.  ; qfsgat=0.
    z0_momentum_gat=0.      ; z0_heat_gat=0.
    qfxgat=0.  ; hflgat=0.  ; qggat=0.   ; rofgat=0.
    sfctgat=0. ; sfctdgat = 0. ; sfcugat=0. ; sfcvgat=0. ; sfcqgat=0. ; sfchgat=0.
    salbgat=0. ; csalgat=0. ; emisgat=0. ; pregat=0.
    smltgat=0. ; drgat=0.   ; zngat=0.   ; depbgat=0. ; fngat=0.
    rpregat=0. ; spcpgat=0. ; rhsigat=0. ; petgat=0.
    cszgat=0.  ; zrfmgat=0. ; zrfhgat=0. ; zdmgat=0.  ; zdhgat=0.
    fsdbgat=0. ; fsfbgat=0. ; fssbgat=0.
    fsvgat =0. ; fsigat =0. ; fdlgat =0. ; fsggat=0.  ; flggat=0.
    radjgat=0. ; rofngat=0. ; refgat =0. ; bcsngat=0. ; tzsgat=0.
    gtgat=0.   ; snogat=0.  ; rhongat=0. ; angat=0.   ; tngat=0.
    !
    !       * initialize lake-specific gathered work arrays.
    !
    luingat=0. ; luimgat=0.
    hlakgat=0. ; llakgat=0. ; blakgat=0.
    ldmxgat=0. ; lzicgat=0.
    !----------------------------------------------------------------------
    if (nmk > 0) then
      if (phys_options%cslm) then
!
        delugat=0. ; dtmpgat=0. ; expwgat=0. ; gredgat=0.
        rhomgat=0. ; t0lkgat=0. ; tslkgat=0. ; tkelgat=0. ; tlakgat=0.
        tcsngat=0. ; gsnogat=0.
        qlwavg=0.  ; alswgat=0. ; allwgat=0.
        fsgggat=0. ; flgggat=0. ; hfsggat=0. ; hflggat=0.
        hmfggat=0. ; hfcggat=0. ; fsgngat=0. ; flgngat=0.
        hfsngat=0. ; hflngat=0. ; hmfngat=0. ; hfcngat=0.
        piggat=0.  ; pingat=0.  ; qfggat=0.  ; qfngat=0.
        g0slgat=0. ; sniceh=0.  ; roficeh=0. ; tsed=0.
        rpcpgat=0. ; trpcgat=0. ; tspcgat=0.
        asvdgat=0. ; asidgat=0.
!
        nlklgat=0
!
        call cslmg (hlakgat,llakgat,blakgat,nlklgat, &
               tlakgat,t0lkgat,tslkgat,lzicgat,ldmxgat, &
               expwgat,dtmpgat,tkelgat,delugat,gredgat,rhomgat, &
               snogat,rhongat,tngat,angat,wsnogat, &
               fsvgat,fsigat,fdlgat,fsggat,flggat,cszgat, &
               ulgat,vlgat,tagat,qagat,rhoagat,padrgat,presgat, &
               zrfmgat,zrfhgat,zdmgat,zdhgat,rpcpgat, &
               trpcgat,spcpgat,tspcgat,rhsigat,radjgat, &
               asvdgat,asidgat,fsdbgat,fsfbgat,fssbgat, &
               refgat,bcsngat,depbgat, pregat, &
               ikmos,iulak,nlklm,nmk,ilg,im,ilgm,nbs, &
               pa%hlakrow,pa%llakrow,pa%blakrow,pa%nlklrow, &
               pa%tlakrow,pa%t0lkrow,pa%tslkrow,pa%lzicrow,pa%ldmxrow, &
               pa%expwrow,pa%dtmprow,pa%tkelrow,pa%delurow,pa%gredrow,pa%rhomrow, &
               pa%snorot,pa%rhonrot,pa%tnrot,pa%anrot,pa%wsnorot, &
               pa%fsvrot,pa%fsirot,pa%fdlrot,pa%fsgrot,pa%flgrot,pa%cszrol, &
               ulrow,vlrow,tarow,qarow,rhoarow,padrrow,presrow, &
               zrfmrow,zrfhrow,zdmrow,zdhrow,rpcprow, &
               trpcrow,spcprow,tspcrow,rhsirow,radj, &
               asvdrot,asidrot,lfsdbrot,lfsfbrot,lfssbrot, &
               pa%refrot,pa%bcsnrot,depbrox,pa%pcprol)
!
        flx_skin_gat=0.
        if (phys_options%relax_lake == 1) then ! perform nudging
           ! gather up information over lakes for lake nudging
           tref_gat=0. ; ifracref_gat=0. ; amsk_gat=0.
           call cslm_relax_gat(tref_gat,ifracref_gat,amsk_gat, &
                ikmos,nmk,ilg,ilgm, &
                pa%tref_row,pa%ifracref_row,pa%amsk_row)

           ! evaluate increments (laksbc_gat and lakbbc_gat) required for nudging
           call cslm_relax(tref_gat, ifracref_gat, amsk_gat, flx_skin_gat, &
                           t0lkgat, lzicgat, ldmxgat, ilgm, 1, nmk)

           ! accumulate modification and scatter into lakflx_row when doing nudging
           do k=1,nmk
              pa%lakflx_row(ikmos(k))=pa%lakflx_row(ikmos(k)) + flx_skin_gat(k) * saverad
           end do


        else if (phys_options%relax_lake == 2) then ! perform bias correction

           ! gather up bias correction (laksbc_gat) over lakes
           do k = 1, nmk
              flx_skin_gat(k) = pa%laksbc_row(ikmos(k))
           end do

           ! do clipping of bc
           do k=1,nmk
              if(flx_skin_gat(k) < 0.) then ! if bc is cooling
                 if(lzicgat(k) > 0.) then ! if ice present
                    flx_skin_gat(k)=0. ! do not create ice
                 else ! bc is cooling and no ice exists (ie t0 >=tfrez)
                    ! limit magnitude of bc cooling to that which brings water to tfrez in one timestep
                    ! ignore excess so no ice is created by this cooling
                    flx_skin_gat(k)=max(flx_skin_gat(k),max(delskin,ldmxgat(k))*hcpw*(tfrez-t0lkgat(k))/delt)
                 endif
              endif
           enddo
        endif

       ! apply nudging increment or bias correction (contained in flx_skin_gat)
        if(phys_options%laklvar.eq.1) then
           call classl_var(hlakgat, llakgat, blakgat, nlklgat, tlakgat, &
                t0lkgat, tslkgat, ldmxgat, lzicgat, sniceh,  roficeh, tsed, &
                expwgat, dtmpgat, tkelgat, delugat, gredgat, rhomgat, &
                snogat,  rhongat, tngat,   angat,   wsnogat, &
                cdhgat,  cdmgat, z0_momentum_gat, z0_heat_gat, &
                hfsgat,  tfxgat, &
                hflgat,  qfsgat,  qfxgat,  petgat, &
                gtgat,   qggat,   drgat,   tcsngat, gsnogat, &
                sfctgat, sfctdgat, sfcugat, sfcvgat, sfcqgat, sfchgat, &
                qlwavg,  alswgat, allwgat, &
                fsgggat, flgggat, hfsggat, hflggat, hmfggat, hfcggat, &
                fsgngat, flgngat, hfsngat, hflngat, hmfngat, hfcngat, &
                piggat,  pingat,  qfggat,  qfngat, &
                rofngat, luingat, fngat,   g0slgat, &
                fsvgat,  fsigat,  fdlgat,  ulgat,   vlgat,   tagat, &
                qagat,   rhoagat, padrgat, presgat, cszgat, &
                zrfmgat, zrfhgat, zdmgat,  zdhgat,  rpcpgat, &
                trpcgat, spcpgat, tspcgat, rhsigat, radjgat, &
                asvdgat, asidgat, fsdbgat, fsfbgat, fssbgat, &
                refgat,  bcsngat, dzlkvar,&
                ilgm, 1, nmk, jlat, nlklm, islfd, izref, itg, &
                ials, nbs, isnoalb, igl, flx_skin_gat, &
                phys_options%relax_lake, phys_options%cslm_mod)
        else
           call classl(hlakgat, llakgat, blakgat, nlklgat, tlakgat, &
                t0lkgat, tslkgat, ldmxgat, lzicgat, sniceh,  roficeh, tsed, &
                expwgat, dtmpgat, tkelgat, delugat, gredgat, rhomgat, &
                snogat,  rhongat, tngat,   angat,   wsnogat, &
                cdhgat,  cdmgat, z0_momentum_gat, z0_heat_gat, &
                hfsgat,  tfxgat, &
                hflgat,  qfsgat,  qfxgat,  petgat, &
                gtgat,   qggat,   drgat,   tcsngat, gsnogat, &
                sfctgat, sfctdgat, sfcugat, sfcvgat, sfcqgat, sfchgat, &
                qlwavg,  alswgat, allwgat, &
                fsgggat, flgggat, hfsggat, hflggat, hmfggat, hfcggat, &
                fsgngat, flgngat, hfsngat, hflngat, hmfngat, hfcngat, &
                piggat,  pingat,  qfggat,  qfngat, &
                rofngat, luingat, fngat,   g0slgat, &
                fsvgat,  fsigat,  fdlgat,  ulgat,   vlgat,   tagat, &
                qagat,   rhoagat, padrgat, presgat, cszgat, &
                zrfmgat, zrfhgat, zdmgat,  zdhgat,  rpcpgat, &
                trpcgat, spcpgat, tspcgat, rhsigat, radjgat, &
                asvdgat, asidgat, fsdbgat, fsfbgat, fssbgat, &
                refgat,  bcsngat,&
                ilgm, 1, nmk, jlat, nlklm, islfd, izref, itg, &
                ials, nbs, isnoalb, igl, flx_skin_gat, &
                phys_options%relax_lake, phys_options%cslm_mod)
        endif
!
!       * calculation of other fields about to be scattered back.
!
        do k=1,nmk
          luimgat(k)  =lzicgat(k)*deni
        end do
!
        call cslms(pa%tlakrow,pa%t0lkrow,pa%tslkrow,pa%lzicrow,pa%ldmxrow,pa%expwrow, &
              pa%dtmprow,pa%tkelrow,pa%delurow,pa%gredrow,pa%rhomrow, &
              pa%luinrow,pa%luimrow,pa%wsnorot, &
              ikmos,jkmos,nlklm,nmk,ilg,im,ilgm, &
              tlakgat,t0lkgat,tslkgat,lzicgat,ldmxgat,expwgat, &
              dtmpgat,tkelgat,delugat,gredgat,rhomgat, &
              luingat,luimgat,wsnogat,nlklgat)
!
!       * calculate snowmelt, snowfall, runoff, emissivity and albedoes.
!     * note ! must do something about "PROPER" rofgat over ice portion !
!
        do k=1,nmk
          emisgat(k)  =emsw*(1.-luingat(k)) + 1.*luingat(k)
          pcsngat (k) =spcpgat(k)*rhsigat(k)
          smltgat(k)  =(max(hmfngat(k),0.))/clhmlt
!
          salbgat(k,1)=alswgat(k)
          salbgat(k,2)=allwgat(k)
          salbgat(k,3)=allwgat(k)
          salbgat(k,4)=allwgat(k)
          csalgat(k,1)=alswgat(k)
          csalgat(k,2)=allwgat(k)
          csalgat(k,3)=allwgat(k)
          csalgat(k,4)=allwgat(k)
!
          rofgat(k)   = pregat(k)-qfsgat(k)
        end do
!
        gcgat(1:nmk)=-1.
!
        where (snogat(1:nmk) > 0.)
          zngat (1:nmk)=snogat(1:nmk)/rhongat(1:nmk)
        else where
          zngat (1:nmk)=0.
        end where
        
        do k = 1, nmk
           if (zngat(k) > zsnmin) then
           ! Update thermal properties
              if (rhongat(k) < 156.0) then
                 tcsngat(k) = 0.234e-3*rhongat(k)+0.023
              else
                 tcsngat(k) = 3.233e-6*rhongat(k)*rhongat(k)-1.01e-3* &
                              rhongat(k)+0.138
              end if
              tzsgat(k)=abs(-1./tcsngat(k)*gsnogat(k))
           else
              tzsgat(k)=0.0
           end if
        end do

        gcmin=-1.5
        gcmax=-0.5

        call rdsdry(snogat,tngat,zngat,tzsgat,rhongat,refgat, &
               gcgat,reff0,delt,ilgm,1,nmk,gcmin,gcmax)
        call rdswet(snogat,wsnogat,refgat,gcgat,reff0,delt,ilgm,1,nmk)
        call rdsdps(snogat,zngat,pcsngat,rhongat,refgat,gcgat, &
               reff0,delt,zsnmin,zsnmax2,ilgm,1,nmk,gcmin,gcmax)
        call bcconc(zngat,gcgat,bcsngat,depbgat,pcsngat,rofngat, &
               rhongat,delt,zsnmin,zsnmax1,ilgm,1,nmk,gcmin,gcmax)
!
!       * lake diagnostic variables for cslm not in common with flake.
!       * these are the tile average, so farea=1.
!
        do k=1,nmk
           ik = ikmos(k)
           farea = 1.
           pa%fnlrow (ik)=pa%fnlrow (ik) + fngat(k)*farea*saverad
           pa%fsglrow(ik)=pa%fsglrow(ik) + (fsgngat(k)+fsgggat(k))  *farea*saverad
           pa%flglrow(ik)=pa%flglrow(ik) + (flgngat(k)+flgggat(k))  *farea*saverad
           pa%hfslrow(ik)=pa%hfslrow(ik) + (hfsngat(k)+hfsggat(k))  *farea*saverad
           pa%hfllrow(ik)=pa%hfllrow(ik) + (hflngat(k)+hflggat(k))  *farea*saverad
           pa%hfclrow(ik)=pa%hfclrow(ik) + (hfcggat(k,1)+hfcngat(k))*farea*saverad
           pa%hmflrow(ik)=pa%hmflrow(ik) + (hmfngat(k)+hmfggat(k,1))*farea*saverad
           pa%pilrow (ik)=pa%pilrow (ik) + (pingat (k)+piggat (k))  *farea*saverad
           pa%qflrow (ik)=pa%qflrow (ik) + (qfngat (k)+qfggat (k))  *farea*saverad
        end do
!
!       * lake diagnostic variables for cslm not in common with
!       * these are in common with "LAND" so aggregated average
!       * over land+lake, so normalized accordingly.
!
        do k=1,nmk
          ik = ikmos(k)
          fareaden=pa%flndrow(ik)+pa%flkurow(ik)
          if (pa%flkurow(ik) > 0. .and. fareaden > 0.) then
             farea=pa%farerot(ik,iulak)/fareaden
           else
             farea=0.
           end if
!
           pa%petrow (ik)=pa%petrow (ik) +petgat (k)*farea*saverad
        end do
      end if
      !
      !       * the following loops are scattered in "GAT" space because
      !       * they are output diagnostic fields and need no
      !       * associated rot arrays.
      !
      do k=1,nmk
        ik = ikmos(k)
        farea = pa%farerot(ik,iulak)
        cdhrow (ik)   = cdhrow (ik)+cdhgat (k)*farea
        cdmrow (ik)   = cdmrow (ik)+cdmgat (k)*farea
        hfsrol (ik)   = hfsrol (ik)+hfsgat (k)*farea
        pa%tfxrow(ik) = pa%tfxrow (ik)+tfxgat (k)*farea
        hflrol (ik)   = hflrol (ik)+hflgat (k)*farea
        qfsrol (ik)   = qfsrol (ik)+qfsgat (k)*farea
        pa%qfxrow(ik) = pa%qfxrow (ik)+qfxgat (k)*farea
        qgrow  (ik)   = qgrow  (ik)+qggat  (k)*farea
        sfctrow(ik)   = sfctrow(ik)+sfctgat(k)*farea
        sfctdrow(ik)  = sfctdrow(ik)+sfctdgat(k)*farea
        sfcurow(ik)   = sfcurow(ik)+sfcugat(k)*farea
        sfcvrow(ik)   = sfcvrow(ik)+sfcvgat(k)*farea
        sfcqrow(ik)   = sfcqrow(ik)+sfcqgat(k)*farea
        sfchrow(ik)   = sfchrow(ik)+sfchgat(k)*farea
        pa%drrow(ik)  = pa%drrow  (ik)+drgat  (k)*farea*saverad
        pa%fnrow(ik)  = pa%fnrow  (ik)+fngat  (k)*farea*saverad
        znrol  (ik)   = znrol  (ik)+zngat  (k)*farea
        !         rofrol (ik)=rofrol (ik)+rofgat (k)*farea
        smltrol(ik)   = smltrol(ik)+smltgat(k)*farea
        !
        !         * energy and water balances.
        !
        factadd        = fsggat(k) + flggat(k) - hfsgat(k) - hflgat(k)
        pa%begrol(ik)  = pa%begrol (ik)+factadd  *farea*saverad
        !         bwgrol (ik)=bwgrol (ik)+rofgat(k)*farea*saverad
        pa%begkrol(ik) = pa%begkrol(ik)+factadd        *savebeg
        pa%bwgkrol(ik) = pa%bwgkrol(ik)+rofgat(k)      *savebeg
      end do
      !
      call oceans (pa%snorot,  pa%gtrot,   pa%anrot,  pa%tnrot, &
                     pa%rhonrot, pa%bcsnrot, pa%refrot, pa%emisrot, &
                     cdmrot, cdhrot, z0_momentum_rot, z0_heat_rot, &
                     qgrot, pa%hflrot, pa%hfsrot, pa%qfsrot, pa%fnrot, &
                     pa%salbrot, pa%csalrot, &
                     ikmos,   jkmos, &
                     nmk, ilg, im, ilgm, nbs, &
                     snogat,  gtgat,   angat,  tngat, &
                     rhongat, bcsngat, refgat, emisgat, &
                     cdmgat, cdhgat, z0_momentum_gat, z0_heat_gat, &
                     qggat, hflgat, hfsgat, qfsgat, fngat, &
                     salbgat, csalgat)
      !--------------------------------------------------------------
      !       * accumulate the remaining fields over mosaic tiles.
      !
      !       * the first two loops are done in "ROT" space because
      !       * the actual rot values are saved to the restart.
      !
      mm = iulak
      do ib=1, nbs
         do il=il1, il2
            pa%salbrol(il,ib) = pa%salbrol(il,ib) + pa%salbrot(il,mm,ib)*pa%farerot(il,mm)
            pa%csalrol(il,ib) = pa%csalrol(il,ib) + pa%csalrot(il,mm,ib)*pa%farerot(il,mm)
         end do
      end do
      !
      mm = iulak
      do il=il1, il2
         pa%snorow (il) = pa%snorow (il) + pa%snorot (il,mm)*pa%farerot(il,mm)
         pa%gtrow  (il) = pa%gtrow  (il) + pa%gtrot  (il,mm)*pa%farerot(il,mm)
         pa%anrow  (il) = pa%anrow  (il) + pa%anrot  (il,mm)*pa%farerot(il,mm)
         pa%tnrow  (il) = pa%tnrow  (il) + pa%tnrot  (il,mm)*pa%farerot(il,mm)
         pa%rhonrow(il) = pa%rhonrow(il) + pa%rhonrot(il,mm)*pa%farerot(il,mm)
         pa%refrow (il) = pa%refrow (il) + pa%refrot (il,mm)*pa%farerot(il,mm)
         pa%bcsnrow(il) = pa%bcsnrow(il) + pa%bcsnrot(il,mm)*pa%farerot(il,mm)
         pa%emisrow(il) = pa%emisrow(il) + pa%emisrot(il,mm)*pa%farerot(il,mm)
      end do
      !----------------------------------------------------------
    end if ! nmk>0
  end if ! iulak>0
  !==============================================================
  if (irlwt > 0 .and. irlic > 0) then
    do il=il1, il2
      if (pa%flkrrow(il) == 0.) then
        pa%farerot(il,irlwt) = 0.
        pa%farerot(il,irlic) = 0.
!        gcrot     (il,irlwt) = -999.
!        gcrot     (il,irlic) = -999.
        pa%gtrot  (il,irlwt) = 0.
        pa%gtrot  (il,irlic) = 0.
        pa%snorot (il,irlwt) = 0.
        pa%snorot (il,irlic) = 0.
        pa%bcsnrot(il,irlwt) = 0.
        pa%bcsnrot(il,irlic) = 0.
        pa%anrot  (il,irlwt) = 0.
        pa%anrot  (il,irlic) = 0.
        pa%tnrot  (il,irlwt) = 0.
        pa%tnrot  (il,irlic) = 0.
        pa%rhonrot(il,irlwt) = 0.
        pa%rhonrot(il,irlic) = 0.
        pa%refrot (il,irlwt) = 0.
        pa%refrot (il,irlic) = 0.
      else
        if (pa%lrinrow(il) == 1.) then
          pa%farerot(il,irlwt) = 0.
          pa%farerot(il,irlic) = pa%flkrrow(il)
!          gcrot(il,irlwt) = -999.
!          gcrot(il,irlic) = 1.
          pa%gtrot(il,irlwt) = gtfsw
        else if (pa%lrinrow(il) < 1. .and. pa%lrinrow(il) > 0.) then
          pa%farerot(il,irlic) = pa%lrinrow(il)*pa%flkrrow(il)
          pa%farerot(il,irlwt) = (1. - pa%farerot(il,irlic))
!          gcrot(il,irlwt) = 0.
!          gcrot(il,irlic) = 1.
        else
          pa%farerot(il,irlwt) = pa%flkrrow(il)
          pa%farerot(il,irlic) = 0.
!          gcrot(il,irlwt) = 0.
!          gcrot(il,irlic) = -999.
          pa%gtrot(il,irlic) = gtfsw
        end if
        !
        if (pa%farerot(il,irlwt) < 0. .or. pa%farerot(il,irlwt) > 1.) then
          write(6, *) '0N,IL,FLKR,LRIN,FARE = ',il,pa%flkrrow(il), &
                  pa%lrinrow(il),pa%farerot(il,irlwt)
          call xit('SFCPROC_LAKE', -2)
        end if
        !
        if (pa%farerot(il,irlic) < 0. .or. pa%farerot(il,irlic) > 1.) then
          write(6, *) '0N,IL,FLKR,LRIN,FARE = ',il, pa%flkrrow(il), &
                  pa%lrinrow(il), pa%farerot(il,irlic)
          call xit('SFCPROC_LAKE', -3)
        end if
      end if
    end do
!*    !
!*    !     * calculate indices for resolved lakes gather/scatter
!*    !     * in mosaic framework.
!*    !
!*    ntstart = irlwt
!*    ntend   = ntld+ntlk
!*    call gatprep(ikmos, jkmos, pa%farerot, nmk, ntstart, ntend, im, ilg, ilgm, il1, il2)
!*    !
!*    if (nmk > 0) then
!*      ! *** add relevent code here.
!*    end if ! nmk>0
  end if ! irlwt,irlic>0
  !=======================================================================
  !***********************************************************************
  !     * end lakes component.
  !***********************************************************************
  !========================================================================
  return
end subroutine sfcproc_lake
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
