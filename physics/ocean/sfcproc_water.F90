!> \file sfcproc_water.F90
!> \brief Interface for the surface process water/ice component.
!!
!! @author Routine author name(s)
!

  subroutine sfcproc_water(pa, hfsrol, hflrol, qfsrol, hfsrot, cdmrot, cdhrot,           &
                           z0_momentum_rot, z0_heat_rot, &
                           qgrot, qfsrot,                 &
                           qgrow, cdhrow, cdmrow, z0_momentum_row, z0_heat_row,         & 
                           efrow, prerow, sprerow, fwatrow,      &
                           sfctrow, sfcqrow, sfcurow, sfcvrow, sfchrow, znrol, smltrol, &
                           thlrow, ulrow, vlrow, vmodl, gustrol, tarow, qarow, zrfmrow, &
                           zrfhrow, presrow, depbrox, zdmrow, zdhrow, rhsirow, spcprow, &
                           vmodso, cdmnl, cdhnl, z0_momentum_no_land, z0_heat_no_land, &
                           vddprox, &
                           lfsdbrot, lfsfbrot, lcsdbrot, lcsfbrot, sicn_crt, reff0,     &
                           ksalb, zsnmin, zsnmax1, zsnmax2, jlat, islfd, il1, il2,      &
                           delt, savebeg, saverad)
  !
  use phys_consts,      only : rgasv, daylnt, gtfsw, pi
  use agcm_types_mod,   only : phys_arrays_type
  use agcm_types_mod,   only : phys_options
  use tileinfo_mod,     only : iosic, iowat
  use psizes_19,        only : ilg, im, ilgm, ignd, nbs, ntld, ntlk
  use hydcon,           only : clhmlt, clhvap, sphair
  use chem_params_mod,  only : nvdep
  use vdep_mod,         only : vdep2
  !
  implicit none
  real, intent(in) :: delt  !< Timestep for atmospheric model \f$[seconds]\f$
  integer, intent(in) :: il1  !< Index of first atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: il2  !< Index of last atmospheric column for calculations \f$[unitless]\f$
  integer, intent(in) :: islfd
  integer, intent(in) :: jlat
  integer, intent(in) :: ksalb
  real,    intent(in) :: reff0 !< "climatological" snow grain size for land (ssa = 60 m^2/kg) \f$[unitless]\f$
  real,    intent(in) :: sicn_crt
  real,    intent(in) :: zsnmax1  !<
  real,    intent(in) :: zsnmax2  !<
  real,    intent(in) :: zsnmin   !<
  real,    intent(in) :: savebeg  !< Reciprocal of timestep interval to save fields for coupling \f$[unitless]\f$
  real,    intent(in) :: saverad  !< Reciprocal of timestep interval to save radiative transfer output \f$[unitless]\f$
  !
  type(phys_arrays_type), intent(inout) :: pa
  !
  real, intent(inout), dimension(ilg) :: cdhrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: cdmrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: z0_momentum_row !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: z0_heat_row !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: hfsrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: hflrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: qfsrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: efrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: qgrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: sfctrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: sfcurow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: sfcvrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: sfcqrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: sfchrow !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: znrol !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg) :: smltrol !< Variable description\f$[units]\f$
  real, intent(out),   dimension(ilg) :: vmodso !< Variable description\f$[units]\f$
  real, intent(out),   dimension(ilg) :: cdmnl !< Variable description\f$[units]\f$
  real, intent(out),   dimension(ilg) :: cdhnl !< Variable description\f$[units]\f$
  real, intent(out),   dimension(ilg) :: z0_momentum_no_land !< Variable description\f$[units]\f$
  real, intent(out),   dimension(ilg) :: z0_heat_no_land !< Variable description\f$[units]\f$
  !
  real, intent(inout), dimension(ilg,im) :: cdmrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,im) :: cdhrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,im) :: z0_momentum_rot  !< tiled surface roughness for momentum \f$[m]\f$ 
  real, intent(inout), dimension(ilg,im) :: z0_heat_rot  !< tiled surface roughness for momentum \f$[m]\f$
  real, intent(inout), dimension(ilg,im) :: qgrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,im) :: hfsrot !< Variable description\f$[units]\f$
  real, intent(inout), dimension(ilg,im) :: qfsrot !< Variable description\f$[units]\f$

  real, intent(in),    dimension(ilg)    :: depbrox !< Variable description\f$[units]\f$

  real, intent(in),    dimension(ilg,im,nbs) :: lfsdbrot !<
  real, intent(in),    dimension(ilg,im,nbs) :: lfsfbrot !<
  real, intent(in),    dimension(ilg,im,nbs) :: lcsdbrot !<
  real, intent(in),    dimension(ilg,im,nbs) :: lcsfbrot !<
  !
  !     * atmospheric and grid-constant input variables.
  !
  real, intent(in),    dimension(ilg)  :: thlrow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: ulrow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: vlrow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: vmodl !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: gustrol !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: tarow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: qarow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: prerow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: sprerow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: presrow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: zrfmrow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: zrfhrow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: spcprow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: rhsirow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: zdmrow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: zdhrow !< Variable description\f$[units]\f$
  real, intent(in),    dimension(ilg)  :: fwatrow !<
  !
! Dry deposition for gas-phase chemistry species:
  real, intent(inout),   dimension(ilg,nvdep) :: vddprox
  !
  !==================================================================================
  !
  real :: factadd
  real :: fare
  real :: farea
  real :: fareat
  integer :: iw
  integer :: ib
  integer :: il
  integer :: isnoalb
  integer :: k
  integer :: l
  integer :: mm
  integer :: nice
  integer :: nmw
  integer :: ntend
  integer :: ntstart
  integer :: nwat
  real :: pme
  real :: slimfac
  real :: slimlhfac
  real :: slimshfac
  real :: x
  !
  !     * local gathered arrays.
  !
  real, dimension(ilgm) :: angat !<
  real, dimension(ilgm) :: tngat !<
  real, dimension(ilgm) :: rhongat !<
  real, dimension(ilgm) :: fngat !<
  real, dimension(ilgm) :: snogat !<
  real, dimension(ilgm) :: gtgat !<
  real, dimension(ilgm) :: refgat !<
  real, dimension(ilgm) :: bcsngat !<
  real, dimension(ilgm) :: emisgat !<

  real, dimension(ilgm,nbs) :: csalgat !< Variable description\f$[units]\f$
  real, dimension(ilgm,nbs) :: salbgat !< Variable description\f$[units]\f$

  real, dimension(ilgm) :: depbgat !<
  real, dimension(ilgm) :: tzsgat !<
  real, dimension(ilgm) :: pcsngat !<
  real, dimension(ilgm) :: gcgat !<
  real, dimension(ilgm) :: tislgat !<
  real, dimension(ilgm) :: hseagat !<
  !
  !     * gather-scatter index arrays.
  !
  integer, dimension(ilgm) :: iwmos !<
  integer, dimension(ilgm) :: jwmos !<
  !
  !     * atmospheric and grid-constant input variables.
  !
  real, dimension(ilgm) :: zrfmgat !<
  real, dimension(ilgm) :: zrfhgat !<
  real, dimension(ilgm) :: zdmgat !<
  real, dimension(ilgm) :: zdhgat !<
  real, dimension(ilgm) :: cszgat !<
  real, dimension(ilgm) :: thlgat !<
  real, dimension(ilgm) :: ulgat !<
  real, dimension(ilgm) :: vlgat !<
  real, dimension(ilgm) :: tagat !<
  real, dimension(ilgm) :: qagat !<
  real, dimension(ilgm) :: presgat !<
  real, dimension(ilgm) :: pregat !<
  real, dimension(ilgm) :: spcpgat !<
  real, dimension(ilgm) :: rhsigat !<
  real, dimension(ilgm) :: cldtgat !<
  real, dimension(ilgm) :: vmodgat !<
  real, dimension(ilgm) :: gustgat !<
  real, dimension(ilgm,nbs) :: fsfbgat !<
  real, dimension(ilgm,nbs) :: fsdbgat !<
  real, dimension(ilgm,nbs) :: csdbgat !<
  real, dimension(ilgm,nbs) :: csfbgat !<
  real, dimension(ilgm,nbs) :: wrkagat !<
  real, dimension(ilgm,nbs) :: wrkbgat !<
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
  real, dimension(ilgm) :: efgat !<
  real, dimension(ilgm) :: qggat !<
  real, dimension(ilgm) :: sfctgat !<
  real, dimension(ilgm) :: sfcugat !<
  real, dimension(ilgm) :: sfcvgat !<
  real, dimension(ilgm) :: sfcqgat !<
  real, dimension(ilgm) :: sfchgat !<
  real, dimension(ilgm) :: rofgat !<
  real, dimension(ilgm) :: rofngat !<
  real, dimension(ilgm) :: wtrngat !<
  real, dimension(ilgm) :: wtrggat !<
  real, dimension(ilgm) :: drgat !<
  real, dimension(ilgm) :: zngat !<
  real, dimension(ilgm) :: smltgat !<
  real, dimension(ilgm) :: fsggat !<
  real, dimension(ilgm) :: flggat !<
  !
  ! Local work arrays for calculation of dry deposition
  real, dimension(ilgm,nvdep) :: vdepgat  !< velocity for gas-phase chemistry
  real, dimension(ilgm,4)     :: vdragat  !<
  !
  real :: gcmin !<
  real :: gcmax !<
  !
  real, dimension(ilg,im) :: gcrot !<
  real, dimension(ilgm) :: slimgat !<
  real, dimension(ilgm) :: gtagat !<
  real, dimension(ilgm) :: sicgat !<
  real, dimension(ilgm) :: snowgat !<
  real, dimension(ilgm) :: vmodsogat !<
  real, dimension(ilgm) :: wcapgat !<
  !
  !***********************************************************************
  !     * water/ice component.
  !***********************************************************************
  !
  if (phys_options%isnoalb) then
     isnoalb = 1 ! use new snow albedo parameterization
  else
     isnoalb = 0 ! use snow albedo parameterization from class 3.6
  end if
  !
  !       * initialize output-only arrays
  !
  cdmnl  = 0.
  cdhnl  = 0.
  z0_momentum_no_land =0.
  z0_heat_no_land =0.
  vmodso = 0.
  !
  !-----------------------------------------------------------------------
  !       * reset gtrot over seaice if ice has formed.
  !       * set gtrot to gtfsw over "LEADS".
  !       * redefine farerot to account for possibly changed sicnrow.
  !       * define local gcrot.
  !
  gcrot = -999.0
  do il=il1,il2
    if (pa%sicnrow(il) > sicn_crt .and. pa%sicrow(il) == 0.) then
       write(6, *) '0inconsistent sea-ice: il, sicnrow, sicrow = ', &
                   il, pa%sicnrow(il), pa%sicrow(il)
    end if
    !
    if (fwatrow(il) == 0.) then
      pa%farerot(il,iowat) = 0.
      pa%farerot(il,iosic) = 0.
      gcrot (il,iowat) = -999.
      gcrot (il,iosic) = -999.
      pa%gtrot (il,iowat) = 0.
      pa%gtrot (il,iosic) = 0.
      pa%snorot(il,iowat) = 0.
      pa%snorot(il,iosic) = 0.
    else
      !
      if (pa%sicnrow(il) == 1.) then
        pa%farerot(il,iowat) = 0.
        pa%farerot(il,iosic) = fwatrow(il)
        gcrot(il,iowat) = -999.
        gcrot(il,iosic) = 1.
        pa%gtrot(il,iowat) = gtfsw
      else if ((pa%sicnrow(il) < 1.) .and. (pa%sicnrow(il) > sicn_crt)) then
        pa%farerot(il,iowat) = (1. - pa%sicnrow(il)) * fwatrow(il)
        pa%farerot(il,iosic) = pa%sicnrow(il) * fwatrow(il)
        gcrot(il,iowat) = 0.
        gcrot(il,iosic) = 1.
      else
        pa%farerot(il,iowat) = fwatrow(il)
        pa%farerot(il,iosic) = 0.
        gcrot(il,iowat) = 0.
        gcrot(il,iosic) = -999.
        pa%gtrot(il,iosic) = gtfsw
        !
        !             * set snow-related "ROT" fields to zero.
        !
        pa%snorot (il,iosic) = 0.
        pa%bcsnrot(il,iosic) = 0.
        pa%anrot  (il,iosic) = 0.
        pa%tnrot  (il,iosic) = 0.
        pa%rhonrot(il,iosic) = 0.
        pa%refrot (il,iosic) = 0.
        !
        !             * zero albedo and emissivity "ROT" fields.
        !
        pa%emisrot(il,iosic)   = 0.0
        pa%salbrot(il,iosic,:) = 0.0
        pa%csalrot(il,iosic,:) = 0.0
      end if
    end if
    !
    !         * ensure seaice mass exists when there is a sea-ice fraction.
    !         * this might have come about due to inconsistent interpolation
    !         * of boundary-layer forcing, for sicn less than the old
    !         * minimum value of 0.15.
    !
    if (pa%sicnrow(il) > 0. .and. pa%sicrow(il) == 0.) then
      if (pa%sicnrow(il) > 0.15) then
        call xit('SFCPROC_WATER', -1)
      else
        pa%sicrow(il) = 300. * pa%sicnrow(il)
      end if
    end if
    !
    if (pa%farerot(il,iowat) < 0. .or. pa%farerot(il,iowat) > 1.) then
      write(6, *) '0N,IL,FWAT,SICN,FARE = ', il, fwatrow(il), &
                  pa%sicnrow(il), pa%farerot(il,iowat)
      call xit('SFCPROC_WATER', -2)
    end if
    !
    if (pa%farerot(il,iosic) < 0. .or. pa%farerot(il,iosic) > 1.) then
      write(6, *) '0N,IL,FWAT,SICN,FARE = ', il, fwatrow(il), &
                  pa%sicnrow(il), pa%farerot(il,iosic)
      call xit('SFCPROC_WATER', -3)
    end if
  end do
  !-----------------------------------------------------------------------
  !     * calculate indices for water gather/scatter in mosaic framework.
  !
  ntstart = iowat
  ntend   = im
  call gatprep(iwmos, jwmos, pa%farerot, nmw, ntstart, ntend, im, ilg, ilgm, il1, il2)
  !
  if (nmw > 0) then
    !-----------------------------------------------------------------------
    !       * initialize gathered work arrays for this routine, which
    !       * are in common with land.
    !
    cdhgat=0.  ; cdmgat=0.  ; z0_momentum_gat=0.; z0_heat_gat=0.
    hfsgat=0.  ; tfxgat=0.  ; qfsgat=0.
    z0_momentum_no_land=0; z0_heat_no_land=0.
    qfxgat=0.  ; hflgat=0.  ; efgat=0.   ; qggat=0.   ; rofgat=0.
    sfctgat=0. ; sfcugat=0. ; sfcvgat=0. ; sfcqgat=0. ; sfchgat=0.
    salbgat=0. ; csalgat=0. ; emisgat=0.
    zngat=0.   ; smltgat=0. ; fngat=0.   ; drgat=0.  ; depbgat=0.
    spcpgat=0. ; rhsigat=0. ; tzsgat=0.  ; wtrngat=0.; wtrggat=0.
    rofngat=0. ; pregat=0.
    zrfmgat=0. ; zrfhgat=0. ; zdmgat=0.  ; zdhgat=0.
    fsdbgat=0. ; fsfbgat=0. ; csdbgat=0. ; csfbgat=0.
    !
    !       * initialize output-only arrays
    !
    vmodso=0.
    !
    !       * initialize ocean-specific gathered work arrays.
    !
    vmodsogat=0.; tislgat=0.; hseagat=0. ; slimgat=0.
    !-----------------------------------------------------------------------
    !       * obtain gathered fields.
    !
    call oceang (snogat,  gtgat,   angat,   rhongat, tngat, &
                     refgat,  bcsngat, gcgat, &
                     snowgat, tagat, &
                     ulgat,   vlgat,   cszgat,  presgat, &
                     fsggat,  flggat,  qagat,   thlgat, &
                     vmodgat, gustgat, &
                     zrfmgat, zrfhgat, zdmgat,  zdhgat, &
                     depbgat,  spcpgat,  rhsigat,  pregat, &
                     fsdbgat, fsfbgat, csdbgat, csfbgat, &
                     wrkagat, wrkbgat, cldtgat, &
                     iwmos,   jwmos, &
                     nmw,ilg,im,ilgm,nbs, &
                     pa%snorot,  pa%gtrot,   pa%anrot,   pa%rhonrot, pa%tnrot, &
                     pa%refrot,  pa%bcsnrot, gcrot, &
                     sprerow, tarow, &
                     ulrow,   vlrow,   pa%cszrol,  presrow, &
                     pa%fsgrot,  pa%flgrot,  qarow,   thlrow, &
                     vmodl,   gustrol, &
                     zrfmrow, zrfhrow, zdmrow,  zdhrow, &
                     depbrox,  spcprow,  rhsirow,  prerow, &
                     lfsdbrot, lfsfbrot, lcsdbrot, lcsfbrot, &
                     pa%wrkarol, pa%wrkbrol, pa%cldarol)
    !-----------------------------------------------------------------------
    !       * set snow-related "GAT" fields to zero over water.
    !
    do k=1,nmw
      if (gcgat(k) == 0. .or. gcgat(k) == -999.) then
        snogat (k)=0.
        bcsngat(k)=0.
        angat  (k)=0.
        tngat  (k)=0.
        rhongat(k)=0.
        refgat (k)=0.
      end if
    end do
    !
    !       * define ocean/ice specific "GAT" fields.
    !       * "WCAPGAT" ={0.,1.} controls whether sufficient
    !       * fetch exists for whitecaps to contribute to
    !       * ocean albedoes. this is used only in "OCNALB".
    !
    do k=1,nmw
      iw = iwmos(k)
      if (gcgat(k) == 1.) then
        sicgat   (k)=pa%sicrow (iw)/pa%sicnrow(iw) ! value over ice-covered portion
        gtagat   (k)=pa%gtarow(iw)
        wcapgat  (k)=0.
      else if (gcgat(k) == 0.) then
        sicgat   (k)=0.
        gtagat   (k)=gtgat(k)
        if (pa%sicnrow(iw) > sicn_crt) then
          wcapgat(k)=0.
        else
          wcapgat(k)=1.
        end if
      else
        fare=pa%farerot(iw,jwmos(k))
        if (fare /= 0.) then
          !
          !             * something is wrong in consistency between gcgat and fare.
          !
          print *, '0NMW,K,IWMOS,JWMOS,GC,FARE,SICN =',nmw,k, &
                    iw,jwmos(k),gcgat(k),fare, &
                    pa%sicnrow(iw)
          call xit('SFCPROC_WATER', -4)
        end if
      end if
    end do
    !----------------------------------------------------------------
    !       * hydrology preparation over water/ice.
    !
    call oifprp10(snogat,  efgat,   qggat,  angat, rhongat, &
                      snowgat, gtgat,   gcgat,  presgat, &
                      delt,ilgm,1,nmw)
    !----------------------------------------------------------------
    !       * latent and sensible fluxes over water/sea-ice.
    !
    call oiflux11(hfsgat,  tfxgat,   hflgat,   qfsgat, &
                      qfxgat,  cdhgat,   cdmgat, &
                      z0_momentum_gat, z0_heat_gat, &  
                      slimgat, &
                      sfctgat, sfcugat,  sfcvgat,  sfcqgat, &
                      sfchgat, drgat,    gcgat,    ulgat, &
                      vlgat,   vmodgat,  thlgat, &
                      tagat,   qagat,    presgat, &
                      gtgat,   qggat, &
                      zdmgat,  zdhgat,   zrfmgat, &
                      ilgm,1,nmw,jlat,islfd, vdragat, phys_options%gas_chem)

    if (phys_options%gas_chem) then
!     * Calculate dry deposition velocities for the gas-phase chemistry species
!     * over ocean/sea-ice points.
       call vdep2(vdepgat, vdragat, tagat, vmodgat, gcgat, ilgm, 1, nmw, nvdep)
       !
       do l = 1, nvdep
         do k = 1, nmw
           farea = pa%farerot(iwmos(k),jwmos(k))
           vddprox(iwmos(k),l) = vddprox(iwmos(k),l) + farea*vdepgat(k,l)
         enddo
       enddo

    endif
    !----------------------------------------------------------------
    !        * lim2 sensitivity fields.
    !
    nice=0
    do k=1,nmw
      if (gcgat(k) == 1.) then
        nice=nice+1
      end if
    end do
    !
    !       * albedoes over ice.
    !
    if (nice > 0) then
      call snosica(salbgat, csalgat, &
                       fsdbgat, fsfbgat, csdbgat, csfbgat, &
                       snogat,  tagat,   angat,   gcgat, &
                       gtagat,  sicgat,  cszgat, &
                       rhongat, gtgat,   refgat,  bcsngat, &
                       ilgm,1,nmw,nbs,isnoalb)
    end if
    !
    !       * obtain some water-specific fields.
    !
    nwat=0
    do k=1,nmw
      if (gcgat(k) == 0.) then
        nwat=nwat+1
        vmodsogat(k)=sqrt(sfcugat(k)**2 + sfcvgat(k)**2 + gustgat(k)**2)
        !
      end if
      vmodsogat(k)=max(vmodsogat(k),0.1)
    end do
    !
    !       * albedoes over water.
    !
    if (nwat > 0) then
      call ocnalb(salbgat,   csalgat, &
                      wrkagat,   wrkbgat, &
                      vmodsogat, cldtgat, cszgat, &
                      gcgat,     wcapgat, gtgat, &
                      fsdbgat,   fsfbgat, csdbgat, csfbgat, &
                      ilgm,1,nmw,nbs,ISNOALB,ksalb)
    end if
    !-------------------------------------------------------------
    ! * define surface emissivity.
    ! * surface emissivity is based on surface wind over open ocean.
    ! * For sea ice, it is 0.97 following cesm1.
    !
    do k=1,nmw
      if (gcgat(k) == 0.) then
        x          =  1.0 / (1.0 + vmodsogat(k))
        emisgat(k) = max (min (1.008 - 0.029 * x + &
                         0.015 * x * x - 0.04196 * &
                         (1.017 - 0.008 * vmodsogat(k)), 1.0), 0.95)
      else
        emisgat(k) = 0.97
      end if
    end do
    !-------------------------------------------------------------------------
    !       * sea-ice thermodynamics.
    !       * ground energy balance, ground temperature update and
    !       * thermodynamic sea-ice model over sea-ice.
    !
    if (nice > 0) then
      call oifpst10(gtgat,   snogat,  sicgat, &
                        zngat,   angat,   gcgat, &
                        gtagat,  hseagat, &
                        hfsgat,  hflgat,  fsggat,  flggat, &
                        smltgat, &
                        wtrggat, wtrngat, tislgat, rhongat, &
                        rofngat, fngat, &
                        delt,ilgm,1,nmw)
    end if
    !
    do k=1,nmw
      pcsngat(k)=spcpgat(k)*rhsigat(k)
      !
      !         * ensure consistency between sno and {an,rhon}.
      !
      if (snogat(k) <= 0.) then
        angat  (k)=0.
        rhongat(k)=0.
      end if
      !
      !         * calculate tn and tzs.
      !
      if (gcgat(k) == 1. .and. zngat(k) > zsnmin) then
        tngat (k) = 0.50*(tislgat(k)+gtgat(k))
        tzsgat(k) = abs((tislgat(k)-gtgat(k)) / min(2.e-1,zngat(k)))
      else
        tngat (k)=0.
        tzsgat(k)=0.
      end if
    end do

    gcmin=0.5
    gcmax=1.5

    call rdsdry(snogat,tngat,zngat,tzsgat,rhongat,refgat, &
                    gcgat,reff0,delt,ilgm,1,nmw,gcmin,gcmax)
    call rdswet_seaice(snogat,rhongat,refgat,gcgat,gtgat, &
                           reff0,delt,ilgm,1,nmw,gcmin,gcmax,pi)
    call rdsdps(snogat,zngat,pcsngat,rhongat,refgat,gcgat, &
                    reff0,delt,zsnmin,zsnmax2,ilgm,1,nmw,gcmin,gcmax)
    call bcconc(zngat,gcgat,bcsngat,depbgat,pcsngat,rofngat, &
                    rhongat,delt,zsnmin,zsnmax1,ilgm,1,nmw, &
                    gcmin,gcmax)
    !--------------------------------------------------------------
    !--------------------------------------------------------------
    !       * do the scattering/accumulation over the ocean points.
    !
    call oceans (pa%snorot,  pa%gtrot,   pa%anrot,  pa%tnrot, &
                     pa%rhonrot, pa%bcsnrot, pa%refrot, pa%emisrot, &
                     cdmrot, cdhrot, z0_momentum_rot, z0_heat_rot, &
                     qgrot,   hfsrot, qfsrot, pa%fnrot, &
                     pa%salbrot, pa%csalrot, &
                     iwmos,   jwmos, &
                     nmw,ilg,im,ilgm,nbs, &
                     snogat,  gtgat,   angat,  tngat, &
                     rhongat, bcsngat, refgat, emisgat, &
                     cdmgat, cdhgat, z0_momentum_gat, z0_heat_gat, &
                     qggat,   hfsgat, qfsgat, fngat, &
                     salbgat, csalgat)
    !----------------------------------------------------------
    !       * accumulate over mosaic tiles.
    !
    !       * first, the fields that have contributions
    !       * coming from lakes and water/ice.
    !
    !       * the first two loops are done in "ROT" space because
    !       * the actual rot values are saved to the restart.
    !
    do ib=1,nbs
      do mm=iowat, im
        do il=il1, il2
          pa%salbrol(il,ib) = pa%salbrol(il,ib) + pa%salbrot(il,mm,ib)*pa%farerot(il,mm)
          pa%csalrol(il,ib) = pa%csalrol(il,ib) + pa%csalrot(il,mm,ib)*pa%farerot(il,mm)
        end do
      end do
    end do
    !
    do mm=iowat, im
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
    end do
    !
    !       * the remaining loops are done in "GAT" space because
    !       * they are output diagnostic fields and need no
    !       * associated rot arrays.
    !
    do k=1,nmw
      iw = iwmos(k)
      farea = pa%farerot(iw,jwmos(k))
      cdhrow(iw)     = cdhrow (iw) + cdhgat (k)*farea
      cdmrow(iw)     = cdmrow (iw) + cdmgat (k)*farea
      z0_momentum_row(iw)     = z0_momentum_row (iw) + z0_momentum_gat (k)*farea
      z0_heat_row(iw)     = z0_heat_row (iw) + z0_heat_gat (k)*farea
      hfsrol(iw)     = hfsrol (iw) + hfsgat (k)*farea
      pa%tfxrow(iw)  = pa%tfxrow(iw) + tfxgat(k)*farea
      hflrol(iw)     = hflrol (iw) + hflgat (k)*farea
      qfsrol(iw)     = qfsrol (iw) + qfsgat (k)*farea
      pa%qfxrow(iw)  = pa%qfxrow(iw) + qfxgat (k)*farea
      efrow(iw)      = efrow  (iw) + efgat  (k)*farea
      qgrow(iw)      = qgrow  (iw) + qggat  (k)*farea
      sfctrow(iw)    = sfctrow(iw) + sfctgat(k)*farea
      sfcurow(iw)    = sfcurow(iw) + sfcugat(k)*farea
      sfcvrow(iw)    = sfcvrow(iw) + sfcvgat(k)*farea
      sfcqrow(iw)    = sfcqrow(iw) + sfcqgat(k)*farea
      sfchrow(iw)    = sfchrow(iw) + sfchgat(k)*farea
      pa%hsearol(iw) = pa%hsearol(iw) + hseagat(k)*      savebeg
      pa%fnrow(iw)   = pa%fnrow  (iw) + fngat  (k)*farea*saverad
      znrol(iw)      = znrol  (iw) + zngat  (k)*farea
      smltrol(iw)    = smltrol(iw) + smltgat(k)*farea
      pa%wtrnrow(iw) = pa%wtrnrow(iw) + wtrngat(k)*farea*saverad
      pa%wtrgrow(iw) = pa%wtrgrow(iw) + wtrggat(k)*farea*saverad
      if (fwatrow(iw) > 0.) then
        fareat = farea / fwatrow(iw)
      else
        fareat = 0.
      end if
      cdmnl  (iw) = cdmnl  (iw) + cdmgat (k)*fareat
      cdhnl  (iw) = cdhnl  (iw) + cdhgat (k)*fareat
      z0_momentum_no_land  (iw) = z0_momentum_no_land  (iw) + z0_momentum_gat (k)*fareat
      z0_heat_no_land  (iw) = z0_heat_no_land  (iw) + z0_heat_gat (k)*fareat
      vmodso (iw) = vmodso (iw) + vmodsogat(k)*fareat
      !
      !         * energy and water balances.
      !
      pme      = pregat(k) - qfsgat(k)
      factadd  = fsggat(k) + flggat(k) - hfsgat(k) - hflgat(k)
      !
      pa%begrol (iw) = pa%begrol (iw)+factadd   * farea * saverad
      !         bwgrol (iw)=bwgrol (iw)+pme       *farea*saverad
      if (gcgat(k) == 1.) then
        pa%begirol(iw) = pa%begirol(iw)+factadd         *savebeg
        pa%bwgirol(iw) = pa%bwgirol(iw)+pme             *savebeg
        !
        !          * lim2 sensitivity field (seaice only !).
        !
        slimshfac = -sphair*slimgat(k)
        slimlhfac = -(clhmlt+clhvap)*slimgat(k)* &
                       (clhmlt+clhvap)*qggat(k)/ &
                       (rgasv*(gtgat(k)**2))
        slimfac   = slimshfac + slimlhfac
        pa%slimrol(iw) = pa%slimrol(iw)+ slimfac        *savebeg
        pa%slimrsh(iw) = pa%slimrsh(iw)+ slimshfac      *savebeg
        pa%slimrlh(iw) = pa%slimrlh(iw)+ slimlhfac      *savebeg
        !
      else if (gcgat(k) == 0.) then
        pa%qfsorol(iw) = pa%qfsorol(iw)+qfsgat (k)      *savebeg
        pa%begorol(iw) = pa%begorol(iw)+factadd         *savebeg
        pa%bwgorol(iw) = pa%bwgorol(iw)+pme             *savebeg
      end if
      pa%drrow(iw) = pa%drrow(iw) + drgat(k) * farea * saverad
    end do

  end if ! nmw>0
  !-----------------------------------------------------------------
  !     * set lower bound to ground temperature over open water (gtfsw).
  !     * there may have been an inconsistency between gc and gt for
  !     * points where ground-cover changes between adjacent months, in
  !     * that interpolated value of gt used with gc=0 was partly based
  !     * on "COLD" (i.e. temperatures less than gtfsw) values in "AN"
  !     * file of adjacent mid-month which had sea-ice cover.
  !     * update gta.
  !
  do il=il1,il2
    pa%gtrot(il,iowat)=max(pa%gtrot(il,iowat),gtfsw)
    pa%gtarow(il)=pa%gtarow(il)+(pa%gtrot(il,iosic)-pa%gtarow(il))*delt/daylnt
  end do
  !***********************************************************************
  !     * end water/ice component.
  !***********************************************************************
  !========================================================================
  return
end subroutine sfcproc_water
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
