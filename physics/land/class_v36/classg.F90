subroutine classg (tbargat,thlqgat,thicgat,tpndgat,zpndgat, &
                         tbasgat,albsgat,tsnogat,rhosgat,snogat, &
                         tcangat,rcangat,scangat,grogat, cmaigat, &
                         fcangat,lnz0gat,alvcgat,alicgat,pamxgat, &
                         pamngat,cmasgat,rootgat,rsmngat,qa50gat, &
                         vpdagat,vpdbgat,psgagat,psgbgat,paidgat, &
                         hgtdgat,acvdgat,acidgat,tsfsgat,wsnogat, &
                         thpgat, thrgat, thmgat, bigat,  psisgat, &
                         grksgat,thragat,hcpsgat,tcsgat, igdrgat, &
                         thfcgat,THFC_CMIPgat,thlwgat,psiwgat,dlzwgat,zbtwgat, &
                         vmodgat,zsnlgat,zplggat,zplsgat,tacgat, &
                         qacgat, drngat, xslpgat,grkfgat,wfsfgat, &
                         wfcigat,algwvgat,algwngat,algdvgat, &
                         algdngat,asvdgat,asidgat,agvdgat, &
                         agidgat,isndgat,radjgat,zbldgat,z0orgat, &
                         zrfmgat,zrfhgat,zdmgat, zdhgat, fsvgat, &
                         fsigat, fsdbgat,fsfbgat,fssbgat,cszgat, &
                         fsggat, flggat, fdlgat, ulgat,  vlgat, &
                         tagat,  qagat,  presgat,pregat, padrgat, &
                         vpdgat, tadpgat,rhoagat,rpcpgat,trpcgat, &
                         spcpgat,tspcgat,rhsigat,fclogat,dlongat, &
                         ggeogat,gustgat,refgat, bcsngat,depbgat, &
                         ilmos,jlmos, &
                         nml,nl,nt,nm,ilg,ig,ic,icp1,nbs, &
                         tbarrot,thlqrot,thicrot,tpndrot,zpndrot, &
                         tbasrot,albsrot,tsnorot,rhosrot,snorot, &
                         tcanrot,rcanrot,scanrot,grorot, cmairot, &
                         fcanrot,lnz0rot,alvcrot,alicrot,pamxrot, &
                         pamnrot,cmasrot,rootrot,rsmnrot,qa50rot, &
                         vpdarot,vpdbrot,psgarot,psgbrot,paidrot, &
                         hgtdrot,acvdrot,acidrot,tsfsrot,wsnorot, &
                         thprot, thrrot, thmrot, birot,  psisrot, &
                         grksrot,thrarot,hcpsrot,tcsrot, igdrrot, &
                         thfcrot,THFC_CMIProt,thlwrot,psiwrot,dlzwrot,zbtwrot, &
                         vmodl,  zsnlrot,zplgrot,zplsrot,tacrot, &
                         qacrot, drnrot, xslprot,grkfrot,wfsfrot, &
                         wfcirot,algwvrot,algwnrot,algdvrot, &
                         algdnrot,asvdrot,asidrot,agvdrot, &
                         agidrot,isndrot,radj   ,zbldrow,z0orrow, &
                         zrfmrow,zrfhrow,zdmrow, zdhrow, fsvrot, &
                         fsirot, fsdbrot,fsfbrot,fssbrot,cszrow, &
                         fsgrot, flgrot, fdlrot, ulrow,  vlrow, &
                         tarow,  qarow,  presrow,prerow, padrrow, &
                         vpdrow, tadprow,rhoarow,rpcprow,trpcrow, &
                         spcprow,tspcrow,rhsirow,fclorow,dlonrow, &
                         ggeorow,gustrol,refrot, bcsnrot,depbrow)
  !
  !     * jan 16, 2015 - m.lazare. new version called by "sfcproc3":
  !     *                          - add thlw.
  !     *                          - {algwv,algwn,algdv,algdn} replace
  !     *                            {algw,algd}.
  !     *                          - fsg,flg,gust added.
  !     *                          - fdlrow changed to fdlrol (cosmetic).
  !     *                          - adds gtgat/gtrot.
  !     *                          - adds nt (ntld in sfcproc2
  !     *                            call) to dimension land-only
  !     *                            rot fields, consistent with
  !     *                            new comrow12.
  !     *                          - unused iwmos,jwmos removed.
  !     * jun 13, 2013 - m.lazare. class gather routine called by
  !     *                          "sfcproc" in new version gcm17.
  !     * note: this contains the following changes compared to the
  !     *       working temporary version used in conjunction with
  !     *       updates to gcm16 (ie not official):
  !     *         1) {DEPB,REF,BCSN} added for Maryam's new code.
  !     *         2) {FSDB,FSFB,FSSB} added for Jason's new code.
  !     * oct 18/11 - m.lazare.  add igdr.
  !     * oct 07/11 - m.lazare.  add vmodl->vmodgat.
  !     * oct 05/11 - m.lazare.  put back in presgrow->presgat
  !     *                        required for added surface rh
  !     *                        calculation.
  !     * oct 03/11 - m.lazare.  remove all initialization to
  !     *                        zero of gat arrays (now done
  !     *                        in class driver).
  !     * sep 16/11 - m.lazare.  - row->rot and grd->row.
  !     *                        - remove initialization of
  !     *                          {alvs,alir} to zero.
  !     *                        - remove presgrow->presgat
  !     *                          (ocean-only now).
  !     *                        - radjrow (64-bit) now radj
  !     *                          (32-bit).
  !     * mar 23/06 - d.verseghy. add wsno,fsno,ggeo.
  !     * mar 18/05 - d.verseghy. additional variables.
  !     * feb 18/05 - d.verseghy. add "TSFS" variables.
  !     * nov 03/04 - d.verseghy. add "IMPLICIT NONE" command.
  !     * aug 15/02 - d.verseghy. gather operation on class
  !     *                         variables.
  !
  implicit none
  !
  !     * integer :: constants.
  !
  integer, intent(in)  :: nml !<
  integer, intent(in)  :: nl !<
  integer, intent(in)  :: nm !<
  integer, intent(in)  :: nt !<
  integer, intent(in)  :: ilg   !< Total number of atmospheric columns \f$[unitless]\f$
  integer, intent(in)  :: ig !<
  integer, intent(in)  :: ic !<
  integer, intent(in)  :: icp1 !<
  integer, intent(in)  :: nbs   !< Number of wavelength intervals for solar radiative transfer \f$[unitless]\f$
  !
  !     * land surface prognostic variables.
  !
  real, intent(in)    :: tbarrot(nl,nt,ig) !<
  real, intent(in)    :: thlqrot(nl,nt,ig) !<
  real, intent(in)    :: thicrot(nl,nt,ig) !<
  real, intent(in)    :: tpndrot(nl,nt) !<
  real, intent(in)    :: zpndrot(nl,nt) !<
  real, intent(in)    :: tbasrot(nl,nt) !<
  real, intent(in)    :: albsrot(nl,nm) !<
  real, intent(in)    :: tsnorot(nl,nm) !<
  real, intent(in)    :: rhosrot(nl,nm) !<
  real, intent(in)    :: snorot (nl,nm) !<
  real, intent(in)    :: tcanrot(nl,nt) !<
  real, intent(in)    :: rcanrot(nl,nt) !<
  real, intent(in)    :: scanrot(nl,nt) !<
  real, intent(in)    :: grorot (nl,nt) !<
  real, intent(in)    :: cmairot(nl,nt) !<
  real, intent(in)    :: tsfsrot(nl,nt,4) !<
  real, intent(in)    :: tacrot (nl,nt) !<
  real, intent(in)    :: qacrot (nl,nt) !<
  real, intent(in)    :: wsnorot(nl,nm) !<
  real, intent(in)    :: refrot (nl,nm) !<
  real, intent(in)    :: bcsnrot(nl,nm) !<
  !
  real, intent(out)    :: tbargat(ilg,ig) !<
  real, intent(out)    :: thlqgat(ilg,ig) !<
  real, intent(out)    :: thicgat(ilg,ig) !<
  real, intent(out)    :: tpndgat(ilg) !<
  real, intent(out)    :: zpndgat(ilg) !<
  real, intent(out)    :: tbasgat(ilg) !<
  real, intent(out)    :: albsgat(ilg) !<
  real, intent(out)    :: tsnogat(ilg) !<
  real, intent(out)    :: rhosgat(ilg) !<
  real, intent(out)    :: snogat (ilg) !<
  real, intent(out)    :: tcangat(ilg) !<
  real, intent(out)    :: rcangat(ilg) !<
  real, intent(out)    :: scangat(ilg) !<
  real, intent(out)    :: grogat (ilg) !<
  real, intent(out)    :: cmaigat(ilg) !<
  real, intent(out)    :: tsfsgat(ilg,4) !<
  real, intent(out)    :: tacgat (ilg) !<
  real, intent(out)    :: qacgat (ilg) !<
  real, intent(out)    :: wsnogat(ilg) !<
  real, intent(out)    :: refgat (ilg) !<
  real, intent(out)    :: bcsngat(ilg) !<
  !
  !     * gather-scatter index arrays.
  !
  integer, intent(in)  :: ilmos (ilg) !<
  integer, intent(in)  :: jlmos  (ilg) !<
  !
  !     * canopy and soil information arrays.
  !     * (the length of these arrays is determined by the number
  !     * of soil layers (3) and the number of broad vegetation
  !     * categories (4, or 5 including urban areas).)
  !
  real, intent(in)          :: fcanrot(nl,nt,icp1) !<
  real, intent(in)          :: lnz0rot(nl,nt,icp1) !<
  real, intent(in)          :: alvcrot(nl,nt,icp1) !<
  real, intent(in)          :: alicrot(nl,nt,icp1) !<
  real, intent(in)          :: pamxrot(nl,nt,ic) !<
  real, intent(in)          :: pamnrot(nl,nt,ic) !<
  real, intent(in)          :: cmasrot(nl,nt,ic) !<
  real, intent(in)          :: rootrot(nl,nt,ic) !<
  real, intent(in)          :: rsmnrot(nl,nt,ic) !<
  real, intent(in)          :: qa50rot(nl,nt,ic) !<
  real, intent(in)          :: vpdarot(nl,nt,ic) !<
  real, intent(in)          :: vpdbrot(nl,nt,ic) !<
  real, intent(in)          :: psgarot(nl,nt,ic) !<
  real, intent(in)          :: psgbrot(nl,nt,ic) !<
  real, intent(in)          :: paidrot(nl,nt,ic) !<
  real, intent(in)          :: hgtdrot(nl,nt,ic) !<
  real, intent(in)          :: acvdrot(nl,nt,ic) !<
  real, intent(in)          :: acidrot(nl,nt,ic) !<
  !
  real, intent(out)         :: fcangat(ilg,icp1) !<
  real, intent(out)         :: lnz0gat(ilg,icp1) !<
  real, intent(out)         :: alvcgat(ilg,icp1) !<
  real, intent(out)         :: alicgat(ilg,icp1) !<
  real, intent(out)         :: pamxgat(ilg,ic) !<
  real, intent(out)         :: pamngat(ilg,ic) !<
  real, intent(out)         :: cmasgat(ilg,ic) !<
  real, intent(out)         :: rootgat(ilg,ic) !<
  real, intent(out)         :: rsmngat(ilg,ic) !<
  real, intent(out)         :: qa50gat(ilg,ic) !<
  real, intent(out)         :: vpdagat(ilg,ic) !<
  real, intent(out)         :: vpdbgat(ilg,ic) !<
  real, intent(out)         :: psgagat(ilg,ic) !<
  real, intent(out)         :: psgbgat(ilg,ic) !<
  real, intent(out)         :: paidgat(ilg,ic) !<
  real, intent(out)         :: hgtdgat(ilg,ic) !<
  real, intent(out)         :: acvdgat(ilg,ic) !<
  real, intent(out)         :: acidgat(ilg,ic) !<
  !
  real, intent(in)    :: thprot (nl,nt,ig) !<
  real, intent(in)    :: thrrot (nl,nt,ig) !<
  real, intent(in)    :: thmrot (nl,nt,ig) !<
  real, intent(in)    :: birot  (nl,nt,ig) !<
  real, intent(in)    :: psisrot(nl,nt,ig) !<
  real, intent(in)    :: grksrot(nl,nt,ig) !<
  real, intent(in)    :: thrarot(nl,nt,ig) !<
  real, intent(in)    :: hcpsrot(nl,nt,ig) !<
  real, intent(in)    :: tcsrot (nl,nt,ig) !<
  real, intent(in)    :: thfcrot(nl,nt,ig) !<
  real, intent(in)    :: THFC_CMIProt(nl,nt,ig) !<
  real, intent(in)    :: thlwrot(nl,nt,ig) !<
  real, intent(in)    :: psiwrot(nl,nt,ig) !<
  real, intent(in)    :: dlzwrot(nl,nt,ig) !<
  real, intent(in)    :: zbtwrot(nl,nt,ig) !<
  real, intent(in)    :: drnrot (nl,nt) !<
  real, intent(in)    :: xslprot(nl,nt) !<
  real, intent(in)    :: grkfrot(nl,nt) !<
  real, intent(in)    :: wfsfrot(nl,nt) !<
  real, intent(in)    :: wfcirot(nl,nt) !<
  real, intent(in)    :: algwvrot(nl,nt) !<
  real, intent(in)    :: algwnrot(nl,nt) !<
  real, intent(in)    :: algdvrot(nl,nt) !<
  real, intent(in)    :: algdnrot(nl,nt) !<
  real, intent(in)    :: asvdrot(nl,nm) !<
  real, intent(in)    :: asidrot(nl,nm) !<
  real, intent(in)    :: agvdrot(nl,nt) !<
  real, intent(in)    :: agidrot(nl,nt) !<
  real, intent(in)    :: zsnlrot(nl,nt) !<
  real, intent(in)    :: zplgrot(nl,nt) !<
  real, intent(in)    :: zplsrot(nl,nt) !<
  !

  real, intent(out)   :: thpgat (ilg,ig) !<
  real, intent(out)   :: thrgat (ilg,ig) !<
  real, intent(out)   :: thmgat (ilg,ig) !<
  real, intent(out)   :: bigat  (ilg,ig) !<
  real, intent(out)   :: psisgat(ilg,ig) !<
  real, intent(out)   :: grksgat(ilg,ig) !<
  real, intent(out)   :: thragat(ilg,ig) !<
  real, intent(out)   :: hcpsgat(ilg,ig) !<
  real, intent(out)   :: tcsgat (ilg,ig) !<
  real, intent(out)   :: thfcgat(ilg,ig) !<
  real, intent(inout)    :: THFC_CMIPgat(ilg,ig) !<
  real, intent(out)   :: thlwgat(ilg,ig) !<
  real, intent(out)   :: psiwgat(ilg,ig) !<
  real, intent(out)   :: dlzwgat(ilg,ig) !<
  real, intent(out)   :: zbtwgat(ilg,ig) !<
  real, intent(out)   :: drngat (ilg) !<
  real, intent(out)   :: xslpgat(ilg) !<
  real, intent(out)   :: grkfgat(ilg) !<
  real, intent(out)   :: wfsfgat(ilg) !<
  real, intent(out)   :: wfcigat(ilg) !<
  real, intent(out)   :: algwvgat(ilg) !<
  real, intent(out)   :: algwngat(ilg) !<
  real, intent(out)   :: algdvgat(ilg) !<
  real, intent(out)   :: algdngat(ilg) !<
  real, intent(out)   :: asvdgat(ilg) !<
  real, intent(out)   :: asidgat(ilg) !<
  real, intent(out)   :: agvdgat(ilg) !<
  real, intent(out)   :: agidgat(ilg) !<
  real, intent(out)   :: zsnlgat(ilg) !<
  real, intent(out)   :: zplggat(ilg) !<
  real, intent(out)   :: zplsgat(ilg) !<
  !
  integer, intent(in)  :: isndrot(nl,nt,ig) !<
  integer, intent(out) :: isndgat(ilg,ig) !<
  integer, intent(in)  :: igdrrot(nl,nt) !<
  integer, intent(out) :: igdrgat(ilg) !<

  !     * atmospheric and grid-constant input variables.
  !
  real, intent(in)  :: zrfmrow(nl) !<
  real, intent(in)  :: zrfhrow(nl) !<
  real, intent(in)  :: zdmrow (nl) !<
  real, intent(in)  :: zdhrow (nl) !<
  real, intent(in)  :: cszrow (nl) !<
  real, intent(in)  :: ulrow  (nl) !<
  real, intent(in)  :: vlrow  (nl) !<
  real, intent(in)  :: tarow  (nl) !<
  real, intent(in)  :: qarow  (nl) !<
  real, intent(in)  :: presrow(nl) !<
  real, intent(in)  :: prerow (nl) !<
  real, intent(in)  :: padrrow(nl) !<
  real, intent(in)  :: vpdrow (nl) !<
  real, intent(in)  :: tadprow(nl) !<
  real, intent(in)  :: rhoarow(nl) !<
  real, intent(in)  :: zbldrow(nl) !<
  real, intent(in)  :: z0orrow(nl) !<
  real, intent(in)  :: rpcprow(nl) !<
  real, intent(in)  :: trpcrow(nl) !<
  real, intent(in)  :: spcprow(nl) !<
  real, intent(in)  :: tspcrow(nl) !<
  real, intent(in)  :: rhsirow(nl) !<
  real, intent(in)  :: fclorow(nl) !<
  real, intent(in)  :: dlonrow(nl) !<
  real, intent(in)  :: ggeorow(nl) !<
  real, intent(in)  :: gustrol (nl) !<
  real, intent(in)  :: radj   (nl)  !<
  real, intent(in)  :: vmodl  (nl) !<
  real, intent(in)  :: depbrow(nl) !<

  real, intent(in), dimension(nl,nm,nbs) :: fsdbrot !<
  real, intent(in), dimension(nl,nm,nbs) :: fsfbrot !<
  real, intent(in), dimension(nl,nm,nbs) :: fssbrot !<
  real, intent(in), dimension(nl,nm)     :: fsvrot !<
  real, intent(in), dimension(nl,nm)     :: fsirot !<
  real, intent(in), dimension(nl,nm)     :: fsgrot !<
  real, intent(in), dimension(nl,nm)     :: flgrot !<
  real, intent(in), dimension(nl,nm)     :: fdlrot !<
  !
  real, intent(out)  :: zrfmgat(ilg) !<
  real, intent(out)  :: zrfhgat(ilg) !<
  real, intent(out)  :: zdmgat (ilg) !<
  real, intent(out)  :: zdhgat (ilg) !<
  real, intent(out)  :: fsvgat (ilg) !<
  real, intent(out)  :: fsigat (ilg) !<
  real, intent(out)  :: cszgat (ilg) !<
  real, intent(out)  :: fsggat (ilg) !<
  real, intent(out)  :: flggat (ilg) !<
  real, intent(out)  :: fdlgat (ilg) !<
  real, intent(out)  :: ulgat  (ilg) !<
  real, intent(out)  :: vlgat  (ilg) !<
  real, intent(out)  :: tagat  (ilg) !<
  real, intent(out)  :: qagat  (ilg) !<
  real, intent(out)  :: presgat(ilg) !<
  real, intent(out)  :: pregat (ilg) !<
  real, intent(out)  :: padrgat(ilg) !<
  real, intent(out)  :: vpdgat (ilg) !<
  real, intent(out)  :: tadpgat(ilg) !<
  real, intent(out)  :: rhoagat(ilg) !<
  real, intent(out)  :: zbldgat(ilg) !<
  real, intent(out)  :: z0orgat(ilg) !<
  real, intent(out)  :: rpcpgat(ilg) !<
  real, intent(out)  :: trpcgat(ilg) !<
  real, intent(out)  :: spcpgat(ilg) !<
  real, intent(out)  :: tspcgat(ilg) !<
  real, intent(out)  :: rhsigat(ilg) !<
  real, intent(out)  :: fclogat(ilg) !<
  real, intent(out)  :: dlongat(ilg) !<
  real, intent(out)  :: ggeogat(ilg) !<
  real, intent(out)  :: gustgat(ilg) !<
  real, intent(out)  :: radjgat(ilg)   !< Latitude \f$[radians]\f$
  real, intent(out)  :: vmodgat(ilg) !<
  real, intent(out)  :: depbgat(ilg) !<

  real, intent(out), dimension(ilg,nbs) :: fsdbgat !<
  real, intent(out), dimension(ilg,nbs) :: fsfbgat !<
  real, intent(out), dimension(ilg,nbs) :: fssbgat !<
  !----------------------------------------------------------------------
  integer  :: k !<
  integer  :: l !<
  integer  :: m !<
  integer  :: ik !<
  integer  :: jk !<
  !
  do k=1,nml
    ik = ilmos(k)
    jk = jlmos(k)
    tpndgat(k)=tpndrot(ik,jk)
    zpndgat(k)=zpndrot(ik,jk)
    tbasgat(k)=tbasrot(ik,jk)
    albsgat(k)=albsrot(ik,jk)
    tsnogat(k)=tsnorot(ik,jk)
    rhosgat(k)=rhosrot(ik,jk)
    snogat (k)=snorot (ik,jk)
    refgat (k)=refrot (ik,jk)
    bcsngat(k)=bcsnrot(ik,jk)
    wsnogat(k)=wsnorot(ik,jk)
    tcangat(k)=tcanrot(ik,jk)
    rcangat(k)=rcanrot(ik,jk)
    scangat(k)=scanrot(ik,jk)
    grogat (k)=grorot (ik,jk)
    cmaigat(k)=cmairot(ik,jk)
    drngat (k)=drnrot (ik,jk)
    xslpgat(k)=xslprot(ik,jk)
    grkfgat(k)=grkfrot(ik,jk)
    wfsfgat(k)=wfsfrot(ik,jk)
    wfcigat(k)=wfcirot(ik,jk)
    algwvgat(k)=algwvrot(ik,jk)
    algwngat(k)=algwnrot(ik,jk)
    algdvgat(k)=algdvrot(ik,jk)
    algdngat(k)=algdnrot(ik,jk)
    asvdgat(k)=asvdrot(ik,jk)
    asidgat(k)=asidrot(ik,jk)
    agvdgat(k)=agvdrot(ik,jk)
    agidgat(k)=agidrot(ik,jk)
    zsnlgat(k)=zsnlrot(ik,jk)
    zplggat(k)=zplgrot(ik,jk)
    zplsgat(k)=zplsrot(ik,jk)
    tacgat (k)=tacrot (ik,jk)
    qacgat (k)=qacrot (ik,jk)
    igdrgat(k)=igdrrot(ik,jk)
    zbldgat(k)=zbldrow(ik)
    z0orgat(k)=z0orrow(ik)
    zrfmgat(k)=zrfmrow(ik)
    zrfhgat(k)=zrfhrow(ik)
    zdmgat (k)=zdmrow(ik)
    zdhgat (k)=zdhrow(ik)
    fsvgat (k)=fsvrot (ik,jk)
    fsigat (k)=fsirot (ik,jk)
    cszgat (k)=cszrow (ik)
    fsggat (k)=fsgrot (ik,jk)
    flggat (k)=flgrot (ik,jk)
    fdlgat (k)=fdlrot (ik,jk)
    ulgat  (k)=ulrow  (ik)
    vlgat  (k)=vlrow  (ik)
    tagat  (k)=tarow  (ik)
    qagat  (k)=qarow  (ik)
    presgat(k)=presrow(ik)
    pregat (k)=prerow (ik)
    padrgat(k)=padrrow(ik)
    vpdgat (k)=vpdrow (ik)
    tadpgat(k)=tadprow(ik)
    rhoagat(k)=rhoarow(ik)
    rpcpgat(k)=rpcprow(ik)
    trpcgat(k)=trpcrow(ik)
    spcpgat(k)=spcprow(ik)
    tspcgat(k)=tspcrow(ik)
    rhsigat(k)=rhsirow(ik)
    fclogat(k)=fclorow(ik)
    dlongat(k)=dlonrow(ik)
    ggeogat(k)=ggeorow(ik)
    gustgat(k)=gustrol(ik)
    radjgat(k)=radj   (ik)
    vmodgat(k)=vmodl  (ik)
    depbgat(k)=depbrow(ik)
  end do ! loop 100
  !
  do l=1,ig
    do k=1,nml
      ik = ilmos(k)
      jk = jlmos(k)
      THFC_CMIPgat(k,l)=THFC_CMIProt(ik,jk,l)
      tbargat(k,l)=tbarrot(ik,jk,l)
      thlqgat(k,l)=thlqrot(ik,jk,l)
      thicgat(k,l)=thicrot(ik,jk,l)
      thpgat (k,l)=thprot (ik,jk,l)
      thrgat (k,l)=thrrot (ik,jk,l)
      thmgat (k,l)=thmrot (ik,jk,l)
      bigat  (k,l)=birot  (ik,jk,l)
      psisgat(k,l)=psisrot(ik,jk,l)
      grksgat(k,l)=grksrot(ik,jk,l)
      thragat(k,l)=thrarot(ik,jk,l)
      hcpsgat(k,l)=hcpsrot(ik,jk,l)
      tcsgat (k,l)=tcsrot (ik,jk,l)
      thfcgat(k,l)=thfcrot(ik,jk,l)
      thlwgat(k,l)=thlwrot(ik,jk,l)
      psiwgat(k,l)=psiwrot(ik,jk,l)
      dlzwgat(k,l)=dlzwrot(ik,jk,l)
      zbtwgat(k,l)=zbtwrot(ik,jk,l)
      isndgat(k,l)=isndrot(ik,jk,l)
    end do ! loop 200
  end do ! loop 250
  !
  do l=1,icp1
    do k=1,nml
      ik = ilmos(k)
      jk = jlmos(k)
      fcangat(k,l)=fcanrot(ik,jk,l)
      lnz0gat(k,l)=lnz0rot(ik,jk,l)
      alvcgat(k,l)=alvcrot(ik,jk,l)
      alicgat(k,l)=alicrot(ik,jk,l)
    end do
  end do ! loop 300
  !
  do l=1,ic
    do k=1,nml
      ik = ilmos(k)
      jk = jlmos(k)
      pamxgat(k,l)=pamxrot(ik,jk,l)
      pamngat(k,l)=pamnrot(ik,jk,l)
      cmasgat(k,l)=cmasrot(ik,jk,l)
      rootgat(k,l)=rootrot(ik,jk,l)
      rsmngat(k,l)=rsmnrot(ik,jk,l)
      qa50gat(k,l)=qa50rot(ik,jk,l)
      vpdagat(k,l)=vpdarot(ik,jk,l)
      vpdbgat(k,l)=vpdbrot(ik,jk,l)
      psgagat(k,l)=psgarot(ik,jk,l)
      psgbgat(k,l)=psgbrot(ik,jk,l)
      paidgat(k,l)=paidrot(ik,jk,l)
      hgtdgat(k,l)=hgtdrot(ik,jk,l)
      acvdgat(k,l)=acvdrot(ik,jk,l)
      acidgat(k,l)=acidrot(ik,jk,l)
      tsfsgat(k,l)=tsfsrot(ik,jk,l)
    end do
  end do ! loop 400
  !
  do l = 1, nbs
    do k = 1, nml
      ik = ilmos(k)
      jk = jlmos(k)
      fsdbgat(k,l) = fsdbrot(ik,jk,l)
      fsfbgat(k,l) = fsfbrot(ik,jk,l)
      fssbgat(k,l) = fssbrot(ik,jk,l)
    end do ! k
  end do ! l

  return
end
